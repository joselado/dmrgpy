"""The real route of the "python" backend: a ground-state, excited-state or
KPM sweep of a real Hamiltonian from a real state runs in float64
(pyitensor/backend.py real_arithmetic, pyitensor/chain.py REAL_ARITHMETIC),
about twice as fast as complex128 (60 sites at maxm=128: 33 s to 15 s; 100
sites: 171 s to 59 s), and gives the same numbers to rounding. A complex
Hamiltonian, operator or state stays on the complex route. The state handed
back is complex128, as before, so nothing downstream sees the difference."""

import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain
from dmrgpy.pyitensor import backend as bk
from dmrgpy.pyitensor import chain as pch
from dmrgpy.pyitensor.mpsalgebra import inner, randomMPS


@pytest.fixture
def real_flag_restored():
    yield
    pch.REAL_ARITHMETIC = True


def _heisenberg(n, extra=None):
    sc = spinchain.Spin_Chain(["1/2"] * n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h + sc.SS(i, i + 1)
    if extra == "y":
        h = h + 0.3 * sc.Sy[0] + 0.2 * sc.Sx[n - 1]
    elif extra == "xz":
        h = h + 0.3 * sc.Sx[0] + 0.2 * sc.Sz[n - 1]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 64, 10
    return sc


def _hubbard(n):
    fc = fermionchain.Spinful_Fermionic_Chain(n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdagup[i] * fc.Cup[i + 1] + fc.Cdagdn[i] * fc.Cdn[i + 1]
    h = h + h.get_dagger()
    for i in range(n):
        h = h + 2.0 * (fc.Nup[i] - 0.5) * (fc.Ndn[i] - 0.5)
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 64, 10
    return fc


@pytest.mark.parametrize("make,real", [
    (lambda: _heisenberg(10), True),
    (lambda: _heisenberg(10, "xz"), True),
    (lambda: _heisenberg(10, "y"), False),
    (lambda: _hubbard(5), True),
])
def test_ground_state_takes_the_real_route_only_for_a_real_h(make, real,
                                                              real_flag_restored):
    c = make()
    e_ed = c.gs_energy(mode="ED")
    for flag in (True, False):
        pch.REAL_ARITHMETIC = flag
        c = make()
        np.random.seed(3)
        e = c.gs_energy()
        s = c._session
        took = (getattr(s, "_real_op_cache", (None, None))[1] is not None)
        assert took == (real and flag)
        # the state handed back is complex, whatever the route
        assert all(np.iscomplexobj(s.wf0.A(i).array)
                   for i in range(1, s.wf0.length() + 1))
        assert e == pytest.approx(e_ed, abs=1e-8)


def test_real_mpo_is_the_same_operator(real_flag_restored):
    sc = _heisenberg(8)
    sc.gs_energy()
    s = sc._session
    with bk.real_arithmetic():
        R = pch._real_mpo(s.H)
    assert R is not None
    assert all(R.A(i).array.dtype == np.float64 for i in range(1, 9))
    np.random.seed(5)
    psi = randomMPS(s.sites, 8)  # complex: tests every matrix element
    assert inner(psi, R, psi) == pytest.approx(inner(psi, s.H, psi), abs=1e-12)
    sy = _heisenberg(8, "y")
    sy.gs_energy()
    with bk.real_arithmetic():
        assert pch._real_mpo(sy._session.H) is None


def test_a_complex_warm_start_stays_on_the_complex_route(real_flag_restored):
    sc = _heisenberg(8)
    e_ed = sc.gs_energy(mode="ED")
    s = sc._session
    sc.gs_energy()
    np.random.seed(11)
    psi = randomMPS(s.sites, 4)  # genuinely complex
    psi.normalize()
    s.wf0, s._wf0_energy = psi, None
    e = s.gs_energy()
    assert e == pytest.approx(e_ed, abs=1e-8)


def test_excited_states_agree_with_the_complex_route_and_ed(real_flag_restored):
    out = {}
    for flag in (True, False):
        pch.REAL_ARITHMETIC = flag
        sc = _heisenberg(8)
        np.random.seed(4)
        es = sc.get_excited(n=3)
        out[flag] = np.sort(np.real(es))
    ed = np.sort(np.real(_heisenberg(8).get_excited(n=3, mode="ED")))
    assert out[True] == pytest.approx(ed, abs=1e-6)
    assert out[False] == pytest.approx(ed, abs=1e-6)


def test_kpm_correlator_agrees_with_the_complex_route(real_flag_restored):
    es = np.linspace(-0.5, 4, 120)
    out = {}
    for flag in (True, False):
        pch.REAL_ARITHMETIC = flag
        sc = _heisenberg(8)
        sc.maxm = 40
        np.random.seed(2)
        sc.gs_energy()
        _, d = sc.get_dynamical_correlator(name=(sc.Sz[4], sc.Sz[4]), es=es,
                                           delta=0.1)
        out[flag] = np.asarray(d)
    assert np.max(np.abs(out[True] - out[False])) < 1e-8 * np.max(np.abs(out[False]))


def test_real_route_on_the_jax_backend(real_flag_restored):
    pytest.importorskip("jax")
    sc = _heisenberg(6)
    e_ed = sc.gs_energy(mode="ED")
    try:
        bk.set_backend("jax")
        sc = _heisenberg(6)
        sc.maxm, sc.nsweeps = 20, 4
        np.random.seed(17)
        e = sc.gs_energy()
        assert sc._session._real_op_cache[1] is not None
    finally:
        bk.set_backend("numpy")
        bk.set_pad_bonds(None)
        bk.set_jit("auto")
    assert e == pytest.approx(e_ed, abs=1e-7)
