"""The ED device switch (edtk/device.py): with device.set_backend("jax")
the KPM moments, the Krylov solve inside each round of the deflated
eigensolver and the real-time step run through JAX, and every result is
the host one to rounding. The suite runs it on whatever device JAX has,
the CPU in practice; MIN_DIM is lowered so small chains take the route.
"""
import os
import subprocess
import sys
import warnings

import numpy as np
import pytest
import scipy.sparse as sp

pytest.importorskip("jax")

from dmrgpy import spinchain, fermionchain
from dmrgpy.algebra import algebra, kpm
from dmrgpy.edtk import device, tdtk


@pytest.fixture
def on(monkeypatch):
    """The switch on, MIN_DIM lowered, ED's sparse path forced at every
    dimension (algebra.maxsize), and a count of the device calls, so that
    a test that never reached the device fails."""
    monkeypatch.setattr(device, "MIN_DIM", 64)
    monkeypatch.setattr(device, "_WARNED", set())
    monkeypatch.setattr(algebra, "maxsize", 8)
    calls = {"lanczos": 0, "kpm": 0, "step": 0}
    for name, key in (("lowest_hermitian", "lanczos"),
                      ("kpm_moments", "kpm")):
        f = getattr(device, name)

        def counted(*a, _f=f, _k=key, **k):
            calls[_k] += 1
            return _f(*a, **k)
        monkeypatch.setattr(device, name, counted)
    init = device.Stepper.__init__

    def counted_init(self, *a, **k):
        calls["step"] += 1
        init(self, *a, **k)
    monkeypatch.setattr(device.Stepper, "__init__", counted_init)
    device.set_backend("jax")
    yield calls
    device.set_backend("numpy")


def _both(f):
    """f() on the host, then on the device."""
    device.set_backend("numpy")
    a = f()
    device.set_backend("jax")
    b = f()
    return a, b


def _spin(n, field=0.0, J=1.0, seed=None):
    sc = spinchain.Spin_Chain(["S=1/2"] * n)
    h = 0
    for i in range(n - 1):
        h = h + J * (sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
                     + sc.Sz[i] * sc.Sz[i + 1])
    if seed is not None:
        rng = np.random.default_rng(seed)
        for i in range(n):
            h = h + float(rng.normal()) * sc.Sz[i] \
                + 0.3 * float(rng.normal()) * sc.Sx[i]
    h = h + field * sc.Sz[0]
    sc.set_hamiltonian(h)
    return sc


def _fermion(n):
    fc = fermionchain.Fermionic_Chain(n)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i] * fc.C[i + 1] + fc.Cdag[i + 1] * fc.C[i] \
            + 0.7 * fc.N[i] * fc.N[i + 1]
    fc.set_hamiltonian(h)
    return fc


def _matrix(chain):
    return chain.get_ED_obj().get_hamiltonian()


@pytest.mark.parametrize("model,nlev", [
    ("ferro", 1), ("ferro", 4), ("ferro", 8),
    ("afm", 4), ("random", 4), ("fermion", 4)])
def test_levels_match_the_host(on, model, nlev):
    """Every level, the copies of a multiplet included (the 13-fold
    ferromagnetic ground level of 12 sites), elementwise against the host
    solve, and the vectors are eigenvectors."""
    chain = {"ferro": lambda: _spin(12, J=-1.0),
             "afm": lambda: _spin(12),
             "random": lambda: _spin(12, seed=1),
             "fermion": lambda: _fermion(12)}[model]()
    h = _matrix(chain)
    (e0, _), (e1, v1) = _both(lambda: algebra.lowest_states(h, n=nlev))
    assert len(e1) == nlev
    assert np.abs(np.asarray(e0) - np.asarray(e1)).max() < 1e-12
    for e, v in zip(e1, v1):
        assert np.linalg.norm(h @ v - e * v) < 1e-10
    if model == "ferro":
        assert np.asarray(e1) == pytest.approx(-11 / 4, abs=1e-12)
    assert on["lanczos"] >= 1


def test_complex_hamiltonian_and_small_units(on):
    """The complex route (a chiral term makes H complex), and the same H in
    units of 1e-6, where the deflation runs at unit scale (finding 20 of
    the 2026-09-25b audit)."""
    sc = spinchain.Spin_Chain(["S=1/2"] * 10)
    h = 0
    for i in range(9):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] \
            + sc.Sz[i] * sc.Sz[i + 1]
    for i in range(8):
        h = h + 0.3 * (sc.Sx[i] * sc.Sy[i + 1] - sc.Sy[i] * sc.Sx[i + 1])
    sc.set_hamiltonian(h)
    H = _matrix(sc)
    assert np.any(H.data.imag)
    for s in (1.0, 1e-6):
        (e0, _), (e1, _) = _both(lambda: algebra.lowest_states(s * H, n=4))
        assert np.abs(np.asarray(e0) - np.asarray(e1)).max() < 1e-12 * s
    assert on["lanczos"] >= 2


def test_public_ground_state_and_sector(on):
    """gs_energy() of a chain, and the same in the Sz=0 sector."""
    def solve(sector):
        sc = _spin(12, field=0.1)
        if sector:
            sc.set_conserved_sector(Sz=0)
        return sc.gs_energy(mode="ED")
    for sector in (False, True):
        a, b = _both(lambda: solve(sector))
        assert abs(a - b) < 1e-12
    assert on["lanczos"] == 2


def test_kpm_correlator_matches_the_host(on):
    def corr():
        sc = _spin(10, field=0.2)
        _, y = sc.get_dynamical_correlator(
            name=(sc.Sz[3], sc.Sz[3]), delta=0.1, mode="ED", submode="KPM",
            es=np.linspace(-0.5, 4, 100))
        return np.asarray(y)
    a, b = _both(corr)
    assert np.abs(a - b).max() < 1e-12 * np.abs(a).max()
    assert on["kpm"] == 1 and on["lanczos"] >= 2


def test_kpm_divergence_still_raises(on):
    """A matrix whose spectrum leaves [-1,1] raises the host's error."""
    H = _matrix(_spin(10)).tocsr()
    M = 2.0 * H / abs(H).sum(axis=1).max()  # spectrum up to 2
    rng = np.random.default_rng(0)
    v = rng.standard_normal(H.shape[0]) + 0j
    with pytest.raises(RuntimeError, match="KPM moments diverging"):
        kpm.get_moments_vivj(M, v, v, n=400)
    assert on["kpm"] == 1


@pytest.mark.parametrize("offset", [0.0, 20.0])
@pytest.mark.parametrize("t", [0.1, -0.3])
def test_time_step_matches_expm_multiply(on, offset, t):
    """One step against expm_multiply, with a constant offset of +20 in H,
    the case of finding 17 of the 2026-09-24c audit."""
    H = _matrix(_spin(10, field=0.3)) + offset * sp.identity(1024)
    rng = np.random.default_rng(1)
    w = rng.standard_normal(1024) + 1j * rng.standard_normal(1024)
    w /= np.linalg.norm(w)
    ref = tdtk.evolve(w, H, t=t)
    out = tdtk.stepper(H, t)(w)
    assert isinstance(tdtk.stepper(H, t), device.Stepper)
    assert np.abs(out - ref).max() < 1e-13


def test_public_real_time_matches_the_host(on):
    from dmrgpy import timedependent

    def run():
        sc = _spin(10, field=0.3)
        _, cs = timedependent.evolution_ABA(sc, A=sc.Sz[0], B=sc.Sz[5],
                                            nt=10, dt=0.1, mode="ED")
        return np.asarray(cs)
    a, b = _both(run)
    assert np.abs(a - b).max() < 1e-12
    assert on["step"] == 1


def test_non_hermitian_stays_on_the_host_and_warns_once(on):
    H = _matrix(_spin(8)).tocsr()
    A = H + 0.2 * sp.diags(np.linspace(0, 1, 256)) @ sp.random(
        256, 256, density=0.02, random_state=2)
    w = np.ones(256, dtype=complex) / 16.
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        step = tdtk.stepper(A, 0.1)
        tdtk.stepper(A, 0.1)
    assert not isinstance(step, device.Stepper)
    msgs = [str(r.message) for r in rec if "device switch" in str(r.message)]
    assert len(msgs) == 1
    assert np.abs(step(w) - tdtk.evolve(w, A, t=0.1)).max() == 0.


def test_switch_names_and_import_path():
    with pytest.raises(ValueError):
        device.set_backend("cupy")
    code = ("import sys, dmrgpy.edtk.device, dmrgpy.algebra.algebra; "
            "print('jax' in sys.modules)")
    # this checkout's src, as tests/conftest.py puts it first: without it
    # the child imports whatever dmrgpy site-packages holds, or none
    src = os.path.abspath(os.path.join(os.path.dirname(
        os.path.abspath(__file__)), "..", "src"))
    env = dict(os.environ, PYTHONPATH=src)
    out = subprocess.run([sys.executable, "-c", code], capture_output=True,
                         text=True, check=True, env=env).stdout.split()[-1]
    assert out == "False"
