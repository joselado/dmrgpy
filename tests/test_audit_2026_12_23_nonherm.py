"""Non-Hermitian correlators on ED and the Arnoldi searches, against dense
matrices and exact sum rules."""
import numpy as np
import pytest
import scipy.linalg as dlg

from dmrgpy import fermionchain, spinchain
from dmrgpy.algebra import arnolditk
from dmrgpy.algebra import kpm as kpmalg
from dmrgpy.algebra.arpacktk import generalized_excited_states


@pytest.fixture(autouse=True)
def _ed_vectors_and_seed():
    """The Arnoldi searches on ED vectors, from a seeded start."""
    old = arnolditk.arnoldimode
    arnolditk.arnoldimode = "ED"
    np.random.seed(12345)
    yield
    arnolditk.arnoldimode = old


def _heisenberg(n):
    sc = spinchain.Spin_Chain(["S=1/2"] * n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
        h = h + sc.Sz[i] * sc.Sz[i + 1]
    return sc, h


def _dense(sc, op):
    return np.asarray(sc.get_ED_obj().get_operator(op).toarray())


def _field_chain():
    """Heisenberg chain of 4 sites, a field that splits every level and an
    imaginary one on the first site."""
    sc, h = _heisenberg(4)
    for i in range(4): h = h + (0.17 + 0.05 * i) * sc.Sz[i]
    sc.set_hamiltonian(h + 0.3j * sc.Sz[0])
    return sc


ES = np.linspace(-2.0, 4.0, 13)
DELTA = 0.15


def _excited_state(sc):
    """An excited eigenstate and i/(2 pi) <x|A (G^R - G^A) A|x> of A =
    Sz_1, by dense inversion, from its own complex energy."""
    levels, states = sc.get_excited_states(n=6, mode="ED")
    k = next(j for j in range(1, 6) if levels[j].real - levels[0].real > 0.3)
    H, A = _dense(sc, sc.hamiltonian), _dense(sc, sc.Sz[1])
    v = np.asarray(states[k].v).reshape(-1)
    v = v / np.linalg.norm(v)
    e = np.vdot(v, H @ v)
    assert abs(e.imag) > 0.05  # the complex part of the origin matters
    one = np.eye(len(v))
    ref = []
    for w in ES:
        g = [np.vdot(v, A @ np.linalg.solve((w + e + s * DELTA) * one - H,
                                            A @ v)) for s in (1j, -1j)]
        ref.append(1j * (g[0] - g[1]) / (2 * np.pi))
    return states[k], np.array(ref)


@pytest.mark.parametrize("submode", ["CVM", "INV", "EX"])
def test_ed_correlator_measures_the_given_state(submode):
    """wf0=x and set_gs(x) both measure x from <x|H|x>, as on DMRG. The
    ground state answered for wf0=x, 0.24 off a peak of 0.35, and after
    set_gs(x) the origin was the lowest level, 0.31 off."""
    sc = _field_chain()
    x, ref = _excited_state(sc)
    kw = dict(mode="ED", submode=submode, name=(sc.Sz[1], sc.Sz[1]),
              es=ES, delta=DELTA)
    ground = np.asarray(sc.get_dynamical_correlator(**kw)[1])
    y = np.asarray(sc.get_dynamical_correlator(wf0=x, **kw)[1])
    assert np.max(np.abs(y - ref)) < 1e-8
    # wf0= is for that call only
    again = np.asarray(sc.get_dynamical_correlator(**kw)[1])
    assert np.max(np.abs(again - ground)) < 1e-10
    sc.set_gs(x)
    y = np.asarray(sc.get_dynamical_correlator(**kw)[1])
    assert np.max(np.abs(y - ref)) < 1e-8


@pytest.mark.parametrize("how", ["wf0", "set_gs"])
def test_ed_nh_kpm_refuses_a_state_with_no_left_partner(how):
    """As on DMRG: a given right state has no biorthogonal left state."""
    sc = _field_chain()
    x = sc.get_excited_states(n=3, mode="ED")[1][2]
    kw = dict(mode="ED", submode="KPM", name=(sc.Sz[1], sc.Sz[1]),
              es=ES[:2], delta=DELTA, E_max=8.0, n=20)
    if how == "wf0": kw["wf0"] = x
    else: sc.set_gs(x)
    with pytest.raises(RuntimeError, match="left eigenvector"):
        sc.get_dynamical_correlator(**kw)


def test_nh_kpm_is_a_density_in_the_complex_plane():
    """H = Heisenberg + 0.3i Sz_tot is normal and its ground state a
    singlet, and Sz_0 reaches real levels only, so the integral of
    <Sz_0 delta(z-H) Sz_0> over the z plane is <Sz_0^2> = 1/4 (twice that
    of the upper half), and E_max at fixed E_max/n changes nothing. It was
    pi E_max^2/2 times this: 39.4 at E_max=10 and 157.8 at 20."""
    sc, h = _heisenberg(4)
    for i in range(4): h = h + 0.3j * sc.Sz[i]
    sc.set_hamiltonian(h)

    def density(es, delta, E_max, n):
        return np.asarray(sc.get_dynamical_correlator(mode="ED",
            submode="KPM", name=(sc.Sz[0], sc.Sz[0]), es=es, delta=delta,
            E_max=E_max, n=n)[1])
    step = 0.15
    es = np.arange(-1.5, 4.5, step)
    rows = [density(es, d, 10.0, 100) for d in step * (np.arange(12) + 0.5)]
    assert 2 * step**2 * np.sum(rows).real == pytest.approx(0.25, rel=0.02)
    few = np.array([0.3, 0.6, 0.75, 1.2])
    y1, y2 = density(few, step / 2, 10.0, 100), density(few, step / 2, 20.0, 200)
    assert np.max(np.abs(y1 - y2)) < 0.03 * np.max(np.abs(y1))


def test_nh_kpm_sparse_dagger_is_the_dense_one():
    """The recursion with the sparse conjugate transpose against the same
    one with the dense matrix, on random complex vectors."""
    sc = _field_chain()
    h = sc.get_ED_obj().get_hamiltonian()
    hm = np.asarray(h.toarray())
    rng = np.random.default_rng(0)
    a, b = rng.normal(size=(2, 16)) + 1j * rng.normal(size=(2, 16))
    E_max, n = 8.0, 60
    for z in (-1.2 + 0.1j, 0.4 - 0.2j):
        hs = (z * np.eye(16) - hm) / E_max
        mu = kpmalg.get_mu_n_nh(hs, hs.conj().T, a, b, n=n)
        ref = kpmalg.spec_from_moments_nh(mu, E_max)
        y = kpmalg.get_spec_kpm_nh(h, z, a, b, E_max, n=n)
        assert abs(y - ref) < 1e-10 * abs(ref)


@pytest.mark.parametrize("case", ["as given", "0.01 M", "A + 10 M"])
def test_generalized_levels_do_not_depend_on_the_scale_of_m(case):
    """A x = lambda M x by the recursive search against dense eigh, for a
    problem and two exact relabellings of it. A found state normalized to
    <s|s> = 1 was not projected out in <u|M|v>, and the lowest level came
    back three times in both relabelled ones."""
    n = 5
    rng = np.random.RandomState(2)
    fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
    a, m = 0, 1
    for i in range(n - 1):
        a = a + rng.random() * (fc.Cdag[i] * fc.C[i + 1]
                                + fc.Cdag[i + 1] * fc.C[i])
    for i in range(n - 1):
        a = a + rng.random() * (fc.N[i] - 0.5) * (fc.N[i + 1] - 0.5)
    for i in range(n): m = m + 0.5 * fc.N[i]
    fc.set_hamiltonian(a)
    A, M = {"as given": (a, m), "0.01 M": (a, 0.01 * m),
            "A + 10 M": (a + 10 * m, m)}[case]
    ed = fc.get_ED_obj()
    am, mm = [np.asarray(ed.MO2matrix(o).todense()) for o in (A, M)]
    exact = dlg.eigh(am, mm, eigvals_only=True)[:3]
    es, wfs = generalized_excited_states(fc, A, M, nwf=3, which="SR",
                                         tol=1e-6)
    assert np.sort(np.asarray(es).real) == pytest.approx(exact, rel=1e-5)
    X = np.array([np.asarray(w.v).reshape(-1) for w in wfs]).T
    G = X.conj().T @ mm @ X
    G = G / np.sqrt(np.outer(np.diag(G), np.diag(G)).real)
    assert np.max(np.abs(G - np.eye(3))) < 1e-6


@pytest.mark.parametrize("mode,keywords", [
    ("GS", {}), ("MRGS", {}), ("SM", dict(e=1.5)), ("LM", {})])
def test_mpsarnoldi_returns_the_energy_of_the_given_operator(mode, keywords):
    """The energy is <x|H|x> of the state returned, whatever shift the mode
    builds its Krylov space with: MRGS was off by n/2 and SM by e, and LM
    raised. GS and MRGS find the level of smallest real part."""
    sc, h = _heisenberg(6)
    h = h + 0.2j * sc.Sz[0]
    sc.set_hamiltonian(h)
    H = _dense(sc, h)
    e, wf = arnolditk.mpsarnoldi(sc, h, mode=mode, **keywords)
    e = complex(np.ravel(e)[0])
    v = np.asarray(wf[0].v).reshape(-1)
    assert e == pytest.approx(np.vdot(v, H @ v) / np.vdot(v, v), abs=1e-10)
    if mode in ("GS", "MRGS"):
        assert e.real == pytest.approx(np.linalg.eigvals(H).real.min(),
                                       abs=1e-4)


@pytest.mark.parametrize("e", [1.5, -1.5])
def test_mpsarnoldi_sm_orders_the_levels_by_magnitude(e):
    """The recursive search for the smallest |E| returns its states by |E|,
    whatever shift e builds the Krylov space, with <x|H|x> as energies."""
    sc, h = _heisenberg(6)
    h = h + 0.2j * sc.Sz[0]
    sc.set_hamiltonian(h)
    H = _dense(sc, h)
    es, wfs = arnolditk.mpsarnoldi(sc, h, mode="SM", e=e, nwf=3,
                                   recursive_arnoldi=True)
    own = [np.vdot(w.v, H @ w.v) / np.vdot(w.v, w.v) for w in wfs]
    assert np.max(np.abs(es - np.array(own))) < 1e-10
    assert np.all(np.diff(np.abs(es)) > -1e-10)
