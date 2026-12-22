"""Energy variances contracted as two layers of the MPO of H, the purified
excited states with one MPO of H, and the many-body density of states from
the symmetry blocks of ED, on spin chains with J/r^2 or first-neighbor
exchange. References: dense matrices built here and ED."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, manybodydos, spinchain, vev
from dmrgpy.groundstate import session_energy_variance

VERSIONS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="the v3 extension is not compiled"))]
N = 8


def _site(op, i, n):
    return np.kron(np.kron(np.eye(2**i), op), np.eye(2**(n-1-i)))


def dense_exchange(n, reach):
    sz = np.diag([0.5, -0.5])
    sp = np.array([[0., 1.], [0., 0.]])
    H = 0
    for i in range(n):
        for j in range(i+1, min(n, i+reach+1)):
            f = _site(sp, i, n) @ _site(sp.T, j, n)
            H = H + (_site(sz, i, n) @ _site(sz, j, n)
                     + 0.5*(f + f.T))/(j-i)**2
    return H


def chain(version, maxm, nsweeps, C=0., reach=N, n=N):
    """S_i.S_j/(i-j)^2 up to the distance reach, plus C."""
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = sum((sc.Sx[i]*sc.Sx[j] + sc.Sy[i]*sc.Sy[j] + sc.Sz[i]*sc.Sz[j])
            * (1./(j-i)**2) for i in range(n)
            for j in range(i+1, min(n, i+reach+1)))
    sc.maxm, sc.nsweeps = maxm, nsweeps
    sc.set_hamiltonian(h + C if C else h)
    return sc


def dense_variance(sc, wf, reach=N):
    """||(H-E)|wf>||^2 of the state as a vector; H is the same with the
    two spin directions exchanged, so their order does not enter."""
    v = np.ones((1, 1))
    for a in sc._session.mps_site_arrays(wf.cpp_handle):
        a = np.asarray(a)
        v = np.tensordot(v, a, 1).reshape(-1, a.shape[2])
    v = v.reshape(-1)/np.linalg.norm(v)
    Hv = dense_exchange(N, reach) @ v
    return np.linalg.norm(Hv - np.vdot(v, Hv).real*v)**2


def variance(sc, wf):
    var = session_energy_variance(sc, sc.hamiltonian, wf)
    if var is None:
        var = vev.energy_variance(sc, sc.hamiltonian, wf=wf)
    return np.real(var)


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("version", VERSIONS)
def test_variance_of_loose_states_is_the_dense_one(version):
    sc = chain(version, maxm=5, nsweeps=2)
    es, wfs = sc.get_excited_states(n=2, purify=False)
    true = [dense_variance(sc, w) for w in wfs]
    assert min(true) > 1e-5
    assert np.allclose(sc.excited_variances, true, rtol=1e-6, atol=0.)
    gs = sc.get_gs()
    true = dense_variance(sc, gs)
    assert session_energy_variance(sc, sc.hamiltonian, gs) == pytest.approx(
        true, rel=1e-6)
    assert sc.gs_energy_fluctuation()**2 == pytest.approx(true, rel=1e-6)


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("C,reach", [(0., N), (1e3, 1)])
@pytest.mark.parametrize("version", VERSIONS)
def test_variance_of_a_random_state_with_a_constant_in_h(version, C, reach):
    """Var(H+C) = Var(H), on a complex state far from any eigenstate."""
    sc = chain(version, maxm=6, nsweeps=2, C=C, reach=reach)
    sc.gs_energy()
    wf = sc.random_mps()
    true = dense_variance(sc, wf, reach)
    assert true > 0.1
    assert session_energy_variance(sc, sc.hamiltonian, wf*2.) == \
        pytest.approx(true, rel=1e-6)


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("version", VERSIONS)
def test_variance_of_an_exact_state_is_below_the_rounding_of_e2(version):
    """At full bond dimension the variance is that of the solve, not the
    rounding of E^2 (1e-10 and above at E = 1e3)."""
    sc = chain(version, maxm=16, nsweeps=12, C=1e3, reach=1)
    sc.gs_energy()
    gs = sc.get_gs()
    assert abs(variance(sc, gs) - dense_variance(sc, gs, 1)) < 1e-12


@pytest.mark.filterwarnings("ignore")
def test_the_two_routes_of_python_agree(monkeypatch):
    """The two-layer contraction and the exact apply, also in a sector."""
    from dmrgpy.pyitensor import chain as pychain
    for sector in (None, dict(Sz=0)):
        sc = chain("python", maxm=6, nsweeps=3)
        if sector is not None:
            sc.set_conserved_sector(**sector)
        sc.gs_energy()
        gs = sc.get_gs()
        true = dense_variance(sc, gs)
        assert true > 1e-6
        for tol in (0., np.inf):
            monkeypatch.setattr(pychain, "VARIANCE_ROUND_TOL", tol)
            assert session_energy_variance(sc, sc.hamiltonian, gs) == \
                pytest.approx(true, rel=1e-6)
        monkeypatch.undo()


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("version", VERSIONS)
def test_purified_levels_are_the_ed_ones(version):
    sc = chain(version, maxm=16, nsweeps=12)
    sc.set_hamiltonian(sc.hamiltonian + 0.3*sc.Sz[0] + 2.)
    ed = np.sort(np.real(sc.get_excited(n=3, mode="ED")))
    es, wfs = sc.get_excited_states(n=3)
    assert np.allclose(np.real(es), ed, rtol=0., atol=1e-6)
    for e, w in zip(ed, wfs):
        assert w.aMb(sc.hamiltonian, w)/w.dot(w) == pytest.approx(e, abs=1e-6)


@pytest.mark.parametrize("model", ["Sz blocks", "parity blocks",
                                   "complex", "complex blocks"])
def test_ed_dos_moments_are_those_of_the_dense_spectrum(model):
    """(1/D) Tr T_k of H with its Sz blocks, with two parity blocks, and of
    a complex H that is one block (with a field along x) or has the Sz
    blocks."""
    n = 7
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sz[i]*sc.Sz[i+1]
        h = h + (0.4 if model == "parity blocks" else 1.)*sc.Sy[i]*sc.Sy[i+1]
        if model.startswith("complex"):
            h = h + 0.6*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
    for i in range(n):
        h = h + 0.1*(i+1)*sc.Sz[i]
        if model == "complex":
            h = h + 0.3*sc.Sx[i]
    sc.set_hamiltonian(h)
    M = np.asarray(sc.toMPO(h, mode="ED").SO.todense(), dtype=complex)
    levels = np.linalg.eigvalsh(M)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, _, rep = sc.get_dos(mode="ED", info=True)
    assert rep["band"] == pytest.approx((levels[0], levels[-1]), abs=1e-11)
    centre, scale = manybodydos._axis(levels[0], levels[-1])
    theta = np.arccos((levels - centre)/scale)
    exact = [np.mean(np.cos(k*theta)) for k in range(rep["nmoments"])]
    assert np.allclose(rep["moments"], exact, rtol=0., atol=1e-9)
