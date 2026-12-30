"""The levels of a Hermitian chain and the check of a CBE ground state
(hunt of the night of 2026-12-30)."""
import pickle
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="the v3 extension is not compiled"))


def _heisenberg(version, L=6):
    s = spinchain.Spin_Chain(["S=1/2"]*L, itensor_version=version)
    s.set_hamiltonian(sum(a[i]*a[i+1] for a in (s.Sx, s.Sy, s.Sz)
                          for i in range(L-1)) + 0.3*s.Sz[0] - 0.2*s.Sz[3])
    return s


@pytest.mark.parametrize("version", [V3, "python"])
def test_levels_in_a_span_under_a_large_penalty(version):
    """The levels of H in the span of its eigenstates, given in any order. The
    rounding of a penalty of 1e12 made the matrix of H between them look
    non-Hermitian, and its eigenvalues came in no order"""
    from dmrgpy.algebra.krylov import rediagonalize
    L, u, P = 6, 1e4, 1e8
    r = np.random.RandomState(3)
    h = np.diag(0.5*r.randn(L))
    for i in range(L-1):
        h[i, i+1] = h[i+1, i] = -(1+0.4*r.randn())
    e = np.linalg.eigvalsh(h)
    exact = np.sort([e[i]+e[j] for i in range(L) for j in range(i)])[:5]
    s = fermionchain.Fermionic_Chain(L, itensor_version=version)
    N = sum(s.N)
    H0 = sum(h[i, j]*s.Cdag[i]*s.C[j] for i in range(L) for j in range(L)
             if h[i, j] != 0)
    s.set_hamiltonian(H0)
    s.set_conserved_sector(Nf=2)
    ws = s.get_excited_states(n=5)[1]
    s.set_conserved_sector()
    ws = [s.promote_mps(w) if version == 3 else w for w in ws]
    H = s.toMPO(u*(H0+P*(N-2)*(N-2)))
    for k in range(6):
        es, vs = rediagonalize(H, [ws[i] for i in r.permutation(5)])
        assert np.asarray(es)/u == pytest.approx(exact, abs=1e-5)
        assert [np.real(v.aMb(H0, v)) for v in vs] == pytest.approx(
            exact, abs=1e-5)


def test_chain_that_changed_backend_pickles():
    """The key of the Hamiltonian sent held the session of v3"""
    if not cppext.available(3): pytest.skip("the v3 extension is not compiled")
    s = _heisenberg(3)
    s.gs_energy()
    s.setup_python()
    assert pickle.loads(pickle.dumps(s)).gs_energy() == pytest.approx(
        s.gs_energy(mode="ED"), abs=1e-8)


@pytest.mark.parametrize("sector", [None, 0])
@pytest.mark.parametrize("version", [V3, "python"])
def test_levels_with_a_state_that_is_no_eigenstate(version, sector):
    """The state set by hand was taken as the lowest level, and the others
    were orthogonal to it: -2.5461 for a ground state at -2.5556"""
    s = _heisenberg(version)
    if sector is not None: s.set_conserved_sector(Sz=sector)
    exact = s.get_excited(n=3, mode="ED")
    x = (s.Sz[2]*s.get_gs()).normalize()
    s.set_gs(x)
    ex = np.real(x.aMb(s.hamiltonian, x))
    with pytest.warns(RuntimeWarning, match="set by hand"):
        es, ws = s.get_excited_states(n=3)
    assert es == pytest.approx(exact, abs=1e-7)
    assert [np.real(w.aMb(s.hamiltonian, w)) for w in ws] == pytest.approx(
        exact, abs=1e-7)
    with pytest.warns(RuntimeWarning, match="set by hand"):
        assert s.get_excited(n=1) == pytest.approx(exact[:1], abs=1e-7)
    # the chain keeps the state it was given
    assert s.gs_energy() == pytest.approx(ex, abs=1e-8)
    assert abs(s.get_gs().dot(x)) == pytest.approx(1., abs=1e-8)
    assert s.vev(s.Sz[1]) == pytest.approx(x.aMb(s.Sz[1], x), abs=1e-7)


@pytest.mark.parametrize("version", [V3, "python"])
def test_levels_from_an_eigenstate_set_by_hand(version):
    """An excited eigenstate stays the first state of the search"""
    s = _heisenberg(version)
    exact = s.get_excited(n=3, mode="ED")
    ws = s.get_excited_states(n=3)[1]
    s.set_gs(ws[1])
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        es = s.get_excited(n=3)
    assert not any("on a copy of the chain" in str(m.message) for m in seen)
    assert np.sort(es) == pytest.approx(exact, abs=1e-6)


@pytest.mark.parametrize("version", [V3, "python"])
def test_cbe_ground_state_that_maxm_truncates_warns(version):
    """Free fermions: CBE kept no record of its sweeps, so a ground state cut
    by maxm came with no warning"""
    L = 16
    h = sum(t*(np.eye(L, k=d) + np.eye(L, k=-d))
            for d, t in ((1, -1.), (2, 0.7), (4, 0.5))) + 0.1*np.eye(L)
    e = np.linalg.eigvalsh(h)
    exact = e[e < 0].sum()
    for maxm, cut in ((10, True), (100, False)):
        s = fermionchain.Fermionic_Chain(L, itensor_version=version)
        s.set_hamiltonian(sum(h[i, j]*s.Cdag[i]*s.C[j] for i in range(L)
                              for j in range(L) if h[i, j] != 0))
        s.dmrg_method, s.maxm = "CBE", maxm
        with warnings.catch_warnings(record=True) as seen:
            warnings.simplefilter("always")
            error = s.gs_energy() - exact
        c = s.gs_certificate
        warned = any("maxm" in str(m.message) for m in seen)
        assert warned == cut and c["truncated"] == cut
        if cut: assert error/10 < c["error"] < 10*error
        else: assert error < 1e-8 and c["converged"]
