"""ED: thermal averages of Hermitian and non-Hermitian Hamiltonians, the
lowest levels above a large gap, the TD series, the full-space matrix of an
operator, and a temperature sweep of the purified state."""
import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import (spinchain, fermionchain, bosonchain, parafermionchain,
                    mixedchain, multioperator, thermal)
from dmrgpy.algebra import algebra
from dmrgpy.edtk import timedependent as edtd


def _fermions(h1):
    """Free fermions with H = sum_ij h1[i,j] C^dagger_i C_j"""
    n = len(h1)
    fc = fermionchain.Fermionic_Chain(n)
    fc.set_hamiltonian(sum(float(h1[i, j])*fc.Cdag[i]*fc.C[j] for i in range(n)
                           for j in range(n) if h1[i, j] != 0.))
    return fc


def _hopping(n, right=1., left=1., mu=0.):
    return (mu*np.eye(n) - right*np.eye(n, k=-1) - left*np.eye(n, k=1)
            + np.diag(0.1*np.arange(n)))


def _fermi(h1, T):
    """<C^dagger_i C_j> = [1/(e^{h1/T}+1)]_{ji}, Hermitian or not"""
    return np.linalg.inv(sla.expm(h1/T) + np.eye(len(h1))).T


# ---------------------------------------------------------- thermal averages

@pytest.mark.parametrize("T", [0.3, 1.0, 20.0])
def test_thermal_average_of_a_non_hermitian_hamiltonian(T):
    """Hatano-Nelson fermions: the density and the correlation matrix are
    the ones of the free-fermion trace"""
    h1 = _hopping(6, right=np.exp(0.4), left=np.exp(-0.4))
    fc = _fermions(h1)
    ref = _fermi(h1, T)
    cm = fc.get_correlation_matrix(T=T, mode="ED")
    assert np.max(np.abs(cm - ref)) < 1e-9
    assert np.max(np.abs(cm - cm.conj().T)) > 1e-3
    assert fc.vev(fc.N[0], T=T, mode="ED") == pytest.approx(ref[0, 0],
                                                            abs=1e-9)


def test_thermal_average_at_an_exceptional_point():
    """One-way hopping has no basis of eigenvectors; the trace exists"""
    h1 = np.eye(4, k=1) + 0.3*np.eye(4)
    fc = _fermions(h1)
    cm = fc.get_correlation_matrix(T=0.7, mode="ED")
    assert np.max(np.abs(cm - _fermi(h1, 0.7))) < 1e-10


def test_non_hermitian_average_out_of_reach_is_refused(monkeypatch):
    fc = _fermions(_hopping(6, right=1.5, left=0.7))
    monkeypatch.setattr(algebra, "maxsize", 5)
    with pytest.raises(NotImplementedError):
        fc.vev(fc.N[0], T=1.0, mode="ED")


def test_thermal_average_above_the_dense_cap():
    """4096 states in blocks of fixed particle number, against the Fermi
    function"""
    h1 = _hopping(12)
    fc = _fermions(h1)
    ref = _fermi(h1, 0.8)
    cm = fc.get_correlation_matrix(T=0.8, mode="ED")
    assert np.max(np.abs(cm - ref)) < 1e-9
    for T in (0.8, 0.4):
        e = np.trace(h1@_fermi(h1, T).T)
        assert fc.vev(fc.hamiltonian, T=T, mode="ED") == pytest.approx(
            e, abs=1e-8)


@pytest.mark.parametrize("sector", [None, 0])
def test_hermitian_thermal_average_equals_the_dense_trace(sector):
    """A complex spin Hamiltonian, in the full space and in a sector, with
    an operator that is not Hermitian"""
    n = 6
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = sum(sc.SS(i, i+1) + 0.4*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
            for i in range(n-1)) + 0.3*sc.Sz[0]
    sc.set_hamiltonian(h)
    full = sc.get_ED_obj()
    H = full.MO2matrix(sc.hamiltonian).toarray()
    op = sc.Sx[0]*sc.Sx[3] + sc.Sy[0]*sc.Sy[3] \
        + 1j*(sc.Sx[0]*sc.Sy[3] - sc.Sy[0]*sc.Sx[3])
    O = full.MO2matrix(op).toarray()
    keep = np.arange(2**n)
    if sector is not None:
        sz = np.diag(full.MO2matrix(sum(sc.Sz[i] for i in range(n)))
                     .toarray()).real
        keep = np.flatnonzero(np.abs(sz - sector) < 1e-9)
        sc.set_conserved_sector(Sz=sector)
    H, O = H[np.ix_(keep, keep)], O[np.ix_(keep, keep)]
    for T in (0.4, 2.0):
        r = sla.expm(-H/T)
        assert sc.vev(op, T=T, mode="ED") == pytest.approx(
            np.trace(r@O)/np.trace(r), abs=1e-10)


# --------------------------------------------------------------- the levels

@pytest.mark.parametrize("g", [0., 0.1])
@pytest.mark.parametrize("c", [0., 0.5])
def test_levels_above_a_large_gap(c, g):
    """The vacuum at c and one fermion at 18 and more: 4096 states, on the
    Lanczos route, and on the Arnoldi one with nonreciprocal hopping,
    which has the same levels"""
    L = 12
    h1 = (20.*np.eye(L) - np.exp(g)*np.eye(L, k=-1)
          - np.exp(-g)*np.eye(L, k=1))
    fc = _fermions(h1)
    if c != 0.:
        fc.set_hamiltonian(fc.hamiltonian + c)
    e1 = 20. - 2.*np.cos(np.pi*np.arange(1, L+1)/(L+1))
    ref = c + np.concatenate([[0.], e1[:3]])
    es = np.sort(np.real(fc.get_excited(n=4, mode="ED")))
    assert len(es) == 4
    assert np.max(np.abs(es - ref)) < 1e-6
    if g == 0.:
        assert fc.get_gap(mode="ED") == pytest.approx(e1[0], abs=1e-7)


# ------------------------------------------------------------ the TD series

@pytest.mark.parametrize("shift", [0., 50.])
def test_ed_time_series_is_the_eigenbasis_sum(shift):
    """<GS|A e^{i(H-E0)t} B|GS>, for a complex H and A != B^dagger, over a
    time long against the inverse bandwidth"""
    n = 7
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = sum(sc.SS(i, i+1) + 0.4*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
            for i in range(n-1)) + 0.3*sc.Sz[0] + 0.2*sc.Sx[1] + shift
    sc.set_hamiltonian(h)
    ed = sc.get_ED_obj()
    pair = (sc.Sx[0], sc.Sy[3])
    ts, cs = edtd.evolution_DC(ed, h=sc.hamiltonian, name=pair, nt=700,
                               dt=0.1)
    gs = np.asarray(ed.get_gs_array()).reshape(-1)
    e, U = np.linalg.eigh(ed.get_hamiltonian().toarray())
    left = (gs.conj()@ed.MO2matrix(pair[0]))@U
    right = U.conj().T@(ed.MO2matrix(pair[1])@gs)
    ref = np.exp(1j*np.outer(ts, e - e[0]))@(left*right)
    assert np.max(np.abs(cs - ref)) < 1e-9


# ------------------------------------------------- the matrix of an operator

def _spins():
    sc = spinchain.Spin_Chain(["S=1/2", "S=1", "S=3/2", "S=1/2", "S=1"])
    h = sum(sc.SS(i, i+1) for i in range(4))
    return sc, [h + 0.3*sc.Sz[1]*sc.Sz[1] + 1j*sc.Sx[0]*sc.Sy[0],
                0.7*sc.Sx[0]*sc.Sy[2]*sc.Sz[4]*sc.Sx[2] + 0.2, sc.Sy[3]]


def _longrange(fc):
    """Hopping between all pairs, pairing, interactions and odd operators"""
    n = len(fc.C)
    h = sum((0.3 + 0.1j*(i-j))*fc.Cdag[i]*fc.C[j] for i in range(n)
            for j in range(n))
    h = h + 0.4*fc.C[0]*fc.C[n-1] + 1.5*fc.N[1]*fc.N[n-2]
    return fc, [h, fc.Cdag[n-1], fc.C[0]*fc.Cdag[2]*fc.C[n-1] + fc.C[3]]


def _bosons():
    bc = bosonchain.Bosonic_Chain(4, maxnb=[2, 4, 3, 5])
    h = sum(bc.Adag[i]*bc.A[j] for i in range(4) for j in range(4))
    return bc, [h + 0.5*bc.N[1]*bc.N[1], bc.A[2]]


def _parafermions():
    pc = parafermionchain.Parafermionic_Chain(5, Z=3)
    h = sum(pc.Chid[i]*pc.Psi[j] for i in range(5) for j in range(5))
    return pc, [h + h.get_dagger() + pc.N[2], pc.Chi[4]]


def _mixed():
    mc = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F", "1", "F"])
    h = (mc.Cdagup[0]*mc.Cup[4] + 0.5*mc.Cdagdn[4]*mc.Cdn[2]
         + mc.Sx[1]*mc.Sx[3] + mc.Sy[1]*mc.Sy[3]*mc.Nup[2]
         + 0.6j*mc.Sz[3]*mc.Cdagup[2]*mc.Cdn[0])
    return mc, [h, mc.Cup[4]]


@pytest.mark.parametrize("make", [
    _spins,
    lambda: _longrange(fermionchain.Fermionic_Chain(8)),
    lambda: _longrange(fermionchain.Spinful_Fermionic_Chain(4)),
    _bosons,
    _parafermions,
    _mixed,
], ids=["spins", "fermions", "spinful", "bosons", "parafermions", "mixed"])
def test_operator_matrix_equals_the_product_of_site_matrices(make,
                                                             monkeypatch):
    chain, ops = make()
    chain.set_hamiltonian(ops[0] + ops[0].get_dagger())
    ed = chain.get_ED_obj()
    for op in ops:
        new = multioperator.MO2matrix(op, ed)
        monkeypatch.setattr(multioperator, "local_build", False)
        old = multioperator.MO2matrix(op, ed)
        monkeypatch.setattr(multioperator, "local_build", True)
        assert abs(old).max() > 0.1
        assert abs(new - old).max() < 1e-13


def test_spin_operator_matrix_equals_the_kronecker_product():
    """The order of the sites in the basis, against numpy alone"""
    sc = spinchain.Spin_Chain(["S=1/2"]*8)
    sc.set_hamiltonian(sc.Sz[0])
    sx = np.array([[0., .5], [.5, 0.]])
    sy = np.array([[0., -.5j], [.5j, 0.]])
    sz = np.diag([.5, -.5])
    ref = np.eye(1)
    for m in (sx, np.eye(2), sy@sz, sz, sz, sx, sy, sz):
        ref = np.kron(m, ref)  # the first spin runs fastest
    op = (sc.Sx[0]*sc.Sy[2]*sc.Sz[2]*sc.Sz[3]*sc.Sz[4]*sc.Sx[5]*sc.Sy[6]
          * sc.Sz[7])
    new = sc.get_ED_obj().MO2matrix(op).toarray()
    assert np.max(np.abs(new - ref)) < 1e-15
    # the global spin flip, with one entry per row and all digits moved
    flip = 1.
    for i in range(8):
        flip = flip*(2.*sc.Sx[i])
    new = sc.get_ED_obj().MO2matrix(flip).toarray()
    assert np.max(np.abs(new - np.eye(2**8)[::-1])) < 1e-15


# ------------------------------------------------------- the purified state

@pytest.mark.parametrize("mode", ["DMRG", "ED"])
def test_temperature_sweep_of_one_purified_chain(mode, monkeypatch):
    """The band edges are solved once per Hamiltonian, and every
    temperature, up or down, gives the Boltzmann energy of the Hamiltonian
    in force"""
    n = 3
    calls = []
    edges = thermal.band_edges
    monkeypatch.setattr(thermal, "band_edges",
                        lambda *a: calls.append(1) or edges(*a))
    tc = thermal.Thermal_Spin_Chain(["S=1/2"]*n, T=1.0, mode=mode,
                                    itensor_version="python")

    def model(c, jz):
        return sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                   + jz*c.Sz[i]*c.Sz[i+1] for i in range(n-1))
    for k, jz in enumerate((1.0, -2.0)):
        sc = spinchain.Spin_Chain(["S=1/2"]*n)
        sc.set_hamiltonian(model(sc, jz))
        e = np.linalg.eigvalsh(sc.get_ED_obj().get_hamiltonian().toarray())
        h = model(tc, jz)
        tc.set_hamiltonian(h)
        for T in (2.0, 0.5, 1.0):
            tc.T = T
            tc.get_gs()
            p = np.exp(-(e - e[0])/T)
            assert tc.MBChain.vev(h, mode=mode).real == pytest.approx(
                np.sum(p*e)/np.sum(p), abs=1e-5)
        assert len(calls) == k+1


def test_a_level_at_zero_is_not_lost_by_the_sparse_searches():
    """ARPACK applies H to its start vector, which leaves nothing on an
    eigenvector at exactly zero energy, as the vacuum of fermions with a
    positive onsite energy. The searches of the Kondo and ESR spectra and
    the band edges return it all the same."""
    import scipy.sparse as sp
    from dmrgpy.algebra import algebra
    from dmrgpy.esrtk import spectrum
    from dmrgpy.kondospectrumtk import krylovkondo
    rng = np.random.default_rng(1)
    n = 2500
    d = np.concatenate([[0.], 1. + 9.*np.sort(rng.random(n-1))])
    o = 0.05*rng.random(n-1)
    o[0] = 0. # state 0 is an eigenvector at E=0
    H = sp.diags([o, d, o], [-1, 0, 1], format="csr")
    ref = np.linalg.eigvalsh(H.toarray())
    for w in (krylovkondo.low_states(H, 0.05)[0],
              spectrum._low_states(H, 0.5)[0]):
        assert np.max(np.abs(w[:4] - ref[:4])) < 1e-9
    w, v = algebra.hermitian_edge(-H, which="LA")
    assert abs(w[0]) < 1e-9
    assert abs(abs(v[0, 0]) - 1.) < 1e-9


@pytest.mark.parametrize("phase", [0., .7])
@pytest.mark.parametrize("same", [True, False])
def test_kpm_moments_are_the_chebyshev_sums(phase, same):
    """mu_k = <vj|T_k(H)|vi>, for a real and for a complex H."""
    from dmrgpy.algebra import kpm
    rng = np.random.default_rng(3)
    a = rng.normal(size=(40, 40)) + 1j*np.sin(phase)*rng.normal(size=(40, 40))
    h = a + a.conj().T
    h = h/(1.05*np.max(np.abs(np.linalg.eigvalsh(h))))
    vi = rng.normal(size=40) + 1j*np.sin(phase)*rng.normal(size=40)
    vj = vi if same else rng.normal(size=40)
    e, u = np.linalg.eigh(h)
    w = (u.T@vj.conj())*(u.conj().T@vi)
    for n in (1, 2, 3, 30, 31):
        exact = [np.sum(w*np.cos(k*np.arccos(e))) for k in range(n)]
        got = kpm.get_moments_vivj_python(h, vi, vj, n=n)
        assert np.max(np.abs(got - exact)) < 1e-10


@pytest.mark.parametrize("dm", [0., .3])
def test_correction_vector_above_two_thousand_states(dm):
    """The pair of resolvents of 11 spins against a direct solve."""
    from scipy.sparse import identity
    from scipy.sparse.linalg import spsolve
    from dmrgpy import spinchain
    from dmrgpy.edtk import dynamics
    n, w, delta = 11, .4, .2
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = .3*sc.Sz[0]
    for i in range(n - 1):
        h = h + sc.Sz[i]*sc.Sz[i + 1] + .2*sc.Sx[i]*sc.Sx[i + 1]
        h = h + dm*(sc.Sx[i]*sc.Sy[i + 1] - sc.Sy[i]*sc.Sx[i + 1])
    ed = sc.get_ED_obj()
    H, A = ed.get_operator(h).tocsc(), ed.get_operator(sc.Sz[5]).tocsc()
    v = np.random.default_rng(1).normal(size=2**n)
    v = v/np.linalg.norm(v)
    one = identity(2**n, format="csc", dtype=complex)
    got = dynamics.solve_cv_pair(H, v, A, A, w, delta=delta)
    b = A@v
    exact = [b@spsolve((w + s*1j*delta)*one - H, b) for s in (1, -1)]
    # only the difference enters the correlator
    assert got[0] - got[1] == pytest.approx(exact[0] - exact[1], abs=1e-6)
