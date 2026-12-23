"""Imaginary time of a start without the ground state, exponentials on large
spins, the shared Krylov space of the ED ROOTN, KPM in a sector in real
arithmetic, the eigensolver of the NRG spin multiplets, and non-Hermitian
levels closer than their residual, against exact results."""
import warnings

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from dmrgpy import cppext, nhlevels, nrgspectral, spinchain
from dmrgpy.algebra import rootn
from dmrgpy.edtk.edchain import State
from dmrgpy.mps import MPS

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 extension not compiled"))
BACKENDS = [V3, "python"]


def _bond(sc, i, j):
    return sc.Sx[i]*sc.Sx[j] + sc.Sy[i]*sc.Sy[j] + sc.Sz[i]*sc.Sz[j]


def _heisenberg(sc):
    return sum(_bond(sc, i, i+1) for i in range(sc.ns-1))


def _dense(sc, op):
    M = sc.get_ED_obj().MO2matrix(op)
    return np.array(M.todense() if hasattr(M, "todense") else M)


def _product(sc, vectors):
    """The product MPS of one vector per site"""
    arrays = [np.array(x, dtype=complex).reshape(1, -1, 1) for x in vectors]
    return MPS(sc, cpp_handle=sc._session.mps_from_site_arrays(arrays)).copy()


def _mps(sc, v):
    """The MPS of a dense vector of a chain of spins 1/2 in the ED basis,
    whose first site is the slowest index"""
    arrays, M = [], np.array(v, dtype=complex).reshape(1, -1)
    for _ in range(sc.ns-1):
        a = M.shape[0]
        U, S, Vh = np.linalg.svd(M.reshape(2*a, -1), full_matrices=False)
        k = max(1, int(np.sum(S > 1e-14*S[0])))
        arrays.append(U[:, :k].reshape(a, 2, k))
        M = S[:k, None]*Vh[:k]
    arrays.append(M.reshape(-1, 2, 1))
    return MPS(sc, cpp_handle=sc._session.mps_from_site_arrays(arrays)).copy()


# ------------------------------------------------------- imaginary time

TILTED = np.array([np.cos(0.4), np.sin(0.4)*np.exp(0.7j)])


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("b,tau", [(0.2, 115.2), (0.18, 128.)])
def test_a_late_turn_does_not_bring_back_the_ground_state(backend, b, tau):
    """A dimer in a pure triplet and a free spin that turns in its field at
    a late time. The ground state is a singlet of the dimer, 4 below, which
    the start does not hold"""
    J, a = 4., 1e-4
    sc = spinchain.Spin_Chain(["S=1/2"]*3, itensor_version=backend)
    sc.maxm = 10
    h = J*_bond(sc, 1, 2) + b*sc.Sz[0]
    sc.set_hamiltonian(h)
    wf = _product(sc, [[np.sqrt(1.-a*a), a], TILTED, TILTED])
    taus, e = sc.evolve_imaginary_time_and_measure(h, wf, tau)
    r = np.log(a*a/(1.-a*a)) + 2.*b*taus[-1]
    assert r > 5. # the spin has turned
    assert np.real(e[-1]) == pytest.approx(J/4. - 0.5*b*np.tanh(0.5*r),
                                           abs=2e-3)


def test_ed_imaginary_time_keeps_an_excited_eigenstate():
    """A tilted ferromagnet is an eigenstate of the antiferromagnetic
    chain, its highest level, at every tau"""
    n = 6
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = _heisenberg(sc)
    sc.set_hamiltonian(h)
    v = np.ones(1)
    for _ in range(n): v = np.kron(v, TILTED)
    wf = State(v, sc.get_ED_obj())
    taus, e = sc.evolve_imaginary_time_and_measure(h, wf, 100., mode="ED")
    assert np.max(np.abs(np.real(e)-(n-1)/4.)) < 1e-8


# --------------------------------------------------------- exponentials

@pytest.mark.parametrize("backend", BACKENDS)
def test_exponential_with_few_steps_on_large_spins(backend):
    """The polarized state of an S=5/2 chain is an eigenstate at
    E=(n-1) S^2, so e^{-iH} gives the phase e^{-iE}, with nt0 enough
    for the coefficients of H, whose sum is 6, and too small for that E"""
    n, S = 3, 2.5
    sc = spinchain.Spin_Chain(["S=5/2"]*n, itensor_version=backend)
    sc.maxm = 20
    h = _heisenberg(sc)
    sc.set_hamiltonian(h)
    wf = _product(sc, [np.eye(6)[0]]*n)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore") # it says that it takes more steps
        out = sc.exponential(-1j*h, wf, nt0=6)
    assert abs(wf.dot(out) - np.exp(-1j*(n-1)*S**2)) < 1e-4


# --------------------------------------------------------------- ROOTN

@pytest.mark.parametrize("nkry", [12, None])
@pytest.mark.parametrize("pair", ["adjoint", "complex"])
def test_rootn_in_one_krylov_space_is_the_recursion(pair, nkry, monkeypatch):
    """The correlator from the coordinates in the space of B|GS> against
    the recursion on the full vectors"""
    sc = spinchain.Spin_Chain(["S=1/2"]*9)
    h = _heisenberg(sc) + 0.2*sc.Sz[0] + 0.1*sc.Sx[3]
    if pair == "complex": h = h + 0.3*sc.Sy[1]
    A, B = _dense(sc, sc.Sz[0]), _dense(sc, sc.Sz[0])
    if pair == "complex": B = _dense(sc, sc.Sx[2]) + 1j*_dense(sc, sc.Sz[3])
    H = _dense(sc, h)
    w, U = np.linalg.eigh(H)
    H, A, B = [csr_matrix(m) for m in (H, A, B)]
    es = np.array([0.3, 0.9, 1.7, 2.6])
    out = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore") # nkry=12 is not converged
        for size in (rootn.SEED_BASIS_BYTES, 0.):
            monkeypatch.setattr(rootn, "SEED_BASIS_BYTES", size)
            out.append(np.array(rootn.rootn_correlator(
                H, U[:, 0], w[0], A, B, es, 0.3, N=4, nkry=nkry)))
    assert np.max(np.abs(out[0]-out[1])) < 1e-7*np.max(np.abs(out[1]))
    if nkry is None: # and the converged one is the Lehmann sum
        m = (U.conj().T@(B@U[:, 0]))*(U[:, 0].conj()@(A@U))
        ref = [np.sum(m*0.3/np.pi/((x-w+w[0])**2+0.09)) for x in es]
        assert np.max(np.abs(out[0]-ref)) < 2e-2*np.max(np.abs(ref))


# ------------------------------------------------------ KPM in a sector

@pytest.mark.parametrize("name", ["zz", "+-"])
def test_sector_kpm_in_real_arithmetic(name, monkeypatch):
    """KPM of the "python" backend at Sz=0, for a pair that keeps the
    charge and one that changes it: the real recursion against the complex
    one, and against KPM on ED in the same sectors, which has the same
    Chebyshev windows"""
    from dmrgpy.pyitensor import chain as pch
    n, es = 8, np.linspace(-0.5, 5., 111)
    def curve(real, mode):
        monkeypatch.setattr(pch, "REAL_ARITHMETIC", real)
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
        sc.maxm, sc.nsweeps = 30, 8
        sc.set_hamiltonian(_heisenberg(sc))
        pair = (sc.Sz[1], sc.Sz[2]) if name == "zz" else (
            sc.Sx[1] - 1j*sc.Sy[1], sc.Sx[2] + 1j*sc.Sy[2])
        sc.set_conserved_sector(Sz=0)
        return np.array(sc.get_dynamical_correlator(
            name=pair, submode="KPM", mode=mode, es=es, delta=0.2)[1])
    y, yc, ref = (curve(True, "DMRG"), curve(False, "DMRG"),
                  curve(True, "ED"))
    peak = np.max(np.abs(ref))
    assert np.max(np.abs(y-yc)) < 1e-5*peak
    assert np.max(np.abs(y-ref)) < 2e-2*peak


# ----------------------------------------------------------------- NRG

def test_nrg_multiplets_survive_a_failed_eigensolver(monkeypatch):
    """A LAPACK driver that fails on one block of the spin multiplets, as
    some builds do, leaves the poles of the abelian route"""
    kw = dict(ns=1, n=10, JK=0.3, Lambda=4.0, keep=200, T=0.0)
    zs = np.array([0.3+0.05j, -0.2+0.03j, 0.8+0.1j])
    def resolvent(su2):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r = nrgspectral.chain_poles(su2=su2, **kw)
        return np.array([np.sum(r.weight/(z-r.omega)) for z in zs])
    ref = resolvent(False)
    real, failed = np.linalg.eigh, []
    def failing(H, *args, **kwargs):
        if not failed and np.ndim(H) == 2 and len(H) >= 30:
            failed.append(len(H))
            raise np.linalg.LinAlgError("Eigenvalues did not converge")
        return real(H, *args, **kwargs)
    monkeypatch.setattr(np.linalg, "eigh", failing)
    out = resolvent(True)
    assert failed
    assert np.max(np.abs(out-ref)) < 1e-8*np.max(np.abs(ref))


# ------------------------------------------------- non-Hermitian levels

@pytest.mark.parametrize("backend", BACKENDS)
def test_levels_closer_than_their_residual_are_separated(backend,
                                                         monkeypatch):
    """The PT-symmetric XX chain in a field of 5e-5 has two real levels
    1e-4 apart, at Sz=-1 and +1. States with an error of 1e-4 mix them,
    and the ground pair is still the level at Sz=-1. The error put on each
    state is the one that couples to the other level, (H-E)^dagger of it"""
    n, eps = 6, 5e-5
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=backend)
    sc.maxm = 16
    Sz = sum(sc.Sz)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] for i in range(n-1))
    h = h + sum(0.3j*(-1)**i*sc.Sz[i] for i in range(n)) + eps*Sz
    sc.set_hamiltonian(h)
    H, M = _dense(sc, h), np.diag(_dense(sc, Sz)).real
    def lowest(m):
        idx = np.where(np.abs(M-m) < 1e-6)[0]
        w, U = np.linalg.eig(H[np.ix_(idx, idx)])
        k = np.argmin(w.real)
        v = np.zeros(len(M), dtype=complex)
        v[idx] = U[:, k]/np.linalg.norm(U[:, k])
        return w[k], v
    (ea, va), (eb, vb) = lowest(-1), lowest(1)
    assert abs(eb-ea-2*eps) < 1e-8 and abs(ea.imag) < 1e-8
    def error(e, v):
        u = (H.conj().T - np.conj(e)*np.eye(len(v)))@v
        return 1e-4*u/np.linalg.norm(u)
    states = [_mps(sc, va + error(eb, vb)), _mps(sc, vb + error(ea, va))]
    def prepared(self, *args):
        nhlevels._prepare(self) # the settings of the session
        return states
    monkeypatch.setattr(nhlevels, "_right_states", prepared)
    e, left, right = nhlevels.ground_pair(sc, h)
    sz = right.dot(Sz*right)/right.dot(right)
    assert abs(e-ea) < 1e-6
    assert sz.real == pytest.approx(-1., abs=1e-3)
