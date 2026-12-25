"""Combinations of the dynamics that were refused before 2026-12-25, each
against dense matrices."""
import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.timedependent import evolution_ABA, evolve_and_measure

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


def _dense(c, *ops):
    return [np.asarray(c.toMPO(x, mode="ED").SO.todense()) for x in ops]


def _spins(v, n=4):
    """XXZ with a Dzyaloshinskii-Moriya term, so H is complex; H, the h of
    the evolution, A = S^+_1, an observable, 2 Sz and a sector"""
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v)

    def ham(D, jz):
        return sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                   + D*(c.Sx[i]*c.Sy[i+1] - c.Sy[i]*c.Sx[i+1])
                   + jz*c.Sz[i]*c.Sz[i+1] for i in range(n-1)) + 0.3*c.Sz[1]
    return (c, ham(0.4, 0.5), ham(-0.3, 1.2), c.Sx[1] + 1j*c.Sy[1],
            c.Sz[2] + 0.5*c.Sz[1], 2*sum(c.Sz), dict(Sz=0))


def _fermions(v, n=5):
    """The same for interacting fermions with a complex hopping"""
    c = fermionchain.Fermionic_Chain(n, itensor_version=v)

    def ham(phase, u):
        t = -np.exp(1j*phase)
        return sum(t*c.Cdag[i]*c.C[i+1] + np.conj(t)*c.Cdag[i+1]*c.C[i]
                   + u*c.N[i]*c.N[i+1] for i in range(n-1)) - 0.8*c.N[0]
    return (c, ham(0.4, 1.0), ham(-0.7, 2.0), c.Cdag[2],
            c.N[1] + 1j*c.Cdag[2]*c.C[3] - 1j*c.Cdag[3]*c.C[2], sum(c.N),
            dict(Nf=2))


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("T", [0., 0.6])
@pytest.mark.parametrize("model", [_spins, _fermions])
def test_local_quench_that_leaves_the_sector(model, T, version):
    """Tr[rho A^dagger e^{iht} B e^{-iht} A] for A = S^+ and C^dagger, in the
    sector and, at T > 0, in the whole space"""
    c, H, h, A, B, Q, sector = model(version)
    c.maxm = 64
    c.set_hamiltonian(H)
    mH, mh, mA, mB, mQ = _dense(c, H, h, A, B, Q)
    keep = np.abs(np.diag(mQ).real - list(sector.values())[0]) < 1e-9
    nt, dt = 12, 0.05
    for inside in (True, False) if T else (True,):
        k = np.flatnonzero(keep if inside else keep | True)
        e, w = np.linalg.eigh(mH[np.ix_(k, k)])
        p = np.exp(-(e - e[0])/T) if T else (e < e[0] + 1e-9)*1.
        x = np.zeros((len(mH), len(k)), dtype=complex)
        x[k] = w*np.sqrt(p/p.sum())
        U, x = sla.expm(-1j*dt*mh), mA @ x
        ref = []
        for _ in range(nt):
            ref.append(np.sum(x.conj()*(mB @ x)))
            x = U @ x
        assert np.ptp(np.real(ref)) > 0.02
        c.set_conserved_sector(**(sector if inside else {}))
        for mode, tol in (("ED", 1e-9), ("DMRG", 2e-5)):
            ts, out = evolution_ABA(c, A=A, B=B, h=h, T=T, nt=nt, dt=dt,
                                    mode=mode)
            assert np.max(np.abs(ts - dt*np.arange(nt))) < 1e-12
            assert np.max(np.abs(out - ref)) < tol


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("method", ["TDVP", "TDVP_GSE", "TDVP_CBE", "TEBD",
                                    "MPO"])
@pytest.mark.parametrize("model", [_spins, _fermions])
def test_several_operators_along_one_evolution(model, method, version):
    """A list of operators gives one column each, from a state that is not
    normalized: one-site and two-site operators and one on every site, also
    for a Hamiltonian with loss"""
    c, H, h, A, B, Q, _ = model(version)
    c.maxm, c.tevol_method = 64, method
    c.set_hamiltonian(H)
    if method not in ("TEBD", "MPO"):  # terms that skip a site, and loss
        x = c.Sz if model is _spins else c.N
        h = h + 0.4*x[0]*x[2] - 0.2j*x[1]
    P = Q*Q*B  # many sites, not Hermitian for the fermions
    mh, mA, *ms = _dense(c, h, A, B, P, Q)
    wf = c.get_gs()
    nt, dt = 10, 0.05 if method.startswith("TDVP") else 0.02
    _, w = np.linalg.eigh(_dense(c, H)[0])
    x = mA @ w[:, 0]
    norm, U, ref = np.linalg.norm(x), sla.expm(-1j*dt*mh), []
    for _ in range(nt):
        ref.append([np.vdot(x, m @ x) for m in ms])
        x = U @ x
        x = x*norm/np.linalg.norm(x)
    for mode, tol in (("ED", 1e-9), ("DMRG", 1e-3)):
        ts, out = evolution_ABA(c, A=A, B=[B, P, Q], h=h, nt=nt, dt=dt,
                                wf=wf if mode == "DMRG" else None, mode=mode)
        assert out.shape == (nt, 3)
        assert np.max(np.abs(out - ref)) < tol
    # the evolution is that of a single operator
    one = evolution_ABA(c, A=A, B=P, h=h, nt=nt, dt=dt, wf=wf)[1]
    assert np.max(np.abs(out[:, 1] - one)) < 1e-6


@pytest.mark.parametrize("version", BACKENDS)
def test_a_profile_from_a_thermal_state(version):
    c, H, h, A, B, Q, sector = _spins(version)
    c.maxm = 64
    c.set_hamiltonian(H)
    c.set_conserved_sector(**sector)
    kw = dict(operator=list(c.Sz), h=h, T=0.6, nt=10, dt=0.05)
    ed = evolve_and_measure(c, mode="ED", **kw)[1]
    kw["operator"] = c.Sz[1]
    assert np.max(np.abs(ed[:, 1] - evolve_and_measure(c, mode="ED", **kw)[1])
                  ) < 1e-12
    kw["operator"] = list(c.Sz)
    assert np.max(np.abs(evolve_and_measure(c, **kw)[1] - ed)) < 1e-5


@pytest.mark.parametrize("version", BACKENDS)
def test_light_cone_at_a_larger_size(version):
    """A domain wall of the XX chain, free fermions of hopping 1/2: the
    profile along one evolution, and the exact one"""
    n, nt, dt = 16, 21, 0.1
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    c.maxm = 32
    c.set_hamiltonian(sum((-1. if i < n//2 else 1.)*c.Sz[i]
                          for i in range(n)))
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] for i in range(n-1))
    got = evolve_and_measure(c, operator=list(c.Sz), h=h, nt=nt, dt=dt)[1]
    hop = 0.5*(np.eye(n, k=1) + np.eye(n, k=-1))
    n0 = np.diag(np.arange(n) < n//2).astype(float)
    out = []
    for k in range(nt):
        U = sla.expm(-1j*hop*k*dt)
        out.append(np.diag(U @ n0 @ U.conj().T).real - 0.5)
    assert np.max(np.abs(got - out)) < 5e-4
    assert np.ptp(got[:, n//2].real) > 0.2


def _degenerate_spins(v):
    """An odd Heisenberg chain with S_z conserved only: a Kramers doublet"""
    c = spinchain.Spin_Chain(["S=1/2"]*5, itensor_version=v)
    c.set_hamiltonian(sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                          + 1.3*c.Sz[i]*c.Sz[i+1]
                          + 0.2*(c.Sx[i]*c.Sy[i+1] - c.Sy[i]*c.Sx[i+1])
                          for i in range(4)))
    return c, (c.Sx[0] + 1j*c.Sy[0], c.Sx[2] - 1j*c.Sy[2])


def _degenerate_fermions(v):
    """Particle-hole symmetric fermions on five sites: N = 2 and N = 3 have
    one energy"""
    c = fermionchain.Fermionic_Chain(5, itensor_version=v)
    c.set_hamiltonian(sum(-1*(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i])
                          + 1.5*(c.N[i]-0.5)*(c.N[i+1]-0.5)
                          for i in range(4)))
    return c, (c.C[0], c.Cdag[0])


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("model", [_degenerate_spins, _degenerate_fermions])
def test_average_over_a_degenerate_ground_level(model, version):
    """Against the Lehmann sum over both members, and one member is not it"""
    c, (A, B) = model(version)
    c.maxm = 40
    H, mA, mB = _dense(c, c.hamiltonian, A, B)
    e, w = np.linalg.eigh(H)
    assert e[1] - e[0] < 1e-10 < e[2] - e[1]
    es, delta = np.linspace(-1, 4, 26), 0.2
    line = delta/np.pi/((es[:, None] - e + e[0])**2 + delta**2)
    M = (w.conj().T @ mA @ w)[:2]*(w.conj().T @ mB @ w)[:, :2].T
    exact = line @ M.sum(axis=0)/2
    kw = dict(name=(A, B), es=es, delta=delta)
    for mode, submode in (("DMRG", "TD"), ("DMRG", "TASK"), ("ED", "INV")):
        got = c.get_dynamical_correlator(mode=mode, submode=submode,
                                         manifold=True, **kw)[1]
        assert np.max(np.abs(got - exact)) < 1e-3*np.max(np.abs(exact))
    chain = c.clone()  # one member of definite charge
    chain.set_conserved_sector(**(dict(Sz=1) if model is _degenerate_spins
                                  else dict(Nf=2)))
    one = chain.get_dynamical_correlator(submode="TASK", **kw)[1]
    assert np.max(np.abs(one - exact)) > 0.1*np.max(np.abs(exact))


@pytest.mark.parametrize("version", BACKENDS)
def test_unpolarized_spin_correlator_of_a_degenerate_ring(version):
    """The two dimer states of the Majumdar-Ghosh ring: the average has the
    symmetry of the ring"""
    n = 6
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    c.maxm = 40
    c.set_hamiltonian(sum(J*(c.Sx[i]*c.Sx[(i+r) % n] + c.Sy[i]*c.Sy[(i+r) % n]
                             + c.Sz[i]*c.Sz[(i+r) % n])
                          for i in range(n) for r, J in ((1, 1.), (2, 0.5))))
    kw = dict(es=np.linspace(-1, 4, 26), delta=0.2)
    ed = c.get_full_SS_correlator(mode="ED", submode="ED", i=0, j=1, **kw)[1]
    for i in (0, 1):
        y = c.get_full_SS_correlator(mode="DMRG", submode="TASK", i=i, j=i+1,
                                     **kw)[1]
        assert np.max(np.abs(y - ed)) < 1e-3*np.max(np.abs(ed))
    c.maxm = 64
    ed = c.get_full_SS_correlator(mode="ED", i=0, j=1, T=0.3, **kw)[1]
    y = c.get_full_SS_correlator(mode="DMRG", submode="TASK", i=0, j=1, T=0.3,
                                 **kw)[1]
    assert np.max(np.abs(y - ed)) < 5e-3*np.max(np.abs(ed))


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("model,submode", [
    (_spins, "TASK"), (_fermions, "TASK"), (_spins, "ROOTN")])
def test_thermal_spectrum_from_the_resolvent_submodes(model, submode, version):
    """At a temperature below the band width, in a sector, A and B = A^dagger
    change its charge"""
    c, H, _, A, _, _, sector = model(version)
    c.maxm = 64
    c.set_hamiltonian(H)
    c.set_conserved_sector(**sector)
    es = np.linspace(-3, 3, 41 if submode == "TASK" else 3)
    kw = dict(name=(A.get_dagger(), A), T=0.4, delta=0.2, es=es)
    exact = c.get_dynamical_correlator(mode="ED", **kw)[1]
    got = c.get_dynamical_correlator(submode=submode, **kw)[1]
    assert np.max(np.abs(got - exact)) < 5e-3*np.max(np.abs(exact))
