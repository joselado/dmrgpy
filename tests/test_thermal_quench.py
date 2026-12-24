"""evolve_and_measure(T=...), Tr[rho(0) O(t)] after a quench from a thermal
state, against the dense density matrix, without a sector and in one."""
import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.timedependent import evolve_and_measure

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


def _spins(v):
    """XXZ with a Dzyaloshinskii-Moriya term, quenched to another field and
    anisotropy; Sy_0 and the spin current are odd in time"""
    c = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=v)

    def ham(D, jz, b):
        h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                + D*(c.Sx[i]*c.Sy[i+1] - c.Sy[i]*c.Sx[i+1])
                + jz*c.Sz[i]*c.Sz[i+1] for i in range(3))
        return h + b*c.Sx[0] + 0.3*c.Sz[1]
    return (c, ham(0.4, 0.5, 0.8), ham(-0.3, 1.2, 0.1) + 0.9*c.Sz[0],
            [c.Sy[0], c.Sx[1]*c.Sy[2] - c.Sy[1]*c.Sx[2]], None)


def _spins_in_a_sector(v):
    """The same without the field along x, in the sector of zero Sz"""
    c, H, h, ops, _ = _spins(v)
    return (c, H - 0.8*c.Sx[0], h - 0.1*c.Sx[0], [c.Sz[0], ops[1]],
            dict(Sz=0))


def _charge(c, sector):
    """The charge of the sector and an operator that changes it"""
    if "Nf" in sector:
        return sum(c.N), c.C[0] + c.Cdag[0]
    return 2*sum(c.Sz), c.Sx[0]


def _fermions(v):
    """Interacting fermions with a complex hopping, in the sector of two"""
    c = fermionchain.Fermionic_Chain(5, itensor_version=v)

    def ham(phase, u, m):
        t = -np.exp(1j*phase)
        h = sum(t*c.Cdag[i]*c.C[i+1] + np.conj(t)*c.Cdag[i+1]*c.C[i]
                + u*c.N[i]*c.N[i+1] for i in range(4)) + m*c.N[0]
        return h + 0.3j*c.Cdag[0]*c.C[2] - 0.3j*c.Cdag[2]*c.C[0]
    return (c, ham(0.4, 1.0, -1.0), ham(-0.7, 2.0, 0.5),
            [c.N[0], 1j*c.Cdag[1]*c.C[2] - 1j*c.Cdag[2]*c.C[1]], dict(Nf=2))


def _exact(c, H, h, O, T, ts, sector):
    """The trace with dense exponentials, on the states of the sector"""
    H, h, O, N = (np.asarray(c.toMPO(x, mode="ED").SO.todense())
                  for x in (H, h, O, _charge(c, sector)[0] if sector
                            else O))
    if sector:
        k = np.flatnonzero(np.abs(np.diag(N) - list(sector.values())[0]) < 1e-9)
        H, h, O = (m[np.ix_(k, k)] for m in (H, h, O))
    rho = sla.expm(-H/T)
    rho = rho/np.trace(rho)
    out = []
    for t in ts:
        U = sla.expm(-1j*t*h)
        out.append(np.trace(U @ rho @ U.conj().T @ O))
    return np.array(out)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("model", [_spins, _spins_in_a_sector, _fermions])
def test_quench_from_a_thermal_state(model, version):
    c, H, h, ops, sector = model(version)
    c.maxm = 64
    c.set_hamiltonian(H)
    T, nt, dt = 0.6, 16, 0.05
    refs = [_exact(c, H, h, O, T, dt*np.arange(nt), sector) for O in ops]
    if sector:
        c.set_conserved_sector(**sector)
    for O, ref in zip(ops, refs):
        assert np.ptp(ref.real) > 0.02  # it moves
        for mode, tol in (("ED", 1e-10), ("DMRG", 1e-5)):
            ts, out = evolve_and_measure(c, operator=O, h=h, T=T, nt=nt,
                                         dt=dt, mode=mode)
            assert np.max(np.abs(ts - dt*np.arange(nt))) < 1e-12
            assert np.max(np.abs(out - ref)) < tol
    if sector:  # a quench that leaves the sector
        for mode in ("ED", "DMRG"):
            with pytest.raises(ValueError):
                evolve_and_measure(c, operator=ops[0], T=T, nt=2, mode=mode,
                                   h=h + _charge(c, sector)[1])


@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_a_thermal_state_does_not_evolve_under_its_own_hamiltonian(mode):
    c, H, _, ops, _ = _spins("python")
    c.maxm = 64
    c.set_hamiltonian(H)
    out = evolve_and_measure(c, operator=ops[1], T=0.5, nt=8, dt=0.1,
                             mode=mode)[1]
    assert np.max(np.abs(out - c.vev(ops[1], T=0.5, mode="ED"))) < 1e-5


def test_the_state_is_given_once():
    c, H, _, ops, _ = _spins("python")
    c.set_hamiltonian(H)
    with pytest.raises(ValueError, match="exclude"):
        evolve_and_measure(c, operator=ops[0], T=0.5, nt=2,
                           wf=c.random_state())
