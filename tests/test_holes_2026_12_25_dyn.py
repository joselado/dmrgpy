"""Combinations of the dynamics that were refused before 2026-12-25, each
against dense matrices."""
import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.timedependent import evolution_ABA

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
