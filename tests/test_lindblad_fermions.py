"""Lindblad_Chain on fermion chains: the dense Lindbladian, and the exact
equation of motion of the correlation matrix of free fermions."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, mixedchain, parafermionchain
from dmrgpy.lindblad import Lindblad_Chain

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


def _spinless(v):
    c = fermionchain.Fermionic_Chain(4, itensor_version=v)
    h = sum(-1*np.exp(0.4j)*c.Cdag[i]*c.C[i+1]
            - np.exp(-0.4j)*c.Cdag[i+1]*c.C[i] + 0.7*c.N[i]*c.N[i+1]
            for i in range(3)) + 0.3*c.N[1]
    # a jump that hops two sites, across an occupied one
    jumps = [0.8*c.Cdag[0], 0.7*c.C[3], 0.5*c.Cdag[0]*c.C[2], 0.4*c.N[1]]
    return c, h, jumps, [c.N[0], c.N[2], c.Cdag[0]*c.C[2]]


def _electrons(v):
    c = fermionchain.Spinful_Fermionic_Chain_Native(2, itensor_version=v)
    h = sum(-1*(d[0]*a[1] + d[1]*a[0]) for d, a in
            ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)))
    h = h + sum(1.5*c.Nup[i]*c.Ndn[i] for i in range(2)) - 0.4*c.Nup[0]
    jumps = [0.8*c.Cdagup[0], 0.7*c.Cdn[1], 0.6*c.Cup[1],
             0.9*c.Cdagdn[0]*c.Cup[0]]
    return c, h, jumps, [c.Nup[0], c.Ndn[1], c.Cdagdn[0]*c.Cdn[1]]


def _mixed(v):
    c = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2"], itensor_version=v)
    h = c.SS(0, 1) - 0.4*c.Nup[0] + 0.3*c.Sx[1]
    jumps = [0.8*c.Cdagup[0], 0.7*c.Cdn[0], 0.6*c.Cup[0],
             0.6*(c.Sx[1] - 1j*c.Sy[1])]
    return c, h, jumps, [c.Nup[0], c.Sz[1], c.Sx[1]]


def _parafermions(v):
    c = parafermionchain.Parafermionic_Chain(3, itensor_version=v)
    h = sum(c.Sig[i]*c.Sig[i+1].get_dagger() for i in range(2))
    h = h + 0.6*sum(c.Tau)
    h = h + h.get_dagger()
    return c, h, [0.8*c.Sig[0], 0.6*c.Tau[2]], [c.Tau[0], c.Tau[1]]


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("model", [_spinless, _electrons, _mixed,
                                   _parafermions])
def test_steady_state_and_gap_are_those_of_the_dense_lindbladian(model,
                                                                 version):
    c, h, jumps, ops = model(version)
    c.maxm = 60
    c.set_hamiltonian(h)
    lc = Lindblad_Chain(c, jumps)
    exact = [lc.steady_state_vev(O, mode="ED") for O in ops]
    gap = lc.get_spectrum(mode="ED")[0][1].real
    lam, _, obs = lc.get_spectrum(nk=24)
    assert [obs(O, 0) for O in ops] == pytest.approx(exact, abs=1e-3)
    assert lam[1].real == pytest.approx(gap, abs=1e-2*abs(gap))


@pytest.mark.parametrize("version", BACKENDS)
def test_free_fermions_driven_at_the_ends(version):
    """d<c_i^dag c_j>/dt closes for linear jumps"""
    n = 5
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    c.maxm = 40
    c.set_hamiltonian(sum(-1*(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i])
                          for i in range(n-1)))
    lc = Lindblad_Chain(c, [c.Cdag[0], 0.8*c.C[n-1]]
                        + [0.5*c.C[i] for i in range(1, n-1)])
    gain, loss = np.zeros(n), np.full(n, 0.25)
    gain[0], loss[0], loss[-1] = 1.0, 0.0, 0.64
    W = 1j*(np.eye(n, k=1) + np.eye(n, k=-1)) - np.diag(gain + loss)/2
    one = np.eye(n)
    G = np.linalg.solve(np.kron(W.conj(), one) + np.kron(one, W),
                        -np.diag(gain).reshape(-1)).reshape(n, n)
    lc.get_spectrum()
    for i, j in ((0, 0), (3, 3), (2, 3)):
        got = lc.steady_state_vev(c.Cdag[i]*c.C[j])
        assert got == pytest.approx(G[i, j], abs=1e-3)
