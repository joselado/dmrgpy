"""Holes filled on 2026-12-28, ground states and excited states."""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="the v3 extension is not compiled"))


def _fermions(L, seed, loss):
    """Random complex hoppings of any reach and interactions, and the matrix"""
    r = np.random.default_rng(seed)
    t = np.triu(r.normal(size=(L, L)) + 1j*r.normal(size=(L, L)), 1)
    t = t + t.conj().T + np.diag(r.normal(size=L))
    V = np.triu(r.normal(size=(L, L)), 1)
    T = t + 1j*loss*np.diag(r.normal(size=L))

    def ham(c):
        return (sum(complex(T[i, j])*c.Cdag[i]*c.C[j]
                    for i in range(L) for j in range(L))
                + sum(V[i, j]*c.N[i]*c.N[j]
                      for i in range(L) for j in range(i + 1, L)))
    a = [np.array([[0, 1], [0, 0]]), np.diag([1, -1]), np.eye(2)]

    def an(i):
        out = np.eye(1)
        for k in range(L):
            out = np.kron(out, a[0] if k == i else a[1] if k < i else a[2])
        return out
    C = [an(i) for i in range(L)]
    N = [x.T@x for x in C]
    M = (sum(T[i, j]*C[i].T@C[j] for i in range(L) for j in range(L))
         + sum(V[i, j]*N[i]@N[j] for i in range(L) for j in range(i + 1, L)))
    return ham, M, np.diag(sum(N)).round().astype(int), N[0]


@pytest.mark.parametrize("version", [V3, "python"])
@pytest.mark.parametrize("nf", [None, 2])
def test_solves_next_to_a_cbe_ground_state(version, nf):
    """dmrg_method="CBE" raised for the excited states, the generalized
    problem and a non-Hermitian H, although the chain can solve them"""
    L = 5
    for loss in (0.0, 0.4):
        ham, M, q, N0 = _fermions(L, 3, loss)
        keep = np.arange(2**L) if nf is None else np.where(q == nf)[0]
        M, A = M[np.ix_(keep, keep)], 1.5 + 0.2*np.diag(N0)[keep]
        e = np.linalg.eigvals(M)
        e = e[np.argsort(e.real)]
        lam = np.linalg.eigvals(M/A[:, None])
        c = fermionchain.Fermionic_Chain(L, itensor_version=version)
        c.set_hamiltonian(ham(c))
        if nf is not None:
            c.set_conserved_sector(Nf=nf)
        c.dmrg_method = "CBE"
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            assert c.gs_energy() == pytest.approx(e[0], abs=1e-6)
            es = np.array(c.get_excited(n=3))
            es = es[np.argsort(es.real)]
            assert es == pytest.approx(e[:3], abs=1e-5)
            got = c.gs_energy_generalized(1.5 + 0.2*c.N[0])
        assert got == pytest.approx(lam[np.argmin(lam.real)], abs=1e-6)


@pytest.mark.parametrize("version", [V3, "python"])
def test_sector_solve_with_the_hamiltonian_as_an_mpo(version):
    """The checks of the blocks of a sector read the terms of H and skipped an
    H of toMPO(): one particle in two groups of sites that no term joins
    stayed in the wrong group, 1.3 too high with no warning"""
    m = np.diag([-1.0]*4 + [0.0]*4)
    for i in range(7):
        m[i, i + 1] = m[i + 1, i] = 0.1 if i < 3 else 0.0 if i == 3 else 1.5
    for _ in range(6):
        c = fermionchain.Fermionic_Chain(8, itensor_version=version)
        c.set_hamiltonian(c.toMPO(sum(m[i, j]*c.Cdag[i]*c.C[j]
                                      for i in range(8) for j in range(8)
                                      if m[i, j] != 0)))
        c.set_conserved_sector(Nf=1)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            assert c.gs_energy() == pytest.approx(
                np.linalg.eigvalsh(m)[0], abs=1e-6)
