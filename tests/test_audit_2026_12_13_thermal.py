"""Regressions of the 2026-12-13 hole hunt, thermal and moments.

1. Purification by implicit steps (Thermal_Spin_Chain.anneal_method=
   "implicit", thermal.anneal_implicit -> imaginarytime.evolve) missed a
   term of H that reaches across more than one pair of the doubled chain
   (the closing bond of a ring, a J2 term): the start is the product of
   physical-ancilla singlets, whose bonds between pairs have dimension 1,
   so the two-site sweep saw such a term as a mean field that is exactly
   zero. The 4-site Heisenberg ring at T=1 was 8.4e-4 off the Boltzmann
   energy, against 4e-6 on the open chain, on "python" and v3. The route
   now takes a global subspace expansion before its first steps, as a
   METTS sample does (thermal.implicit_expansion_order).

2. vev.power_vev(n) returned 2*(n//2) moments, so get_distribution_maxent
   with an odd n used n-1 of them and n=5 gave the density of n=4.
"""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, distribution, spinchain, thermal
from dmrgpy.vev import power_vev


SX = np.array([[0., 1.], [1., 0.]])/2.
SY = np.array([[0., -1j], [1j, 0.]])/2.
SZ = np.array([[1., 0.], [0., -1.]])/2.


def _op(o, i, n):
    m = np.array([[1.]])
    for k in range(n):
        m = np.kron(m, o if k == i else np.eye(2))
    return m


def _bonds(n, ring, J2):
    bonds = [(i, i+1, 1.0) for i in range(n-1)]
    if ring: bonds.append((n-1, 0, 1.0))
    if J2: bonds += [(i, i+2, J2) for i in range(n-2)]
    return bonds


def _exact_energy(n, T, bonds):
    H = np.zeros((2**n, 2**n), dtype=complex)
    for (i, j, J) in bonds:
        for o in (SX, SY, SZ):
            H += J*_op(o, i, n) @ _op(o, j, n)
    ev = np.linalg.eigvalsh(H)
    p = np.exp(-(ev - ev.min())/T)
    return float(np.sum(ev*p)/np.sum(p))


def _thermal_chain(n, bonds, version):
    tc = thermal.Thermal_Spin_Chain(["S=1/2"]*n, itensor_version=version,
                                    mode="DMRG")
    h = 0
    for (i, j, J) in bonds:
        h = h + J*(tc.Sx[i]*tc.Sx[j] + tc.Sy[i]*tc.Sy[j] + tc.Sz[i]*tc.Sz[j])
    tc.set_hamiltonian(h)
    return tc, h


def _versions():
    out = ["python"]
    if cppext.available(3): out.append(3)
    return out


def test_expansion_order_reads_the_reach_in_pairs():
    """A term on two neighbouring pairs is seen whole through the bond
    inside each pair, so the open chain takes no expansion and keeps the
    numbers of the plain steps; a ring or a J2 term takes it."""
    n = 4
    cases = [(False, 0.0, 0), (True, 0.0, 3), (False, 0.5, 3)]
    for ring, J2, order in cases:
        tc, _ = _thermal_chain(n, _bonds(n, ring, J2), "python")
        assert thermal.implicit_expansion_order(tc.hamiltonian) == order


@pytest.mark.parametrize("version", _versions())
@pytest.mark.parametrize("ring,J2", [(True, 0.0), (False, 0.5)],
                         ids=["ring", "J2"])
def test_implicit_purification_sees_a_long_term(version, ring, J2):
    """The implicit purification of a 4-site ring and of an open J1-J2
    chain at T=1 against the Boltzmann energy. The route's own floor at
    cutoff=1e-12 is 4e-6 on the open nearest-neighbour chain; the ring was
    8.4e-4 off and the J2 chain 4.4e-5 off on v3 before the expansion."""
    n, T = 4, 1.0
    bonds = _bonds(n, ring, J2)
    tc, h = _thermal_chain(n, bonds, version)
    tc.MBChain.maxm, tc.MBChain.nsweeps = 40, 10
    tc.anneal_method = "implicit"
    tc.T = T
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wf = tc.get_gs()
    e = float(np.real(wf.dot(h*wf)/wf.dot(wf)))
    ex = _exact_energy(n, T, bonds)
    assert abs(e - ex)/abs(ex) < 2e-5


def _moment_chain(n=4):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(n-1)) + 0.3*sum(sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h)
    X = sum(sc.Sx[i] for i in range(n))*(1.0/n) + 0.1*sc.Sz[0]
    # the same operators as matrices, for the exact moments
    Hm = sum(_op(o, i, n) @ _op(o, i+1, n) for i in range(n-1)
             for o in (SX, SY, SZ)) + 0.3*sum(_op(SZ, i, n) for i in range(n))
    Xm = sum(_op(SX, i, n) for i in range(n))/n + 0.1*_op(SZ, 0, n)
    ev, vecs = np.linalg.eigh(Hm)
    g = vecs[:, 0]
    exact = [np.vdot(g, np.linalg.matrix_power(Xm, k) @ g).real
             for k in range(7)]
    return sc, X, exact


def test_power_vev_returns_n_moments():
    sc, X, exact = _moment_chain()
    wf = sc.get_gs()
    for n in (1, 4, 5, 6, 7):
        mu = power_vev(sc, n=n, X=X, wf=wf)
        assert len(mu) == n
        assert np.allclose(mu.real, exact[:n], atol=1e-7)


def test_maxent_odd_n_uses_every_moment():
    """n=5 reads mu_4, so its density differs from that of n=4 and its
    fourth moment is closer to the exact one."""
    sc, X, exact = _moment_chain()
    wf = sc.get_gs()
    x = np.linspace(-1.2, 1.2, 2401)
    _, y4 = distribution.get_distribution_maxent(sc, X=X, wf=wf, n=4, x=x,
                                                 bnds=[-1.2, 1.2])
    _, y5 = distribution.get_distribution_maxent(sc, X=X, wf=wf, n=5, x=x,
                                                 bnds=[-1.2, 1.2])
    assert np.max(np.abs(y5 - y4)) > 1e-3*np.max(np.abs(y4))
    dx = x[1] - x[0]
    m4 = [np.sum(y*x**4)*dx for y in (y4, y5)]
    assert abs(m4[1] - exact[4]) < abs(m4[0] - exact[4])
