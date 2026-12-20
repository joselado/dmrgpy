"""Tests of the spectral function of an orbital pseudospin by the
exact-shell NRG (nrgspectral.impurity_orbital_spectrum): tau^z =
(n_a - n_b)/2 and tau^+ = sum_s c^dag_as c_bs of two orbitals keep the
charge and the total spin, so they take the commutator with its two
halves, as a spin does, and they are operators of rank 0 on spin
multiplets. The references are dense diagonalizations, the total spin of
two orbitals at the SU(4) point, where the two are generators of one
symmetry, and the isothermal susceptibility of a cluster decoupled from
the metal, where tau^+ has a mean."""

import warnings

import numpy as np
import pytest

from dmrgpy import nrgspectral, wilsonchain
from test_nrg_spin_spectrum import (assert_halves, chain_terms, dense_halves,
                                    hubbard_dimer, isothermal_chi, modes,
                                    resolvent)

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


def tau_ops(cu, cd, a=0, b=1):
    """tau^z and tau^+ of the orbitals a and b, dense."""
    tz = 0.5*(cu[a].T @ cu[a] + cd[a].T @ cd[a]
              - cu[b].T @ cu[b] - cd[b].T @ cd[b])
    return tz, cu[a].T @ cu[b] + cd[a].T @ cd[b]


def dimer_shell(B=0.0, mu=0.12, orbitals=None, spins=None):
    c = modes(4)
    H = hubbard_dimer(c[0::2], c[1::2], B)
    E, F, ops = nrgspectral.dense_cluster_blocks(
        H, c[0::2], c[1::2], v=[0.6, 0.8], orbitals=orbitals, spins=spins)
    with warnings.catch_warnings(): # in a field the flip average is off
        warnings.simplefilter("ignore", RuntimeWarning)
        return nrgspectral.fermion_impurity_shell(E, F, mu=mu, orbitals=ops)


@pytest.mark.parametrize("B,T,su2", [(0.02, 0.0, False), (0.02, 0.03, False),
                                     (0.0, 0.03, True)])
def test_orbital_pseudospin_against_dense_ed(B, T, su2):
    """keep=None: tau^z and tau^+ of the two orbitals of a Hubbard dimer
    that hybridizes through a combination of its orbitals, away from
    particle-hole symmetry, in a field and at T > 0, abelian and on
    multiplets, against the dense diagonalization of the dimer and two
    Wilson sites: the commutator and both halves. The orbitals hop, so
    tau^+ and tau^- differ (a swap moves the poles by 4.5e-3)."""
    v, Gamma, D, mu = [0.6, 0.8], 0.05, 1.0, 0.12
    eps, t = wilsonchain.wilson_chain(2, Lambda=2.0, band=(-D, D), z=0.2,
                                      mesh="zp")
    st = dimer_shell(B=B, mu=mu, orbitals={"t": (0, 1)})
    r = nrgspectral.impurity_poles(st, Gamma, n=2, D=D, keep=None, T=T,
                                   wilson=(eps, t), bins_per_decade=None,
                                   su2=su2)
    assert r.su2 is su2
    c = modes(4 + 2*len(eps))
    cu, cd, fu, fd = c[0:4:2], c[1:4:2], c[4::2], c[5::2]
    H = hubbard_dimer(cu, cd, B) - mu*sum(x.T @ x for x in cu + cd)
    H = H + chain_terms(fu, fd, eps, t)
    tD = nrgspectral.bath_hopping(Gamma, D=D, mesh="zp")
    for cc, ff in ((cu, fu), (cd, fd)):
        h = (v[0]*cc[0] + v[1]*cc[1]).T @ ff[0]
        H = H + tD*(h + h.T)
    tz, tp = tau_ops(cu, cd)
    assert_halves(r, dense_halves(H, {"t_tauz": tz, "t_tau+": tp}, T,
                                  nrgspectral.DEG_TOL*r.omega_n[-1]))


def su4_shell(U=1.0, split=0.0):
    """Two orbitals with the interaction (U/2) N (N - 1) of the total
    charge, at one electron (energy -U/2 each), orbital 0 on bath 1 and
    orbital 1 on bath 2, with the spin of both orbitals ("S") and their
    orbital pseudospin ("t"); split moves orbital 0 by +split/2 and
    orbital 1 by -split/2."""
    c = modes(4)
    cu, cd = c[0::2], c[1::2]
    n = [u.T @ u + d.T @ d for u, d in zip(cu, cd)]
    N = n[0] + n[1]
    H = 0.5*U*N @ (N - np.eye(16)) - 0.5*U*N + 0.5*split*(n[0] - n[1])
    E, F, ops = nrgspectral.dense_cluster_blocks(
        H, cu, cd, v=0, v2=1, spins={"S": [0, 1]}, orbitals={"t": (0, 1)})
    return nrgspectral.fermion_impurity_shell(E, F, spins=ops)


@pytest.mark.parametrize("T,keep,su2", [(0.0, None, False),
                                        (0.0, 200, False),
                                        (2e-3, 200, True)])
def test_su4_orbital_pseudospin_is_the_total_spin(T, keep, su2):
    """Two degenerate orbitals, each on its own bath of the same coupling,
    with an interaction of the total charge: the cluster and its metal
    have the SU(4) symmetry, of which the total spin S of the two orbitals
    and their orbital pseudospin tau are generators with the same norm.
    So tau^z has the poles of S^z, and tau^+ those of S^+, pole by pole,
    on two chains cut after each pair of sites (the cut keeps whole
    multiplets), abelian and on multiplets (measured 4e-16 untruncated,
    2e-14 at keep 200, 5e-13 on multiplets at T > 0). An orbital
    splitting breaks the symmetry and the two apart."""
    kw = dict(n=2 if keep is None else 8, Lambda=3.0, D=1.0, keep=keep, T=T,
              bins_per_decade=None, su2=su2, step="pair") # equal chains
    r = nrgspectral.impurity_poles(su4_shell(), (0.05, 0.05), **kw)
    assert r.su2 is su2
    for sa, ta in (("S_Sz", "t_tauz"), ("S_S+", "t_tau+")):
        pairs = [(r.by_operator[sa], r.by_operator[ta])]
        pairs += [(r.parts[sa][h], r.parts[ta][h])
                  for h in ("particle", "hole")]
        scale = np.max(np.abs(resolvent(*r.parts[sa]["particle"])))
        for a, b in pairs:
            assert np.max(np.abs(resolvent(*a) - resolvent(*b))) \
                < 1e-10*scale
    if keep is None:
        # the splitting moves the two apart by 2.8e-5 and 1.8e-4 of the
        # largest resolvent at 0.02 and 0.3, against 4e-16 without it
        rs = nrgspectral.impurity_poles(su4_shell(split=0.3), (0.05, 0.05),
                                        **kw)
        a, b = rs.by_operator["S_Sz"], rs.by_operator["t_tauz"]
        scale = np.max(np.abs(resolvent(*rs.parts["S_Sz"]["particle"])))
        assert np.max(np.abs(resolvent(*a) - resolvent(*b))) > 1e-6*scale


def test_static_of_tau_plus_subtracts_its_mean():
    """tau^+ keeps the labels, so on a cluster whose orbitals hop it has a
    mean <c^dag_0 c_1>, and the isothermal susceptibility of its pair
    (tau^-, tau^+) is the Kubo sum plus (the weight of the degenerate
    pairs - |<tau^+>|^2)/T. The Hubbard dimer decoupled from the metal
    (keep=None, two Wilson sites with no hopping to it) at T > 0, against
    the same sum on the dense eigenstates of the dimer alone."""
    T, mu = 0.05, 0.12
    st = dimer_shell(mu=mu, orbitals={"t": (0, 1)})
    eps = np.zeros(2)
    r = nrgspectral.impurity_poles(st, 1e-30, n=2, D=1.0, keep=None, T=T,
                                   wilson=(eps, np.array([0.3])),
                                   bins_per_decade=None)
    assert abs(r.means["t_tau+"]) > 0.05 # the dimer hops: a mean
    static = nrgspectral._static([r], "t_", T, nrgspectral.TAU)[0]
    c = modes(4)
    cu, cd = c[0::2], c[1::2]
    H = hubbard_dimer(cu, cd) - mu*sum(x.T @ x for x in cu + cd)
    E, V = np.linalg.eigh(H)
    tz, tp = tau_ops(cu, cd)
    assert static["zz"] == pytest.approx(isothermal_chi(E, V.T @ tz @ V, T),
                                         rel=1e-9)
    assert static["pm"] == pytest.approx(isothermal_chi(E, V.T @ tp @ V, T),
                                         rel=1e-9)
