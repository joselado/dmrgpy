"""Tests of two contacts of a cluster on one metal, the even and odd
channels of a shared bath in the cluster NRG (sharedbath.py;
docs/new_methods/shared_bath_nrg/README.md). The references are exact
limits and the single-particle problem: two independent baths at F = 0,
one bath on (d1 +- d2)/sqrt2 at F = +-1, the cluster at U = 0 with the
two chains diagonalized as one matrix, and the continuum Green function
(w - h - Delta(w))^-1 with the 2x2 hybridization of the metal from its
Hilbert transforms, computed here by quadrature."""

import numpy as np
import pytest
from scipy.integrate import quad

from dmrgpy import nrgspectral, sharedbath
from test_impurity_cluster_nrg import CLUSTERS, cluster_h, modes, resolvent

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

D, GAMMA, LAMBDA, MU = 1.0, 0.05, 4.0, 0.05
TIPS = {"o0": 0, "o1": 1}
S2 = 1.0/np.sqrt(2.0)
# a free dimer with its two orbitals as the contacts
FREE = dict(e=[0.02, -0.03], hop={(0, 1): 0.1}, U=[0.0, 0.0])
FREE_H = np.array([[0.02, 0.1], [0.1, -0.03]])


def cluster(model, v=0, v2=1, tips=TIPS, mu=0.0):
    """The cluster H in a Fock basis, its annihilators, and the start
    shell with the contacts v and v2 (v2=None: one bath on v)."""
    no = len(model["e"])
    c = modes(2*no)
    H = cluster_h(c[0::2], c[1::2], **model)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, c[0::2], c[1::2], v=v,
                                                 v2=v2, tips=tips)
    return nrgspectral.fermion_impurity_shell(E, F, ops, mu=mu)


def largest_gap(a, b, keys=("o0_up", "o1_up")):
    """The largest distance of the resolvents of two results, relative to
    the largest resolvent of b."""
    out = 0.0
    for key in keys:
        R = resolvent(*b.by_operator[key])
        d = np.max(np.abs(resolvent(*a.by_operator[key]) - R))
        out = max(out, d/np.max(np.abs(R)))
    return out


@pytest.mark.parametrize("keep,n,T", [(200, 10, 0.0), (None, 2, 0.03)])
def test_uncorrelated_contacts_are_two_independent_baths(keep, n, T):
    """F = 0 (contacts far apart): the even and odd channels are a
    rotation of two identical independent baths, so the interacting
    dimer gives the two-bath route, truncated or not."""
    st = cluster(CLUSTERS["dimer"], mu=MU)
    kw = dict(n=n, D=D, Lambda=LAMBDA, keep=keep, T=T, bins_per_decade=None)
    r = sharedbath.shared_bath_poles(st, GAMMA, 0.0, **kw)
    ref = nrgspectral.impurity_poles(st, (GAMMA, GAMMA), su2=False, **kw)
    assert largest_gap(r, ref) < 1e-10


@pytest.mark.parametrize("F,u", [(1.0, (S2, S2)), (-1.0, (S2, -S2))])
def test_contacts_at_one_point_couple_one_combination(F, u):
    """F = 1 (R = 0): the metal sees only d_+ = (d1 + d2)/sqrt2, with
    twice the hybridization of one contact, and the odd combination is
    free; F = -1 is the same for d_-. Against one bath on that
    combination, interacting dimer, truncated chain."""
    model = CLUSTERS["dimer"]
    kw = dict(n=10, D=D, Lambda=LAMBDA, keep=200, bins_per_decade=None)
    r = sharedbath.shared_bath_poles(cluster(model, mu=MU), GAMMA, F, **kw)
    one = cluster(model, v=np.array(u), v2=None, mu=MU)
    ref = nrgspectral.impurity_poles(one, 2*GAMMA, **kw)
    assert largest_gap(r, ref) < 1e-10


def test_nearly_full_correlation_approaches_one_bath():
    """F = 1 - eps through both channels: the odd channel hybridizes with
    eps Gamma, and the poles approach those of one bath on d_+ at first
    order in eps (untruncated)."""
    model, eps = CLUSTERS["dimer"], 1e-6
    kw = dict(n=2, D=D, Lambda=LAMBDA, keep=None, bins_per_decade=None)
    r = sharedbath.shared_bath_poles(cluster(model, mu=MU), GAMMA, 1 - eps,
                                     **kw)
    one = cluster(model, v=np.array((S2, S2)), v2=None, mu=MU)
    ref = nrgspectral.impurity_poles(one, 2*GAMMA, **kw)
    gap = largest_gap(r, ref)
    assert 0.1*eps < gap < 10*eps


def test_far_contacts_approach_two_baths_as_the_square_of_f():
    """Two Anderson levels in the Kondo regime, one on each contact, with
    no term between them: the gauge d2 -> -d2 swaps the even and odd
    channels, so A_11 is even in F, and the distance to two independent
    baths (F = 0) grows as F^2 when the contacts come closer. Untruncated,
    at T > 0, since at T = 0 the ground manifold of two identical
    channels is degenerate and any F splits it."""
    U = 0.5
    st = cluster(dict(e=[-U/2, -U/2], hop={}, U=[U, U]),
                 tips={"d1": 0, "d2": 1})
    kw = dict(n=2, D=D, Lambda=LAMBDA, keep=None, T=0.03,
              bins_per_decade=None)
    ref = nrgspectral.impurity_poles(st, (GAMMA, GAMMA), su2=False, **kw)
    gap = {F: largest_gap(sharedbath.shared_bath_poles(st, GAMMA, F, **kw),
                          ref, keys=("d1_up",)) for F in (0.05, 0.1, -0.1)}
    assert abs(gap[0.1]/gap[0.05] - 4) < 0.2
    assert abs(gap[-0.1] - gap[0.1]) < 1e-9*gap[0.1]


def single_particle(r, u, orb, h=FREE_H):
    """Poles of orbital orb of the free cluster h with the chains of the
    result r, chain k coupled to the contact combination u[k] with the
    hopping r.tD[k], diagonalized as one matrix."""
    chains = getattr(r, "chains", None)
    if chains is None or len(chains) != 2:
        chains = [(r.eps, r.t)]*2
    no = len(h)
    ns = [len(eps) for eps, t in chains]
    Hs = np.zeros((no + sum(ns),)*2)
    Hs[:no, :no] = h
    for k, ((eps, t), td) in enumerate(zip(chains, r.tD)):
        o = no + sum(ns[:k])
        m = len(eps)
        Hs[o:o+m, o:o+m] = np.diag(eps) + np.diag(t, 1) + np.diag(t, -1)
        Hs[:no, o] = Hs[o, :no] = td*np.asarray(u[k])
    e, V = np.linalg.eigh(Hs)
    return e, V[orb]**2


CASES = [("constant", sharedbath.nonlocal_ratio(1.5, 3), "zp"),
         ("linear", sharedbath.nonlocal_ratio(2.5, 1, "linear", D), "mean")]


@pytest.mark.parametrize("step", ["pair", "interleaved"])
@pytest.mark.parametrize("name,F,mesh", CASES, ids=[c[0] for c in CASES])
def test_free_cluster_is_its_single_particle_problem(name, F, mesh, step):
    """At U = 0 the many-body NRG of the cluster with the even and odd
    chains is the single-particle problem of the same chains, untruncated:
    a tip on d1 sees both channels and their cross terms. A constant F on
    the zp mesh and a w-dependent F on its own chains, both steps."""
    st = cluster(FREE)
    r = sharedbath.shared_bath_poles(st, GAMMA, F, n=2, D=D, mesh=mesh,
                                     Lambda=LAMBDA, keep=None, z=0.3,
                                     step=step, bins_per_decade=None)
    u = [(S2, S2), (S2, -S2)]
    for orb, key in ((0, "o0_up"), (1, "o1_up")):
        R = resolvent(*single_particle(r, u, orb))
        gap = np.max(np.abs(resolvent(*r.by_operator[key]) - R))
        assert gap < 1e-9*np.max(np.abs(R))


def continuum_hybridization(w, F):
    """Delta_+ and Delta_- of the flat band of half width D with the
    densities of states (1 +- F(e)), by their Hilbert transforms: the
    principal value by quad's Cauchy weight, closed form for a constant F."""
    out = np.zeros((2, len(w)), dtype=complex)
    for a, sign in enumerate((1.0, -1.0)):
        if not callable(F):
            g = 1.0 + sign*F
            out[a] = g*(np.log(np.abs((w + D)/(w - D))) - 1j*np.pi)
            continue

        def dos(e, sign=sign):
            return 1.0 + sign*float(F(e))
        for k, x in enumerate(w):
            pv = quad(dos, -D, D, weight="cauchy", wvar=x, limit=200)[0]
            out[a, k] = -pv - 1j*np.pi*dos(x)
    return GAMMA/np.pi*out


def continuum_poles(F, orb, cross=True, npts=800):
    """A(w) dw of orbital orb of the free dimer on the shared metal, on a
    logarithmic grid: G = (w - h - Delta(w))^-1, Delta_11 = (Delta_+ +
    Delta_-)/2 and Delta_12 = (Delta_+ - Delta_-)/2 (dropped with
    cross=False)."""
    x = np.geomspace(1e-7, D, npts)
    edges = np.concatenate([-x[::-1], [0.0], x])
    w = 0.5*(edges[1:] + edges[:-1])
    dp, dm = continuum_hybridization(w, F)
    A = np.zeros(len(w))
    for k, x_ in enumerate(w):
        d11, d12 = 0.5*(dp[k] + dm[k]), 0.5*(dp[k] - dm[k])*cross
        G = np.linalg.inv(x_*np.eye(2) - FREE_H - np.array([[d11, d12],
                                                            [d12, d11]]))
        A[k] = -G[orb, orb].imag/np.pi
    return w, A*np.diff(edges)


@pytest.mark.parametrize("name,F,mesh,Lam,n,tol", [
    CASES[0] + (2.0, 36, 1e-3), CASES[1] + (1.5, 60, 1.5e-2),
    ("linear", CASES[1][1], "zp", 2.0, 36, 1e-3)],
    ids=["constant", "linear-mean", "linear-zp"])
def test_chains_give_the_continuum_of_the_shared_metal(name, F, mesh, Lam,
                                                        n, tol):
    """The chains of both channels carry the 2x2 hybridization of the
    shared metal, its real part included (the hopping Re Delta_12 that the
    metal makes between d1 and d2): the free dimer on the chains of four
    twists, broadened with the kernel of the NRG, equals the continuum
    Green function broadened the same way, to the error of the
    discretization. The same continuum without Delta_12 is far away. A
    w-dependent F on the mean mesh, whose error for a density of states
    that varies on the scale of the cluster levels falls with Lambda
    (README), needs Lambda = 1.5 (6e-3 of the peak there, 1.9e-2 at
    Lambda = 2); on the zp mesh, whose twist average is the density of
    states itself, it is 2e-4 at Lambda = 2, as for a constant F."""
    es = np.concatenate([-np.geomspace(0.5, 1e-3, 13),
                         np.geomspace(1e-3, 0.5, 13)])
    b = 0.3
    _, _, info = sharedbath.shared_bath_didv(
        es, cluster(FREE), GAMMA, F, 0.0, nz=4, b=b, spin_factor=1.0, D=D,
        mesh=mesh, n=n, Lambda=Lam, keep=20, adaptive=False) # the chains
    rs = info["results"]
    floor = nrgspectral.FLOOR*max(r.omega_n[-1] for r in rs)
    u = [(S2, S2), (S2, -S2)]
    for orb in (0, 1):
        A = np.mean([nrgspectral.curve(es, *single_particle(r, u, orb),
                                       T=0.0, omega_N=r.omega_n[-1], b=b,
                                       floor=floor) for r in rs], axis=0)
        ref, apart = (nrgspectral.curve(es, *continuum_poles(F, orb, cross),
                                        T=0.0, omega_N=rs[0].omega_n[-1],
                                        b=b, floor=floor)
                      for cross in (True, False))
        top = np.max(ref)
        assert np.max(np.abs(A - ref)) < tol*top
        assert np.max(np.abs(apart - ref)) > 0.3*top


@pytest.mark.parametrize("mesh", ["mean", "zp"])
def test_a_constant_ratio_as_a_function_gives_the_flat_channels(mesh):
    """A constant F given as a function of w takes a chain per channel,
    built from its density of states 1 +- F, with the weight of each
    channel in its hopping; for a constant F these are the flat chains
    with Gamma (1 +- F), so both give the same poles, on the mean mesh
    and on the zp mesh, where the function goes through the integral form
    and the number through the closed form."""
    F = 0.4

    def ratio(w):
        return F + 0.0*np.asarray(w, dtype=float)
    kw = dict(n=10, D=D, Lambda=LAMBDA, keep=200, mesh=mesh, z=0.2,
              bins_per_decade=None)
    st = cluster(CLUSTERS["dimer"], mu=MU)
    r = sharedbath.shared_bath_poles(st, GAMMA, ratio, **kw)
    ref = sharedbath.shared_bath_poles(st, GAMMA, F, **kw)
    assert largest_gap(r, ref) < 1e-10


def test_two_kondo_levels_follow_the_friedel_rule_of_both_channels():
    """Two Anderson levels in the Kondo regime (U = 0.5, Gamma = 0.05,
    ed = -U/2), one on each contact, with no hopping between them, on one
    metal with a constant F. With particle-hole symmetry Re Delta(0) = 0,
    and once both channels are screened the Fermi liquid has
    G(0) = -Delta(0)^-1, so pi Gamma (1 - F^2) A_11(0) = 1: the peak on d1
    grows as 1/(1 - F^2) when the contacts come closer, where two
    independent baths keep it at 1/(pi Gamma). Two channels at this keep
    hold the Friedel value only to about 10%, on both routes, so the
    product at F = 0.5 is compared with that at F = 0, the two-bath route;
    a ratio of 0.75 would mean no growth (full suite)."""
    U = 0.5
    st = cluster(dict(e=[-U/2, -U/2], hop={}, U=[U, U]),
                 tips={"d1": 0, "d2": 1})
    out = []
    for F in (0.0, 0.5):
        _, A, _ = sharedbath.shared_bath_didv(
            np.array([0.0]), st, GAMMA, F, 0.0, nz=2, b=0.6, spin_factor=1.0,
            D=D, n=30, Lambda=4.0, keep=1200, step="interleaved")
        out.append((1 - F*F)*A["d1_up"][0])
    assert abs(out[1]/out[0] - 1) < 0.15
