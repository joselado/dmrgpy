"""Tests of the cluster NRG with three baths, three independent Wilson
chains coupled to three orbitals (or combinations) of the cluster and
merged by scale in the interleaved NRG (nrgspectral:
fermion_impurity_shell with v2 and v3 or F as a triple, impurity_poles
with Gamma a triple and a length per chain;
docs/new_methods/impurity_cluster_nrg/README.md, section "Three baths").
The references are the block diagonalization of the cluster with the
three chains (test_impurity_cluster_nrg_two_bath.two_bath_reference,
which takes any list of chains), the run of two baths on the same two
chains, one bath per orbital for orbitals that do not talk to each
other, and the single-particle problem of a cluster at U = 0, on the
chains and in the continuum of the flat band."""

import warnings

import numpy as np
import pytest

from dmrgpy import nrgspectral, wilsonchain
from test_impurity_cluster_nrg import (CLUSTERS, anderson_level, cluster_h,
                                       modes, resolvent)
from test_impurity_cluster_nrg_two_bath import two_bath_reference, weights

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


def three_bath_shell(model, vs, tips, mu=0.0, nbath=3):
    """The start shell of a Hubbard cluster (test_impurity_cluster_nrg)
    with its first nbath baths on the orbitals (or combinations) vs."""
    no = len(model["e"])
    c = modes(2*no)
    H = cluster_h(c[0::2], c[1::2], **model)
    kw = dict(v=vs[0], v2=vs[1], v3=vs[2] if nbath == 3 else None)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, c[0::2], c[1::2],
                                                 tips=tips, **kw)
    return nrgspectral.fermion_impurity_shell(E, F, ops, mu=mu)


def flat_chains(ns, z, Lambda=2.0):
    """Chains of ns sites at the twists of three channels."""
    return [wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-1.0, 1.0),
                                     z=za, mesh="zp")
            for n, za in zip(ns, nrgspectral.channel_twists(z, len(ns)))]


@pytest.mark.parametrize("name,vs,n,z,T", [
    ("dimer", (0, 1, [0.6, 0.8]), (2, 2, 1), 0.2, 0.0),
    ("trimer", (0, 2, 1), (1, 2, 1), 0.8, 0.02)])
def test_three_baths_against_block_ed(name, vs, n, z, T):
    """Three chains with a length each, merged by scale (B1 before A1 on
    the dimer, the wrapped twist on the trimer), on two orbitals and a
    combination of the dimer and on the three orbitals of the trimer with
    the third bath on the middle one, untruncated, against the block
    diagonalization with the modes in the order cluster, A, B, C
    (measured 4.9e-13 and 4.3e-12), on multiplets and on the abelian
    route. The same with the chains in the
    reverse order is far away, so the test sees which chain is which.
    The hoppings of three merged chains fall by Lambda^(1/6) per site."""
    model = CLUSTERS[name]
    no = len(model["e"])
    tips = {"o%d" % i: i for i in range(no)}
    start = three_bath_shell(model, vs, tips, mu=0.12)
    assert start.channels == 3
    rs = [nrgspectral.impurity_poles(start, (0.05, 0.03, 0.04), n=n, D=1.0,
                                     Lambda=2.0, z=z, keep=None, T=T,
                                     bins_per_decade=None, su2=su2)
          for su2 in ("auto", False)]
    r = rs[0]
    assert r.su2 and not rs[1].su2
    assert [len(c[0]) for c in r.chains] == list(n)
    out = {}
    for order in (1, -1):
        out[order] = two_bath_reference(
            model, [weights(v, no) for v in vs], r.chains[::order],
            list(r.tD)[::order], {k: weights(u, no) for k, u in tips.items()},
            0.12, T, nrgspectral.DEG_TOL*r.omega_n[-1])
    for key, (w, W) in out[1].items():
        for x in rs:
            om, wt = x.by_operator[key]
            R = resolvent(om, wt)
            assert np.max(np.abs(R - resolvent(w, W))) < 1e-10
            assert np.max(np.abs(R - resolvent(*out[-1][key]))) > 0.1
            assert np.sum(wt) == pytest.approx(1.0, abs=1e-12)
    chains = flat_chains((20, 20, 20), z, Lambda=4.0)
    eps, t, chan = nrgspectral.merge_chains(chains, 45)
    ratio = np.abs(t[1:]/t[:-1])[15:]
    assert np.max(np.abs(ratio - 4.0**(-1.0/6.0))) < 0.01


@pytest.mark.parametrize("T", [0.0, 0.04])
def test_a_third_bath_with_gamma3_zero_is_two_baths(T):
    """Gamma3 = 0: the third chain does not couple to the cluster, and
    every spectrum of the cluster is that of the two baths on the same
    two chains, untruncated (measured 1.8e-14 and 2.1e-14 of the largest
    resolvent). The chains go in as wilson, so the two runs share them
    and the order of their sites; the third chain sits between them."""
    model = CLUSTERS["dimer"]
    tips = {"o0": 0, "o1": 1}
    vs = (0, 1, [0.6, 0.8])
    chains = flat_chains((2, 1, 2), 0.3)
    kw = dict(D=1.0, Lambda=2.0, keep=None, T=T, bins_per_decade=None,
              step="interleaved")
    r3 = nrgspectral.impurity_poles(three_bath_shell(model, vs, tips, 0.12),
                                    (0.05, 0.03, 0.0), wilson=chains, **kw)
    r2 = nrgspectral.impurity_poles(three_bath_shell(model, vs, tips, 0.12,
                                                     nbath=2),
                                    (0.05, 0.03), wilson=chains[:2], **kw)
    assert r3.site_channels != r2.site_channels
    for key in ("o0_up", "o1_up"):
        R = resolvent(*r2.by_operator[key])
        assert np.max(np.abs(resolvent(*r3.by_operator[key]) - R)) \
            < 1e-11*np.max(np.abs(R))


@pytest.mark.parametrize("T", [0.0, 0.5])
def test_three_baths_truncated_tail_equals_short_chains(T):
    """The cut after every site with three chains: the dimer on the
    coupled sites (1, 1, 2) and two more sites of each chain at t = 0,
    which come last in the merged order. keep 1100 cuts from the last
    coupled site on (4096 states, the shells before it hold at most
    1024), where every discarded state is an exact eigenstate, so the
    result is the untruncated one of the short chains, at T = 0 and at
    T > 0, where it checks the weights 4^(N-n) of the discarded states
    and the carry of two annihilators through the cut shells (measured
    3.8e-15 and 4.5e-15), on multiplets and on the abelian route with
    the lean and the full store (the T = 0 carry of the lean store forms
    only the rows it reads)."""
    start = three_bath_shell(CLUSTERS["dimer"], (0, 1, [0.6, 0.8]),
                             {"o0": 0, "o1": 1}, mu=0.05)
    chains = flat_chains((1, 1, 2), 0.1)
    long = [(np.concatenate([e, [0.0, 0.0]]), np.concatenate([t, [0.0, 0.0]]))
            for e, t in chains]
    kw = dict(D=1.0, T=T, bins_per_decade=None)
    G = (0.05, 0.03, 0.04)
    r4 = nrgspectral.impurity_poles(start, G, keep=None, wilson=chains, **kw)
    R = resolvent(r4.omega, r4.weight)
    for route in (dict(), dict(su2=False), dict(su2=False, store="full")):
        r6 = nrgspectral.impurity_poles(start, G, keep=1100, wilson=long,
                                        **route, **kw)
        k = r6.nkept
        assert k[3] == 1024 and max(k[4:-1]) < 4*k[3] # cut from site 4 on
        assert np.max(np.abs(R - resolvent(r6.omega, r6.weight))) < 1e-11
        assert r6.total == pytest.approx(r6.sum_rule, abs=1e-12)
        assert r6.trace == pytest.approx(1.0, abs=1e-12)
        if T > 0:
            assert np.sum(r6.discarded_weight[:-1]) > 0.1


def uncoupled_levels(U, ed):
    """Three Anderson levels with no hopping between them, and one."""
    three = three_bath_shell(dict(e=[ed]*3, hop={}, U=[U]*3), (0, 1, 2),
                             {"o0": 0, "o1": 1, "o2": 2})
    E, F = anderson_level(ed, U)
    return three, nrgspectral.fermion_impurity_shell(E, F)


@pytest.mark.parametrize("T", [0.0, 0.03])
def test_uncoupled_levels_are_one_bath_each_untruncated(T):
    """Three Anderson levels that do not talk to each other, each on its
    own chain: the spectrum of each is that of one level on its chain,
    exactly when nothing is cut (measured 5e-15 to 2.8e-14). With a cut
    it is a product of three Kondo problems, which this test does not
    reach."""
    three, one = uncoupled_levels(0.4, -0.15)
    r = nrgspectral.impurity_poles(three, (0.05, 0.03, 0.04), n=(1, 1, 2),
                                   D=1.0, Lambda=2.0, z=0.4, keep=None, T=T,
                                   bins_per_decade=None)
    for a, G in enumerate((0.05, 0.03, 0.04)):
        r1 = nrgspectral.impurity_poles(one, G, n=len(r.chains[a][0]),
                                        D=1.0, Lambda=2.0, keep=None, T=T,
                                        wilson=r.chains[a],
                                        bins_per_decade=None)
        R = resolvent(*r1.by_operator["d_up"])
        assert np.max(np.abs(resolvent(*r.by_operator["o%d_up" % a]) - R)) \
            < 1e-11*np.max(np.abs(R))


FREE3 = dict(e=[0.03, -0.02, 0.05], hop={(0, 1): 0.1, (1, 2): -0.08,
                                         (0, 2): 0.02}, U=[0.0]*3)


def free_h(model):
    no = len(model["e"])
    h = np.diag(np.asarray(model["e"], dtype=float))
    for (i, j), t in model["hop"].items():
        h[i, j] = h[j, i] = t
    return h


def single_particle(h, vs, chains, tD, orb):
    """Poles of orbital orb of the free cluster h with the chains (eps, t)
    coupled to the orbitals (weights) vs by the hoppings tD, diagonalized
    as one matrix."""
    no = len(h)
    ns = [len(eps) for eps, t in chains]
    Hs = np.zeros((no + sum(ns),)*2)
    Hs[:no, :no] = h
    for k, ((eps, t), td, v) in enumerate(zip(chains, tD, vs)):
        o = no + sum(ns[:k])
        m = len(eps)
        Hs[o:o+m, o:o+m] = np.diag(eps) + np.diag(t, 1) + np.diag(t, -1)
        Hs[:no, o] = Hs[o, :no] = td*np.asarray(v, dtype=float)
    e, V = np.linalg.eigh(Hs)
    return e, V[orb]**2


@pytest.mark.parametrize("T", [0.0, 0.05])
def test_free_cluster_is_its_single_particle_problem(T):
    """At U = 0 the many-body NRG of the cluster with three chains is the
    single-particle problem of the same chains, untruncated, at any T
    (the spectral function of free fermions does not depend on T)."""
    vs = (np.eye(3)[0], np.eye(3)[2], np.eye(3)[1])
    start = three_bath_shell(FREE3, vs, {"o0": 0, "o1": 1, "o2": 2})
    r = nrgspectral.impurity_poles(start, (0.05, 0.03, 0.04), n=(1, 2, 1),
                                   D=1.0, Lambda=2.0, z=0.6, keep=None, T=T,
                                   bins_per_decade=None)
    h = free_h(FREE3)
    for orb in range(3):
        R = resolvent(*single_particle(h, vs, r.chains, r.tD, orb))
        gap = np.max(np.abs(resolvent(*r.by_operator["o%d_up" % orb]) - R))
        assert gap < 1e-10*np.max(np.abs(R))


def continuum_poles(h, vs, Gammas, orb, npts=800):
    """A(w) dw of orbital orb of the free cluster h with three flat metals
    of half width 1: G = (w - h - sum_b Delta_b(w) P_b)^-1, with
    Delta_b = (Gamma_b/pi)(ln|(w + 1)/(w - 1)| - i pi) and P_b the
    projector on the orbital (weights) v_b, on a logarithmic grid."""
    x = np.geomspace(1e-7, 1.0, npts)
    edges = np.concatenate([-x[::-1], [0.0], x])
    w = 0.5*(edges[1:] + edges[:-1])
    P = [np.outer(v, v)/np.dot(v, v) for v in np.asarray(vs, dtype=float)]
    A = np.zeros(len(w))
    for k, x_ in enumerate(w):
        g = (np.log(np.abs((x_ + 1.0)/(x_ - 1.0))) - 1j*np.pi)/np.pi
        S = sum(G*g*p for G, p in zip(Gammas, P))
        A[k] = -np.linalg.inv(x_*np.eye(len(h)) - h - S)[orb, orb].imag/np.pi
    return w, A*np.diff(edges)


def test_three_chains_give_the_continuum_of_three_metals():
    """The three chains of impurity_didv carry the hybridization of three
    flat metals, its real part included: the free cluster on the chains
    of six twists (a multiple of 2K, so every channel sees the same
    meshes), broadened with the kernel of the NRG, equals the continuum
    Green function broadened the same way, on every orbital, to the error
    of the discretization (measured 2e-5 to 9e-5 of the peak). The
    continuum without the third metal is 0.10 to 0.55 of the peak away.
    The many-body run cuts hard (keep 20) and is read for its chains and
    for the checks of the twist average, whose window holds the whole
    cluster, so its share of the sum rule is 1."""
    vs = (np.eye(3)[0], np.eye(3)[2], np.eye(3)[1])
    G = (0.05, 0.03, 0.04)
    start = three_bath_shell(FREE3, vs, {"o0": 0, "o1": 1, "o2": 2})
    h = free_h(FREE3)
    es = np.concatenate([-np.geomspace(0.5, 1e-3, 13),
                         np.geomspace(1e-3, 0.5, 13)])
    b = 0.3
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, _, info = nrgspectral.impurity_didv(
            es, start, G, 0.0, nz=6, b=b, spin_factor=1.0, n=36, D=1.0,
            Lambda=2.0, keep=20, su2=False, adaptive=False) # the chains
    rs = info["results"]
    assert sorted(info["z"]) == pytest.approx([k/6.0 for k in range(6)])
    assert info["share"] == pytest.approx(1.0, abs=1e-12)
    assert info["start_cut"]["dropped"] == 0
    floor = nrgspectral.FLOOR*max(r.omega_n[-1] for r in rs)
    kw = dict(T=0.0, omega_N=rs[0].omega_n[-1], b=b, floor=floor)
    for orb in range(3):
        A = np.mean([nrgspectral.curve(es, *single_particle(h, vs, r.chains,
                                                            r.tD, orb), **kw)
                     for r in rs], axis=0)
        ref = nrgspectral.curve(es, *continuum_poles(h, vs, G, orb), **kw)
        apart = nrgspectral.curve(es, *continuum_poles(h, vs[:2], G[:2],
                                                       orb), **kw)
        top = np.max(ref)
        assert np.max(np.abs(A - ref)) < 5e-4*top
        assert np.max(np.abs(apart - ref)) > 0.05*top


@pytest.mark.parametrize("T", [0.0, 0.01])
def test_three_baths_on_multiplets_equal_the_abelian_route(T):
    """The route on spin multiplets (su2="auto") with three baths gives the
    curves of the abelian route, truncated, at T = 0 and T > 0, with a
    short third chain (measured 2e-15 to 7.5e-15 of the peak)."""
    model = CLUSTERS["dimer"]
    start = three_bath_shell(model, (0, 1, [0.6, 0.8]), {"o0": 0, "o1": 1},
                             mu=0.05)
    es = np.concatenate([-np.geomspace(0.5, 1e-4, 12),
                         np.geomspace(1e-4, 0.5, 12)])
    kw = dict(n=(6, 6, 3), D=1.0, Lambda=4.0, z=0.3, keep=200, T=T)
    rs = {su2: nrgspectral.impurity_poles(start, (0.05, 0.03, 0.04),
                                          su2=su2, **kw)
          for su2 in ("auto", False)}
    assert rs["auto"].su2 and not rs[False].su2
    for key in ("o0_up", "o1_up"):
        A = {su2: nrgspectral.curve(es, *r.by_operator[key], T=T,
                                    omega_N=r.omega_n[-1], b=0.5)
             for su2, r in rs.items()}
        top = np.max(np.abs(A[False]))
        assert np.max(np.abs(A["auto"] - A[False])) < 1e-12*top


def test_a_gapped_orbital_converges_with_the_length_of_its_chain():
    """Two Anderson end orbitals (U = 0.5 at -U/2) with a bath each and
    an empty middle orbital at 0.3 with the third bath, all hoppings 0.05
    and every Gamma 0.05: the spectrum of the middle orbital above
    |w| = 0.05 converges with the length n3 of its chain once the end of
    the chain, D Lambda^(-(n3-1)/2), is far below 0.05, as at U = 0
    (README, section "Three baths"): n3 = 12 is within 1e-3 of the peak
    of n3 = 20 (measured 6e-5, and 1.6e-4 at keep 2000), n3 = 8 is not
    (1.2e-2 and 1.4e-2). The short chain is
    the first n3 sites of the full one, so the runs share their first
    shells."""
    U = 0.5
    model = dict(e=[-U/2, 0.3, -U/2], hop={(0, 1): 0.05, (1, 2): 0.05},
                 U=[U, U, U])
    start = three_bath_shell(model, (0, 2, 1), {"o0": 0, "o1": 1, "o2": 2})
    es = np.concatenate([-np.geomspace(1.0, 0.05, 14),
                         np.geomspace(0.05, 1.0, 14)])
    A = {}
    for n3 in (8, 12, 20):
        r = nrgspectral.impurity_poles(start, (0.05, 0.05, 0.05),
                                       n=(20, 20, n3), D=1.0, Lambda=4.0,
                                       z=0.0, keep=1000, T=0.0)
        A[n3] = nrgspectral.curve(es, *r.by_operator["o1_up"], T=0.0,
                                  omega_N=r.omega_n[-1], b=0.4)
    top = np.max(A[20])
    assert np.max(np.abs(A[12] - A[20])) < 1e-3*top
    assert np.max(np.abs(A[8] - A[20])) > 3e-3*top
