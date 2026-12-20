"""Tests of the interleaved NRG (iNRG) of two channels in nrgspectral
(step="interleaved" of iterate, spectral_poles, impurity_poles,
channel_poles and channel_thermo; channel_twists, merge_chains,
channel_critical_coupling; docs/new_methods/impurity_cluster_nrg/README.md,
section "The interleaved NRG"). The method is Mitchell, Galpin,
Wilson-Fletcher, Logan and Bulla, arXiv:1308.1903, and Stadler, Mitchell,
von Delft and Weichselbaum, arXiv:1602.02182. iNRG changes the
discretization, so every reference is built on its own chains: block
diagonalizations of the same discretized model, the exact density of
states of a free chain, and the fixed points of the two-channel Kondo
model."""

import numpy as np
import pytest

from dmrgpy import nrgspectral, wilsonchain
from test_impurity_cluster_nrg import CLUSTERS, anderson_level, resolvent
from test_impurity_cluster_nrg_two_bath import (two_bath_reference,
                                                two_bath_shell, weights)
from test_nrg_spin_channels import SP, SP1, SZ, SZ1, spin_reference

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


def test_merged_chains_fall_by_the_quarter_power():
    """Two chains at the twists z and z + 1/4 (mod 1), merged by scale:
    the hoppings fall by Lambda^(1/4) from site to site once past the top
    of the band (measured 0.7038 to 0.7075 for 0.7071 at Lambda = 4), and
    a twist past 1 makes the chain of channel 1 lead by two sites, so the
    merged order does not alternate there."""
    for z in (0.2, 0.8):
        chains = [wilsonchain.wilson_chain(14, Lambda=4.0, band=(-1.0, 1.0),
                                           z=za, mesh="zp")
                  for za in nrgspectral.channel_twists(z, 2)]
        eps, t, chan = nrgspectral.merge_chains(chains, 20)
        r = np.abs(t[1:]/t[:-1])[10:]
        assert np.max(np.abs(r - 4.0**-0.25)) < 0.01
        if z == 0.8:
            assert sum(chan[:6]) >= 4 # channel 1 first


@pytest.mark.parametrize("name,z,T", [("dimer", 0.2, 0.0),
                                      ("dimer", 0.8, 0.03),
                                      ("trimer", 0.55, 0.02)])
def test_interleaved_against_block_ed(name, z, T):
    """With no truncation the interleaved step on a Hubbard cluster with
    two baths is the block diagonalization of the same discretized model:
    chain A at the twist z, chain B at (z + 1/4) mod 1, merged by scale
    into an order that is not the alternation (B0, B1 in a row at
    z = 0.2), which checks the fermion signs of any order (measured
    1.1e-12 to 1.6e-12 on the dimer)."""
    model = CLUSTERS[name]
    no = len(model["e"])
    vA, vB = ([0.6, 0.8], [0.0, 1.0]) if no == 2 else ([1, 0, 0], [0, 0, 1])
    tips = {"o%d" % i: i for i in range(no)} if no == 2 else {"o1": 1}
    start = two_bath_shell(model, vA, vB, tips, mu=0.12)
    r = nrgspectral.impurity_poles(start, (0.05, 0.03), n=2,
                                   D=1.0, Lambda=2.0, z=z, keep=None, T=T,
                                   step="interleaved", bins_per_decade=None)
    if z == 0.2:
        assert r.site_channels == [0, 1, 1, 0]
    ref = two_bath_reference(model, [weights(vA, no), weights(vB, no)],
                             r.chains, list(r.tD),
                             {k: weights(u, no) for k, u in tips.items()},
                             0.12, T, nrgspectral.DEG_TOL*r.omega_n[-1])
    for key, (w, W) in ref.items():
        om, wt = r.by_operator[key]
        assert np.max(np.abs(resolvent(om, wt) - resolvent(w, W))) < 1e-10
        assert np.sum(wt) == pytest.approx(1.0, abs=1e-12)


@pytest.mark.parametrize("T", [0.0, 0.03])
def test_interleaved_spin_route_against_block_ed(T):
    """The spin route with the interleaved step: three spins 1/2 with the
    end spins on two chains of different twists (merged by scale), the
    tip on the middle spin, untruncated, against the block
    diagonalization with the modes of chain A before those of chain B."""
    Hc, Sz, Sp, s2 = nrgspectral._heisenberg_cluster(3, 0.4, 0.02)
    spins = [(Sz[0], Sp[0]), (Sz[2], Sp[2])]
    J = [0.35, 0.25]
    tips = nrgspectral.tunneling_tips([0.3, -0.2], [1.0, 0.7], Sz[1], Sp[1])
    r = nrgspectral.channel_poles(Hc, s2, spins, J, tips=tips, n=2,
                                  Lambda=2.0, z=0.8, keep=None, T=T,
                                  step="interleaved", bins_per_decade=None)
    ref = spin_reference(Hc, s2, spins, J, r.chains, tips, T,
                         nrgspectral.DEG_TOL*r.omega_n[-1])
    for name, (w, W) in ref.items():
        om, wt = r.by_operator[name]
        assert np.max(np.abs(resolvent(om, wt) - resolvent(w, W))) < 1e-10
    assert r.total == pytest.approx(r.sum_rule, abs=1e-12)


@pytest.mark.parametrize("T", [0.0, 0.5])
def test_interleaved_truncated_tail_equals_short_chains(T):
    """The cut after every site: the dimer on two coupled sites of each of
    two different chains, and two more sites of each at t = 0, merged by
    scale (the decoupled sites last). keep 1100 cuts from the last
    coupled site on (4096 states, the shells before it hold at most
    1024), where every discarded state is an exact eigenstate, so the
    result is the untruncated one of the short
    chains, at T = 0 and at T > 0, where it checks the weights 4^(N-n)
    of the discarded states with a cut after each site."""
    start = two_bath_shell(CLUSTERS["dimer"], [1.0, 0.0], [0.0, 1.0],
                           {"o0": 0, "o1": 1}, mu=0.05)
    chains = [wilsonchain.wilson_chain(2, Lambda=2.0, band=(-1.0, 1.0), z=z,
                                       mesh="zp") for z in (0.1, 0.6)]
    long = [(np.concatenate([e, [0.0, 0.0]]), np.concatenate([t, [0.0, 0.0]]))
            for e, t in chains]
    kw = dict(D=1.0, T=T, bins_per_decade=None, step="interleaved")
    r2 = nrgspectral.impurity_poles(start, (0.05, 0.03), n=2, keep=None,
                                    wilson=chains, **kw)
    r4 = nrgspectral.impurity_poles(start, (0.05, 0.03), n=4, keep=1100,
                                    wilson=long, **kw)
    assert r4.site_channels[-4:] in ([0, 1, 0, 1], [0, 0, 1, 1])
    k = r4.nkept
    assert k[3] == 1024 and all(x < 4*k[3] for x in k[4:]) # cut from site 4
    assert np.max(np.abs(resolvent(r2.omega, r2.weight)
                         - resolvent(r4.omega, r4.weight))) < 1e-11
    assert r4.total == pytest.approx(r4.sum_rule, abs=1e-12)
    assert r4.trace == pytest.approx(1.0, abs=1e-12)
    if T > 0:
        assert np.sum(r4.discarded_weight[:-1]) > 0.1


def free_ratio(step, keep, n, Lambda, nz, es, b=0.8):
    """The density of states of the first site of each of two free chains
    (a decoupled spin), twist averaged, over the exact one of its own
    chain broadened the same way, at es."""
    res = [nrgspectral.channel_poles(np.zeros((2, 2)), [1, -1],
                                     [(SZ, SP)]*2, [0.0, 0.0], n=n,
                                     Lambda=Lambda, keep=keep,
                                     z=k/float(nz), step=step)
           for k in range(nz)]
    floor = nrgspectral.FLOOR*max(r.omega_n[-1] for r in res)
    out = []
    for a in (0, 1):
        A, X = [], []
        for r in res:
            eps, t = r.chains[a]
            e, U = np.linalg.eigh(np.diag(eps) + np.diag(t, 1)
                                  + np.diag(t, -1))
            kw = dict(T=0.0, omega_N=r.omega_n[-1], b=b, floor=floor)
            A.append(nrgspectral.curve(es, *r.by_operator["f%d_up" % a],
                                       **kw))
            X.append(nrgspectral.curve(es, e, U[0]**2, **kw))
        out.append(np.mean(A, axis=0)/np.mean(X, axis=0))
    return np.array(out)


@pytest.mark.parametrize("n,keep,es", [
    (16, 2000, (1e-3, 1e-5)),
    (22, 3000, (1e-3, 1e-5, 1e-7))])
def test_free_chains_interleaved(n, keep, es):
    """Two free chains (a decoupled spin) at Lambda = 8, two twists: the
    density of states of the first site of each chain is its exact value
    to 1e-2, read above the floor of the curve (measured 0.8% at 16
    pairs and keep 2000; 0.4% at 22 pairs and keep 3000, against 19% at
    keep 1000)."""
    ratio = free_ratio("interleaved", keep, n, 8.0, 2, np.array(es))
    assert np.max(np.abs(ratio - 1.0)) < 1e-2


def channel_entropy(J, keep, spins=None, Hc=None, labels=(1, -1), n=24):
    th = nrgspectral.channel_thermo(
        np.zeros((2, 2)) if Hc is None else Hc, list(labels),
        [(SZ, SP)]*2 if spins is None else spins, J, n=n, keep=keep,
        Lambda=8.0, beta_bar=1.5, step="interleaved")
    return nrgspectral.shell_average(th["T"], th["S_imp"], 4)


def test_two_channel_kondo_thermodynamics_interleaved():
    """A spin 1/2 on two channels with the interleaved step, Lambda = 8,
    beta_bar = 1.5, keep 300, read with the average over the four shells
    of a period. At the coupling J1c tuned on a longer chain the entropy
    ends at ln sqrt 2; at equal bare couplings it ends at 0, the Fermi
    liquid of one channel, since the meshes of the two channels differ;
    J1 = 0.995 J1c follows the curve of J1c and then goes to 0; a
    decoupled spin keeps ln 2 below T = 1e-3 (measured 0.690, while the
    shells near the band edge, cut at keep 300, give 0.59 to 0.68); and
    a spin 1 on two equal channels is screened. Measured: 0.3485 for
    ln sqrt 2 = 0.3466, 0.3754 against 0.3769 at T = 3e-5."""
    J1c, info = nrgspectral.channel_critical_coupling(
        np.zeros((2, 2)), [1, -1], [(SZ, SP)]*2, [0.4, 0.4], n=40,
        Lambda=8.0, keep=300, rtol=1e-7)
    assert abs(J1c/0.4 - 1.0) > 5e-3 # the meshes break the symmetry
    T, ck = channel_entropy([0.4, J1c], 300)
    assert ck[-1] == pytest.approx(0.5*np.log(2.0), abs=0.01)
    _, eq = channel_entropy([0.4, 0.4], 300)
    assert abs(eq[-1]) < 0.01
    _, asym = channel_entropy([0.4, 0.995*J1c], 300)
    i = np.argmin(np.abs(np.log(T/3e-5)))
    assert abs(asym[i] - ck[i]) < 0.01 and abs(asym[-1]) < 0.01
    _, free = channel_entropy([0.0, 0.0], 300)
    assert np.max(np.abs(free[T < 1e-3] - np.log(2.0))) < 0.01
    _, s1 = channel_entropy([0.4, 0.4], 300, [(SZ1, SP1)]*2,
                            np.zeros((3, 3)), (2, 0, -2))
    assert abs(s1[-1]) < 0.01


def test_a_bracket_without_the_critical_point_is_refused_on_a_short_chain():
    """On a short chain (n = 16) an end of the bracket can still be in its
    crossover, so its levels differ from those of the other end although
    the bracket holds no critical point. Each end must be nearer the
    Fermi liquid of its own channel: the bracket [1.008, 1.092] J1c(16)
    is refused (the bisection returned 1.013 J1c there, whose entropy
    leaves ln sqrt 2 at T = 1e-5 on n = 40), while the bracket around J1c
    at the same n still gives J1c (hole hunt of 2026-12-18)."""
    args = (np.zeros((2, 2)), [1, -1], [(SZ, SP)]*2)
    kw = dict(n=16, Lambda=8.0, keep=300, rtol=1e-7)
    J1c, info = nrgspectral.channel_critical_coupling(*args, [0.4, 0.4],
                                                      detune=0.05, **kw)
    lower, upper = info["ends"]
    assert lower[0] < lower[1] and upper[1] < upper[0]
    with pytest.raises(ValueError):
        nrgspectral.channel_critical_coupling(*args, [0.4, 1.05*J1c],
                                              detune=0.04, **kw)


def test_friedel_sum_rule_interleaved():
    """The symmetric Anderson level on two baths with the interleaved
    step, T = 0, keep 2400: pi (Gamma1 + Gamma2) A(0) = 1 to 3e-2, also
    with the two baths swapped, whose meshes then differ. iNRG is about
    2% low here and does not converge to 1% in keep (measured 0.979 and
    0.986 at two twists, 0.977 and 0.983 at four; 0.988 to 0.995 at keep
    1200 and two twists, 0.959 to 0.965 at four), and neither does the
    step of 16 states (1.006 at keep 600 and two twists, 1.029 and 0.945
    at keep 600 and 1200 and four twists)."""
    E, F = anderson_level(-0.25, 0.5)
    two = nrgspectral.fermion_impurity_shell(E, (F, F))
    kw = dict(T=0.0, nz=2, b=0.6, n=30, Lambda=4.0, D=1.0, keep=2400,
              spin_factor=1.0, step="interleaved",
              adaptive=False) # the measured fixed kernel
    for G in ((0.03, 0.02), (0.02, 0.03)):
        _, A, _ = nrgspectral.impurity_didv(np.array([0.0]), two, G, **kw)
        assert np.pi*0.05*A["d_up"][0] == pytest.approx(1.0, abs=0.03)


def test_two_channel_kondo_value_interleaved():
    """The density of states of the first site of each channel at T = 0,
    over its exact free value (both averaged over two twists, then
    divided), for a spin 1/2 on two channels, keep 1000, read at 1e-7
    and 1e-9 on 30 pairs. At J1c, tuned for each twist on 34 pairs, each
    channel is near 1/2, the two-channel Kondo value (measured 0.53 to
    0.56; 0.502 to 0.506 at keep 3000). At equal bare couplings the mesh
    of one twist favours one channel, and the two channels go apart, to
    the Fermi liquid of one channel. Averaged over the two twists they
    would give 1/2 each, since each twist favours the other channel, so
    that case is read on one twist (measured 1.03 to 1.08 and below
    1e-4 at z = 0)."""
    es = np.array([1e-7, 1e-9])
    H0, sp = np.zeros((2, 2)), [(SZ, SP)]*2

    def curves(J1, z):
        r = nrgspectral.channel_poles(H0, [1, -1], sp, [0.4, J1], n=30,
                                      Lambda=8.0, keep=1000, z=z,
                                      step="interleaved")
        c = dict(T=0.0, omega_N=r.omega_n[-1], b=0.8)
        A, X = [], []
        for a in (0, 1):
            eps, t = r.chains[a]
            e, U = np.linalg.eigh(np.diag(eps) + np.diag(t, 1)
                                  + np.diag(t, -1))
            A.append(nrgspectral.curve(es, *r.by_operator["f%d_up" % a],
                                       **c))
            X.append(nrgspectral.curve(es, e, U[0]**2, **c))
        return np.array(A), np.array(X)
    A, X = [], []
    for z in (0.0, 0.5):
        J1c, _ = nrgspectral.channel_critical_coupling(
            H0, [1, -1], sp, [0.4, 0.4], n=34, Lambda=8.0, keep=1000, z=z,
            rtol=1e-6)
        a, x = curves(J1c, z)
        A.append(a)
        X.append(x)
    ck = np.mean(A, axis=0)/np.mean(X, axis=0)
    a, x = curves(0.4, 0.0)
    eq = a/x
    assert np.max(np.abs(ck - 0.5)) < 0.08
    assert abs(eq[0, -1] - eq[1, -1]) > 0.5
