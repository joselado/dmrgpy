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

from dmrgpy import nrgspectral, nrgthermo, wilsonchain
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
