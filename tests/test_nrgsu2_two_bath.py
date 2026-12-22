"""Tests of the NRG on spin multiplets (nrgsu2) with two baths, two Wilson
chains on two orbitals (or combinations) of a cluster
(docs/new_methods/su2_nrg/README.md, section "Two channels"). The
references are the block diagonalization of the cluster with both chains
(test_impurity_cluster_nrg_two_bath.py), which does not rest on either
NRG route, and the abelian route of nrgspectral on the same start shell
and keep, which must give the same poles where its cut keeps whole
multiplets, as every truncated comparison asserts."""

import warnings

import numpy as np
import pytest

from dmrgpy import nrgspectral, nrgsu2, wilsonchain
from test_impurity_cluster_nrg import CLUSTERS, resolvent
from test_impurity_cluster_nrg_two_bath import (two_bath_reference,
                                                two_bath_shell, weights)

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

ES = np.concatenate([-np.logspace(0, -5, 60), np.logspace(-5, 0, 60)])
GAMMA = (0.05, 0.03)


@pytest.mark.parametrize("name,vA,vB,T", [
    ("dimer", [1.0, 0.0], [0.0, 1.0], 0.0),
    ("trimer", [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.02)])
def test_two_baths_on_multiplets_against_block_ed(name, vA, vB, T):
    """Two Wilson chains of two sites each, of different twists and
    couplings, on the two end orbitals of a Hubbard cluster with a pair
    hopping and a Hund exchange, untruncated: the poles on multiplets are
    those of the block diagonalization (measured 1.8e-12 to 2.6e-12 on the
    dimer, 1e-13 on the trimer). The site A1 hops to A0 across B0, so this
    checks the carry of the annihilator of the other chain."""
    model = CLUSTERS[name]
    no = len(model["e"])
    chains = [wilsonchain.wilson_chain(2, Lambda=2.0, band=(-1.0, 1.0), z=z,
                                       mesh="zp") for z in (0.2, 0.7)]
    tDs = [nrgspectral.bath_hopping(g, D=1.0, mesh="zp") for g in GAMMA]
    tips = {"o%d" % i: i for i in range(no)} if no == 2 else {"o1": 1}
    start = two_bath_shell(model, vA, vB, tips, mu=0.12)
    eps = np.ravel(np.column_stack([chains[0][0], chains[1][0]]))
    hops = np.concatenate([tDs, np.ravel(np.column_stack([chains[0][1],
                                                          chains[1][1]]))])
    r = nrgsu2.spectral_poles(start, eps, hops, keep=None, T=T,
                              bins_per_decade=None)
    ref = two_bath_reference(model, [weights(vA, no), weights(vB, no)],
                             chains, tDs,
                             {k: weights(u, no) for k, u in tips.items()},
                             0.12, T, nrgspectral.DEG_TOL*abs(hops[-1]))
    for key, (w, W) in ref.items():
        om, wt = r.by_operator[key]
        assert np.max(np.abs(resolvent(om, wt) - resolvent(w, W))) < 1e-10
        assert np.sum(wt) == pytest.approx(1.0, abs=1e-12)
    assert r.trace == pytest.approx(1.0, abs=1e-12)


def kept_multiplets(r, start, step):
    """Both forward passes of the chain of the abelian result r: asserts
    that the abelian cut keeps whole multiplets on every shell, its kept
    states per (Q, 2Sz) those of the multiplets kept per (Q, 2S), and that
    some shell is cut."""
    n = len(r.omega_n) - 1
    if step == "pair":
        eps, hops, chan = (np.repeat(r.eps, 2)[:n],
                           np.concatenate([r.tD, np.repeat(r.t, 2)])[:n],
                           None)
    else: # the chains of impurity_poles, A0, B0, then merged by scale
        chains, meps, mt, ch = nrgspectral._interleaved_chains(
            len(r.eps), r.Lambda, r.D, r.z, r.mesh, None)
        eps = np.concatenate([[chains[0][0][0], chains[1][0][0]], meps])[:n]
        hops = np.concatenate([r.tD, mt])[:n]
        chan = ([0, 1] + list(ch))[:n]
        assert chan == list(r.site_channels[:n])
    st = nrgspectral.StartShell(start.E, start.F, start.ops, start.shift,
                                anti=start.anti, omega=1.0, info=start.info,
                                F2=start.F2, Sp=start.Sp)
    ab = nrgspectral.iterate(st, eps, hops, keep=r.keep,
                             flip=nrgspectral._flip_symmetric(st),
                             keep0=r.keep0, step=step, channels=chan)
    su = nrgsu2.iterate(nrgsu2.multiplets(st), eps, hops, keep=r.keep,
                        keep0=r.keep0, step=step, channels=chan)
    assert len(ab) == len(su) == n + 1
    for a, s in zip(ab, su):
        expanded = {}
        for (q, s2), k in s.nk.items():
            for m2 in range(-s2, s2 + 1, 2):
                expanded[(q, m2)] = expanded.get((q, m2), 0) + k
        assert ({lab: k for lab, k in a.nk.items() if k}
                == {lab: k for lab, k in expanded.items() if k})
    kept = [sum(sh.nk.values()) for sh in ab]
    assert any(b < 4*a for a, b in zip(kept[1:], kept[2:]))


@pytest.mark.parametrize("step", ["pair", "interleaved"])
@pytest.mark.parametrize("name,vA,vB,T,bins", [
    ("dimer", [1.0, 0.0], [0.0, 1.0], 0.0, None),
    ("trimer", [0.0, 0.6, 0.8], [1.0, 0.0, 0.0], 0.02, 200)])
def test_two_baths_on_multiplets_equal_the_abelian_route(step, name, vA, vB,
                                                         T, bins):
    """impurity_poles with two baths on a truncated chain: su2="auto" runs
    on multiplets, and its poles and curves are those of the abelian route
    (su2=False) with the same states kept, on both steps, on the dimer at
    T = 0 (raw poles) and the trimer, with one bath on a combination of
    orbitals, at T > 0 (binned, with the discarded pairs binned in the
    forward pass). Measured: curves 8e-16 to 2.2e-14 of their peak,
    resolvents 6e-15 to 7e-13."""
    model = CLUSTERS[name]
    tips = {"o%d" % i: i for i in range(len(model["e"]))}
    start = two_bath_shell(model, vA, vB, tips, mu=0.12)
    kw = dict(n=6, D=1.0, Lambda=2.0, z=0.3, keep=300, T=T, step=step,
              bins_per_decade=bins)
    rs = nrgspectral.impurity_poles(start, GAMMA, **kw)
    ra = nrgspectral.impurity_poles(start, GAMMA, su2=False, **kw)
    assert rs.su2 and not ra.su2 and rs.channels == ra.channels == 2
    kept_multiplets(ra, start, step)
    np.testing.assert_array_equal(rs.nkept, ra.nkept)
    for key in tips:
        wa, Wa = ra.by_operator[key + "_up"]
        ws, Ws = rs.by_operator[key + "_up"]
        scale = np.max(np.abs(resolvent(wa, np.abs(Wa))))
        assert np.max(np.abs(resolvent(wa, Wa) - resolvent(ws, Ws))) \
            < 1e-10*scale
        c = dict(T=T, omega_N=ra.omega_n[-1], b=0.5, tip_fermi=False)
        ca = nrgspectral.curve(ES, wa, Wa, **c)
        cs = nrgspectral.curve(ES, ws, Ws, **c)
        assert np.max(np.abs(ca - cs)) < 1e-10*np.max(np.abs(ca))
    assert rs.total == pytest.approx(rs.sum_rule, abs=1e-12)
    assert rs.sum_rule == pytest.approx(len(tips), abs=1e-12)
    assert rs.trace == pytest.approx(1.0, abs=1e-12)


def test_impurity_didv_with_two_baths_runs_on_multiplets():
    """impurity_didv with two baths decides the route once for all twists:
    on multiplets its dI/dV, comb, share and start_cut are those of the
    abelian route, at T > 0 with the stop by stop_omega (T/100) read after
    a pair (measured 3e-14 of the peak)."""
    start = two_bath_shell(CLUSTERS["dimer"], [0.6, 0.8], [0.0, 1.0],
                           {"o0": 0, "o1": 1}, mu=0.12)
    es = np.concatenate([-np.logspace(0, -3, 25), [0.0],
                         np.logspace(-3, 0, 25)])
    kw = dict(nz=2, b=0.3, n=16, D=1.0, Lambda=4.0, keep=200,
              adaptive=False) # adaptive: test_nrg_adaptive_routes.py
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        _, A, info = nrgspectral.impurity_didv(es, start, GAMMA, 0.01, **kw)
    _, B, ref = nrgspectral.impurity_didv(es, start, GAMMA, 0.01, su2=False,
                                          **kw)
    assert not any("su2" in str(w.message) for w in rec) # no fall-back
    assert info["su2"] and not ref["su2"]
    for key in B:
        top = np.max(np.abs(B[key]))
        assert np.max(np.abs(A[key] - B[key])) < 1e-10*top
        assert info["comb"][key] == pytest.approx(ref["comb"][key], abs=1e-8)
    assert info["share"] == pytest.approx(ref["share"], abs=1e-12)
    assert info["start_cut"] == ref["start_cut"]
    for rs, ra in zip(info["results"], ref["results"]):
        assert rs.su2 and rs.stop == ra.stop == "omega"
        np.testing.assert_array_equal(rs.nkept, ra.nkept)


def test_a_second_bath_that_is_no_tensor_operator_is_refused():
    """The annihilator of the second bath is read as a spin-1/2 tensor
    operator, from one member of each pair of multiplets. One with the
    blocks of one spin projection removed is not one, and on multiplets it
    would give the poles of another model: multiplets refuses it, and
    su2="auto" takes the abelian route with its poles to rounding, with
    no warning, since that is the route for such a shell."""
    start = two_bath_shell(CLUSTERS["dimer"], [1.0, 0.0], [0.0, 1.0],
                           {"o0": 0}, mu=0.12)
    start.F2 = {1: start.F2[1], -1: {key: M for key, M in
                                     start.F2[-1].items() if key[1][1] != 1}}
    with pytest.raises(nrgsu2.SU2Error):
        nrgsu2.multiplets(start)
    kw = dict(n=4, D=1.0, keep=200, bins_per_decade=None)
    with warnings.catch_warnings(record=True) as rec:
        warnings.simplefilter("always")
        r = nrgspectral.impurity_poles(start, GAMMA, **kw)
    ref = nrgspectral.impurity_poles(start, GAMMA, su2=False, **kw)
    assert not r.su2
    assert not any("su2" in str(w.message) for w in rec)
    for a, b in zip(r.by_operator["o0_up"], ref.by_operator["o0_up"]):
        np.testing.assert_allclose(a, b, rtol=0, atol=1e-12)
