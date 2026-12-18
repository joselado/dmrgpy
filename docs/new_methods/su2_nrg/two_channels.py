"""The checks of section 9 of the README (two channels): the route on
multiplets with two baths against the block diagonalization of the
cluster with both chains, untruncated, and against the abelian route at
the same keep, on both steps, with the check that the abelian cut keeps
whole multiplets on every shell. Prints every number of the two tables.

usage: python two_channels.py   (from the root of the repository, BLAS
on one thread; about one minute and 3 GB on one core)"""
import os
import sys
import time
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tests"))
import numpy as np
warnings.simplefilter("ignore")
from dmrgpy import nrgspectral, nrgsu2, wilsonchain
from test_impurity_cluster_nrg import CLUSTERS, resolvent
from test_impurity_cluster_nrg_two_bath import (two_bath_reference,
                                                two_bath_shell, weights)

ES = np.concatenate([-np.logspace(0, -5, 60), np.logspace(-5, 0, 60)])

print("== untruncated against block ED")
for name, vA, vB, T in [("dimer", [1.0, 0.0], [0.0, 1.0], 0.0),
                        ("dimer", [0.6, 0.8], [0.0, 1.0], 0.03),
                        ("trimer", [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.02)]:
    model = CLUSTERS[name]
    no = len(model["e"])
    chains = [wilsonchain.wilson_chain(2, Lambda=2.0, band=(-1.0, 1.0), z=z,
                                       mesh="zp") for z in (0.2, 0.7)]
    tDs = [nrgspectral.bath_hopping(g, D=1.0, mesh="zp") for g in (0.05, 0.03)]
    tips = {"o%d" % i: i for i in range(no)} if no == 2 else {"o1": 1}
    start = two_bath_shell(model, vA, vB, tips, mu=0.12)
    eps = np.ravel(np.column_stack([chains[0][0], chains[1][0]]))
    hops = np.concatenate([tDs, np.ravel(np.column_stack([chains[0][1],
                                                          chains[1][1]]))])
    r = nrgsu2.spectral_poles(start, eps, hops, keep=None, T=T,
                              bins_per_decade=None)
    ra = nrgspectral.spectral_poles(start, eps, hops, keep=None, T=T,
                                    bins_per_decade=None)
    ref = two_bath_reference(model, [weights(vA, no), weights(vB, no)],
                             chains, tDs,
                             {k: weights(u, no) for k, u in tips.items()},
                             0.12, T, nrgspectral.DEG_TOL*abs(hops[-1]))
    for key, (w, W) in ref.items():
        om, wt = r.by_operator[key]
        print(name, T, key, "su2-ED %.3g" % np.max(np.abs(
            resolvent(om, wt) - resolvent(w, W))), "ab-ED %.3g" % np.max(
            np.abs(resolvent(*ra.by_operator[key]) - resolvent(w, W))),
            "sum %.3g" % (np.sum(wt) - 1.0), flush=True)
    print("   trace %.3g total-sum_rule %.3g" % (r.trace - 1.0,
                                                r.total - r.sum_rule))


def whole(start, eps, t, keep, step, channels, keep0=None):
    flip = nrgspectral._flip_symmetric(start)
    ab = nrgspectral.iterate(start, eps, t, keep=keep, flip=flip, keep0=keep0,
                             step=step, channels=channels)
    su = nrgsu2.iterate(nrgsu2.multiplets(start), eps, t, keep=keep,
                        keep0=keep0, step=step, channels=channels)
    assert len(ab) == len(su)
    ok = True
    for a, s in zip(ab, su):
        expanded = {}
        for (q, s2), k in s.nk.items():
            for m2 in range(-s2, s2 + 1, 2):
                expanded[(q, m2)] = expanded.get((q, m2), 0) + k
        nk = {lab: k for lab, k in a.nk.items() if k}
        ok = ok and nk == {lab: k for lab, k in expanded.items() if k}
    return ok, [sum(sh.nk.values()) for sh in ab]


def compare(ra, rs, names):
    out = []
    for name in names:
        wa, Wa = ra.by_operator[name]
        ws, Ws = rs.by_operator[name]
        scale = np.max(np.abs(resolvent(wa, np.abs(Wa))))
        dres = np.max(np.abs(resolvent(wa, Wa) - resolvent(ws, Ws)))/scale
        kw = dict(T=ra.T, omega_N=ra.omega_n[-1], b=0.5, tip_fermi=False)
        ca = nrgspectral.curve(ES, wa, Wa, **kw)
        cs = nrgspectral.curve(ES, ws, Ws, **kw)
        dc = np.max(np.abs(ca - cs))/np.max(np.abs(ca))
        out.append((name, dres, dc))
    return out


print("== truncated against the abelian route")
for step in ("pair", "interleaved"):
    for name, vA, vB, T, keep in [
            ("dimer", [1.0, 0.0], [0.0, 1.0], 0.0, 300),
            ("dimer", [0.6, 0.8], [0.0, 1.0], 0.03, 300),
            ("trimer", [1.0, 0.0, 0.0], [0.0, 0.0, 1.0], 0.0, 400),
            ("trimer", [0.0, 0.6, 0.8], [1.0, 0.0, 0.0], 0.02, 300)]:
        model = CLUSTERS[name]
        no = len(model["e"])
        tips = {"o%d" % i: i for i in range(no)}
        start = two_bath_shell(model, vA, vB, tips, mu=0.12)
        kw = dict(n=6, D=1.0, Lambda=2.0, z=0.3, keep=keep, T=T, step=step,
                  bins_per_decade=200 if name == "trimer" and T > 0
                  else None)
        t0 = time.time()
        ra = nrgspectral.impurity_poles(start, (0.05, 0.03), su2=False, **kw)
        t1 = time.time()
        rs = nrgspectral.impurity_poles(start, (0.05, 0.03), su2=True, **kw)
        t2 = time.time()
        assert rs.su2 and not ra.su2
        n = len(ra.omega_n) - 1
        if step == "pair":
            eps, hops, ch = (np.repeat(ra.eps, 2)[:n],
                             np.concatenate([ra.tD, np.repeat(ra.t, 2)])[:n],
                             None)
        else:
            chains, meps, mt, chan = nrgspectral._interleaved_chains(
                6, 2.0, 1.0, 0.3, "zp", None)
            eps = np.concatenate([[chains[0][0][0], chains[1][0][0]],
                                  meps])[:n]
            hops = np.concatenate([ra.tD, mt])[:n]
            ch = ([0, 1] + list(chan))[:n]
            assert ch == list(ra.site_channels[:n])
        st = nrgspectral.StartShell(start.E, start.F, start.ops, start.shift,
                                    anti=start.anti, omega=1.0,
                                    info=start.info, F2=start.F2,
                                    Sp=start.Sp)
        if eps is not None:
            ok, kept = whole(st, eps, hops, keep, step, ch)
        else:
            ok, kept = None, list(ra.nkept)
        res = compare(ra, rs, sorted(k + "_up" for k in tips))
        print(step, name, "T", T, "keep", keep, "whole", ok,
              "nkept equal", np.array_equal(ra.nkept, rs.nkept),
              "kept", list(ra.nkept)[:8], "...",
              "trunc", any(b < 4*a for a, b in zip(kept[1:], kept[2:])),
              flush=True)
        for nm, dres, dc in res:
            print("   %s resolvent %.3g curve %.3g" % (nm, dres, dc))
        print("   total %.3g / %.3g sum_rule %.6g trace-1 %.3g; t ab %.2f s "
              "su2 %.2f s" % (rs.total - ra.total, rs.total - rs.sum_rule,
                              rs.sum_rule, rs.trace - 1.0, t1 - t0, t2 - t1),
              flush=True)
