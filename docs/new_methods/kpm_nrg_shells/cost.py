"""The cost of the KPM of part (b) against the exact work it replaces,
from the measured timings (timing.py and step16.py: the structured
apply to 1 and to 32 vectors per block, the carry variants, the stages
of the tridiagonal route) and the ranks of R^n per label at rcut
(accuracy.py at keep 3000).

Per block b the recursion runs on the electron vectors of label b - s
and the hole vectors of label b + s (s = (1, 1), the up tip), batched
together. One Chebyshev step costs one structured apply to those r
vectors, its time linear in r between the measured 1 and 32 vectors,
plus the overlaps with X|k> of the other label, a k x d matrix on r
vectors, costed as the apply scaled by k d / nnz (both are products
of a matrix with a few vectors).

Two exact rivals:
- after a full eigh: the discarded part of the T = 0 carry,
  carry_t0 - carry_kept;
- after the kept-only tridiagonal route (dsytrd, dstevd, Q Z_K): the
  overlaps Z_D^T (Q^T V), tri_back_V + tri_overlap.
With the KPM, (a) is the kept-only tridiagonal route, so the KPM is
measured against the second rival, and the eigh against the kept-only
route.

The synthetic two-channel step has no density matrix, so its ranks are
borrowed: the total rank of a one-channel shell at keep 3000 (54 and
92, shells 30 and 3), spread over the labels of the step in proportion
to their kept states.

usage: python cost.py [shells=3,15,30] [rcut=1e-06] [Ms=64,128,256]
"""

import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
opt = dict(shells="3,15,30", rcut="1e-06", Ms="64,128,256", keep="3000",
           steps="750,1500", borrow="54,92")
for a in sys.argv[1:]:
    k, v = a.split("=")
    opt[k] = v
keep = int(opt["keep"])
Ms = [int(x) for x in opt["Ms"].split(",")]
SHIFT = (1, 1)


def load(name):
    with open(os.path.join(HERE, "data", name)) as fh:
        return json.load(fh)


def apply_time(r, row, scale=1.0):
    """One structured apply to r vectors, linear in r between the
    measured 1 and 32 vectors, in batches of 32 above."""
    t1, t32 = row["struct1"], row["struct32"]
    t = t1 + (r - 1)*(t32 - t1)/31.0 if r <= 32 else r*t32/32.0
    return scale*t


def kpm_step(rows, ranks):
    """(time of one Chebyshev step over every block, number of vectors,
    the same time with the optimistic per-vector cost of 32 vectors)"""
    step = 0.0
    opti = 0.0
    nvec = 0
    for lab, row in rows.items():
        d = row["d"]
        nnz = row["nnz_over_d2"]*d*d
        parts = []
        for other in ((lab[0] - SHIFT[0], lab[1] - SHIFT[1]),
                      (lab[0] + SHIFT[0], lab[1] + SHIFT[1])):
            rv = ranks.get(other, 0)
            k = rows[other]["nk"] if other in rows else 0
            if rv > 0 and k > 0:
                parts.append((rv, k))
        r = sum(p[0] for p in parts)
        if r == 0:
            continue
        nvec += r
        step += apply_time(r, row)
        opti += r*row["struct32"]/32.0
        for rv, k in parts:
            step += apply_time(rv, row, k*d/nnz)
            opti += rv*row["struct32"]/32.0*k*d/nnz
    return step, nvec, opti


def tri_parts(rows):
    keys = ("tri_sytrd", "tri_stedc", "tri_back_kept", "tri_back_V",
            "tri_overlap")
    if not all(k in r for r in rows.values() for k in keys):
        return None
    s = {k: sum(r[k] for r in rows.values()) for k in keys}
    return dict(kept_only=s["tri_sytrd"] + s["tri_stedc"]
                + s["tri_back_kept"],
                overlaps=s["tri_back_V"] + s["tri_overlap"])


out = dict(shells={}, steps={})
acc = load("accuracy_hub_k%d.json" % keep)
for n in [int(x) for x in opt["shells"].split(",")]:
    tim = load("timing_hub_k%d_n%d.json" % (keep, n))
    ranks = {tuple(int(x) for x in k.split(",")): v for k, v in
             acc["diag"][str(n)]["ranks_per_label"][opt["rcut"]].items()}
    rows = {tuple(r["label"]): r for r in tim["rows"]}
    step, nvec, opti = kpm_step(rows, ranks)
    car = tim["carry"]
    row = dict(n=n, eigh=sum(r["eigh"] for r in rows.values()),
               carry_full=car["full"], carry_t0=car.get("t0"),
               carry_kept=car["kept"],
               discarded_carry=car["t0"] - car["kept"],
               tri=tri_parts(rows), vectors=nvec,
               rank=int(sum(ranks.values())), kpm_step=step,
               kpm={M: M*step for M in Ms},
               kpm_optimistic={M: M*opti for M in Ms})
    out["shells"][n] = row
    print(json.dumps(row), flush=True)

borrow = [int(x) for x in opt["borrow"].split(",")]
for K in [int(x) for x in opt["steps"].split(",")]:
    tim = load("step16_hub_n15_K%d.json" % K)
    rows = {tuple(r["label"]): r for r in tim["rows"]}
    nk = {lab: r["nk"] for lab, r in rows.items() if r["nk"] > 0}
    tot = float(sum(nk.values()))
    for R in borrow:
        ranks = {lab: int(round(R*v/tot)) for lab, v in nk.items()}
        step, nvec, opti = kpm_step(rows, ranks)
        row = dict(K=K, borrowed_rank=R, rank=int(sum(ranks.values())),
                   vectors=nvec, eigh=sum(r["eigh"] for r in rows.values()),
                   tri=tri_parts(rows), kpm_step=step,
                   kpm={M: M*step for M in Ms},
                   kpm_optimistic={M: M*opti for M in Ms})
        out["steps"]["%d_%d" % (K, R)] = row
        print(json.dumps(row), flush=True)

with open(os.path.join(HERE, "data", "cost_hub_k%d.json" % keep), "w") as fh:
    json.dump(out, fh)
