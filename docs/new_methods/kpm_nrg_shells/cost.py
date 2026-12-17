"""The cost of the KPM of part (b) on a shell at keep 3000 against the
eigh and the _carry of the same shell, from the measured timings
(timing.py: the structured apply of 32 vectors and a d x d product per
block, the carry variants) and the ranks of R^n per label at rcut
(accuracy.py at keep 3000 on the same shells).

Per block b the recursion runs on r(b - s) electron vectors and
r(b + s) hole vectors (s the shift of the operator, (1, 1) for the up
tip), and each step costs one structured apply per vector plus the
overlaps with the kept states of the other label, 2 d k flops per
vector at the gemm rate of the block.

usage: python cost.py [shells=3,15,30] [rcut=1e-06] [Ms=64,128,256]
"""

import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
opt = dict(shells="3,15,30", rcut="1e-06", Ms="64,128,256", keep="3000")
for a in sys.argv[1:]:
    k, v = a.split("=")
    opt[k] = v
keep = int(opt["keep"])
Ms = [int(x) for x in opt["Ms"].split(",")]
acc = json.load(open(os.path.join(HERE, "data", "accuracy_hub_k%d.json"
                                  % keep)))
shift = (1, 1)
out = {}
for n in [int(x) for x in opt["shells"].split(",")]:
    tim = json.load(open(os.path.join(HERE, "data", "timing_hub_k%d_n%d.json"
                                      % (keep, n))))
    ranks = {tuple(int(x) for x in k.split(",")): v for k, v in
             acc["diag"][str(n)]["ranks_per_label"][opt["rcut"]].items()}
    rows = {tuple(r["label"]): r for r in tim["rows"]}
    kpm_step = 0.0 # one Chebyshev step of every recursion of the shell
    apply_only = 0.0
    nvec = 0
    for lab, r in rows.items():
        d = r["d"]
        rate = 2.0*d**3/r["gemm_dd"]
        per_vec = r["struct32"]/32.0
        for other in ((lab[0] - shift[0], lab[1] - shift[1]),
                      (lab[0] + shift[0], lab[1] + shift[1])):
            rv = ranks.get(other, 0)
            k = rows[other]["nk"] if other in rows else 0
            if rv == 0 or k == 0:
                continue
            nvec += rv
            apply_only += rv*per_vec
            kpm_step += rv*(per_vec + 2.0*d*k/rate)
    eigh = sum(r["eigh"] for r in rows.values())
    vals = sum(r["eigvalsh"] for r in rows.values())
    car = tim["carry"]
    row = dict(n=n, eigh=eigh, eigvalsh=vals, carry_full=car["full"],
               carry_t0=car.get("t0"), carry_kept=car["kept"],
               vectors=nvec, rank=int(sum(ranks.values())),
               kpm_step=kpm_step, apply_step=apply_only,
               kpm={M: M*kpm_step for M in Ms})
    out[n] = row
    print(json.dumps(row), flush=True)
with open(os.path.join(HERE, "data", "cost_hub_k%d.json" % keep), "w") as fh:
    json.dump(out, fh)
