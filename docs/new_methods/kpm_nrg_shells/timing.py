"""Timings of part (a) and of the apply of part (b) on the blocks of a
dumped shell (profile_shells.py), on one core: per block eigh, eigvalsh,
the subset eigh of the kept states, the full and the kept-only _carry,
d x d and d x k products, the structured and the dense apply of a block
of r vectors; on the largest blocks SP2 and ChFSI to the kept states.
Writes data/timing_MODEL_kKEEP_nN.json.

usage: python timing.py MODEL KEEP N [big=3] [degrees=8,16] [tol=1e-10]
"""

import json
import os
import pickle
import sys
import time

import numpy as np

import blocks as bl
import common
from common import nrg

opt = dict(big="3", degrees="8,16", tol="1e-10", guard="0.1")
model, keep, nshell = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
for a in sys.argv[4:]:
    k, v = a.split("=")
    opt[k] = v
degrees = [int(x) for x in opt["degrees"].split(",")]
tol = float(opt["tol"])
f = os.path.join(common.HERE, "data", "shell_%s_k%d_n%d.pkl"
                 % (model, keep, nshell))
with open(f, "rb") as fh:
    data = pickle.load(fh)


def emit(row):
    print(json.dumps(row), flush=True)


blk = bl.one_channel_blocks(data)
rows, U = bl.time_blocks(blk, emit)

# the shell energies against the dump (flip average and shift aside)
allE = np.concatenate([np.linalg.eigvalsh(H) for S, H, nk in blk.values()])
e0 = np.min(allE)
mism = max(float(np.max(np.abs(np.linalg.eigvalsh(H) - e0 - data["e"][lab])))
           for lab, (S, H, nk) in blk.items())
emit(dict(stage="check", energy_mismatch=mism))

# _carry with every eigenvector and with the kept ones only
nk = data["nk"]
UK = {lab: np.ascontiguousarray(V[:, :nk.get(lab, 0)]) for lab, V in U.items()}
car = {}
for name, kept in data["ops"].items():
    shift = data["shift"][name]
    car["full"], _ = bl.best(lambda: nrg._carry(kept, None, data["comps"], U,
                                                shift), 2)
    car["kept"], _ = bl.best(lambda: nrg._carry(kept, None, data["comps"], UK,
                                                shift), 2)
    car["t0"], low = bl.best(lambda: bl.carry_t0(kept, data["comps"], U, nk,
                                               shift), 2)
    full = nrg._carry(kept, None, data["comps"], U, shift)
    car["t0_err"] = max(
        max(float(np.max(np.abs(full[key][:nk.get(key[0], 0)] - A), initial=0)),
            float(np.max(np.abs(full[key][nk.get(key[0], 0):, :nk.get(key[1], 0)]
                                - Bm), initial=0)))
        for key, (A, Bm) in low.items())
emit(dict(stage="carry", **car))

solv = bl.time_solvers(blk, int(opt["big"]), degrees, tol,
                       float(opt["guard"]), emit)

out = os.path.join(common.HERE, "data", "timing_%s_k%d_n%d.json"
                   % (model, keep, nshell))
with open(out, "w") as fh:
    json.dump(dict(rows=rows, carry=car, solvers=solv, mismatch=mism), fh)
