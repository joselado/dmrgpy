"""Where the time of the exact-shell NRG goes, shell by shell, at T = 0:
the build of the blocks, their eigh, _carry and _site_f (the forward pass
of common.forward), and the whole spectral_poles (lean store) for the
total. Dumps the inputs of a few shells for timing.py.

usage: python profile_shells.py MODEL KEEP [n=40] [dump=3,15,30] [total=1]
"""

import json
import os
import pickle
import sys
import time

import numpy as np

import common

opt = dict(n="40", dump="3,15,30", total="1")
model, keep = sys.argv[1], int(sys.argv[2])
for a in sys.argv[3:]:
    k, v = a.split("=")
    opt[k] = v
n = int(opt["n"])
dump = [int(x) for x in opt["dump"].split(",") if x]
out = os.path.join(common.HERE, "data")
os.makedirs(out, exist_ok=True)

start, Gamma = common.start_shell(model)
st, eps, hops = common.chain(start, Gamma, n=n)


def save(nn, data):
    f = os.path.join(out, "shell_%s_k%d_n%d.pkl" % (model, keep, nn))
    with open(f, "wb") as fh:
        pickle.dump(data, fh, protocol=4)


t0 = time.time()
rows = common.forward(st, eps, hops, keep, dump=dump, on_shell=save)
tf = time.time() - t0
tot = {k: float(sum(r[k] for r in rows))
       for k in ("build", "eigh", "carry", "site_f")}
for r in rows:
    print(json.dumps(dict((k, v) for k, v in r.items()
                          if k not in ("dims", "nk"))), flush=True)
summary = dict(model=model, keep=keep, n=n, forward_time=tf, **tot)
if opt["total"] == "1":
    t0 = time.time()
    res = common.nrg.spectral_poles(st, eps, hops, keep=keep, T=0.0,
                                    keep0=None, flip=True)
    summary["spectral_poles_time"] = time.time() - t0
    summary["stored_gb"] = res.stored_bytes/1e9
import resource
summary["maxrss_gb"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6
print(json.dumps(summary), flush=True)
with open(os.path.join(out, "profile_%s_k%d.json" % (model, keep)), "w") as fh:
    json.dump(dict(summary=summary, rows=[
        dict(r, dims={str(k): v for k, v in r["dims"].items()},
             nk={str(k): v for k, v in r["nk"].items()}) for r in rows]), fh)
