"""At T > 0 the discarded states of a shell carry density-matrix weight
and the discarded-discarded pairs carry poles, which need the discarded
eigenvectors. This prints, per shell, the scale omega_n over T and the
weight of the full density matrix on its discarded states
(discarded_weight of spectral_poles), at the T of ladder.py.

usage: python thermal.py MODEL KEEP [T=4e-4]
"""

import json
import sys

import numpy as np

import common

opt = dict(T="4e-4")
model, keep = sys.argv[1], int(sys.argv[2])
for a in sys.argv[3:]:
    k, v = a.split("=")
    opt[k] = v
T = float(opt["T"])
start, Gamma = common.start_shell(model)
st, eps, hops = common.chain(start, Gamma, n=40)
r = common.nrg.spectral_poles(st, eps, hops, keep=keep, T=T, keep0=None,
                              flip=True, stop_omega=T/100.0)
wD = np.asarray(r.discarded_weight)
om = np.asarray(r.omega_n)
rows = [dict(n=i, omega_over_T=float(om[i]/T), wD=float(wD[i]))
        for i in range(len(wD))]
for x in rows:
    print(json.dumps(x))
big = [x["n"] for x in rows if x["wD"] > 1e-8]
print(json.dumps(dict(model=model, keep=keep, T=T, nshells=len(wD),
                      shells_above_1e8=len(big),
                      first_above_1e8=(big[0] if big else None),
                      omega_over_T_there=(rows[big[0]]["omega_over_T"]
                                          if big else None))))
