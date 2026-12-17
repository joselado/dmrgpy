"""A synthetic step of a two-channel NRG: the kept states of a real shell
(a dump of profile_shells.py, cut to its lowest K states) times two
spinful sites A and B, 16 local states, with the hoppings
t (f^dag_1 c_A + h.c.) + t (f^dag_2 c_B + h.c.). f_1 is the f of the
dumped shell, f_2 the same operator rotated by a random orthogonal
matrix in every (Q, 2Sz) block of the kept states, which keeps its
quantum numbers. K of the 16 K states are kept (1/16). The blocks are
timed as in timing.py, and the scale of the spectrum is recorded
(E_max over E_cut), which sets the number of moments of part (b).

usage: python step16.py MODEL KEEP N K [big=2] [degrees=8,16] [tol=1e-10]
"""

import json
import os
import pickle
import sys

import numpy as np

import blocks as bl
import common
from common import nrg

opt = dict(big="2", degrees="8,16", tol="1e-10", guard="0.1", seed="0")
model, keep, nshell, K = (sys.argv[1], int(sys.argv[2]), int(sys.argv[3]),
                          int(sys.argv[4]))
for a in sys.argv[5:]:
    k, v = a.split("=")
    opt[k] = v
with open(os.path.join(common.HERE, "data", "shell_%s_k%d_n%d.pkl"
                       % (model, keep, nshell)), "rb") as fh:
    data = pickle.load(fh)


def emit(row):
    print(json.dumps(row), flush=True)


# the kept states of the dumped shell n-1, cut to the lowest K
kE = data["kE"]
nk_old = nrg._truncate(kE, K, 1.0)
E = {lab: e[:nk_old[lab]] for lab, e in kE.items() if nk_old[lab] > 0}
F1 = {s: {key: M[:nk_old[key[0]], :nk_old[key[1]]]
          for key, M in data["kF"][s].items()
          if key[0] in E and key[1] in E}
      for s in (1, -1)}
rng = np.random.default_rng(int(opt["seed"]))
O = {}
for lab, e in E.items():
    q, _ = np.linalg.qr(rng.standard_normal((len(e), len(e))))
    O[lab] = q
F2 = {s: {key: O[key[0]] @ M @ O[key[1]].T for key, M in F1[s].items()}
      for s in (1, -1)}
t = float(data["tk"])

# two spinful sites: a = 4 aA + aB, aX in |0>, |up>, |dn>, |updn>
n1 = np.array([0, 1, 1, 2])
s1 = np.array([0, 1, -1, 0])
c1 = {1: np.zeros((4, 4)), -1: np.zeros((4, 4))}
c1[1][0, 1] = c1[1][2, 3] = 1.0
c1[-1][0, 2] = 1.0
c1[-1][1, 3] = -1.0
P1 = np.diag((-1.0)**n1)
cA = {s: np.kron(c1[s], np.eye(4)) for s in (1, -1)}
cB = {s: np.kron(P1, c1[s]) for s in (1, -1)}
nloc = (n1[:, None] + n1[None, :]).ravel()
sloc = (s1[:, None] + s1[None, :]).ravel()

comps = {}
for lab in sorted(E):
    for a in range(16):
        new = (lab[0] + int(nloc[a]), lab[1] + int(sloc[a]))
        comps.setdefault(new, []).append([lab, a])
for new, cl in comps.items():
    off = 0
    for c in cl:
        c += [off, len(E[c[0]])]
        off += len(E[c[0]])

blk = {}
for new, cl in comps.items():
    d = sum(c[3] for c in cl)
    diag = np.zeros(d)
    where = {}
    for lab, a, o, k in cl:
        diag[o:o+k] = E[lab]
        where[(lab, a)] = (o, k)
    hops = []
    for F, cX in ((F1, cA), (F2, cB)):
        for s in (1, -1):
            nz = np.argwhere(cX[s] != 0.0)
            for a1, a2 in nz: # <a1|c_s|a2>, a1 has one electron less
                cv = cX[s][a1, a2]
                for lab2, a, o2, k2 in cl:
                    if a != a2:
                        continue
                    lab1 = (lab2[0] + 1, lab2[1] + s)
                    if (lab1, a1) not in where or (lab2, lab1) not in F[s]:
                        continue
                    o1, k1 = where[(lab1, a1)]
                    sign = -1.0 if lab2[0] % 2 else 1.0
                    hops.append((o1, k1, o2, k2, np.ascontiguousarray(
                        t*cv*sign*F[s][(lab2, lab1)].T)))
    S = bl.Structured(diag, hops)
    blk[new] = [S, S.dense(), 0]

# the kept states of the step: the lowest K of all
eall = {lab: np.linalg.eigvalsh(v[1]) for lab, v in blk.items()}
e0 = min(float(e[0]) for e in eall.values())
erel = {lab: e - e0 for lab, e in eall.items()}
nk = nrg._truncate(erel, K, abs(t))
for lab in blk:
    blk[lab][2] = nk[lab]
ecut = max(float(e[nk[lab] - 1]) for lab, e in erel.items() if nk[lab] > 0)
emax = max(float(e[-1]) for e in erel.values())
dims = sorted((v[1].shape[0] for v in blk.values()), reverse=True)
emit(dict(stage="step", K=K, nstates=int(sum(dims)), nblocks=len(dims),
          dmax=dims[0], dims=dims[:8], t=t, ecut_over_t=ecut/abs(t),
          emax_over_t=emax/abs(t), emax_over_ecut=emax/ecut,
          kept=int(sum(nk.values()))))
blk = {lab: tuple(v) for lab, v in blk.items()}
rows, U = bl.time_blocks(blk, emit)
solv = bl.time_solvers(blk, int(opt["big"]),
                       [int(x) for x in opt["degrees"].split(",")],
                       float(opt["tol"]), float(opt["guard"]), emit)
with open(os.path.join(common.HERE, "data", "step16_%s_n%d_K%d.json"
                       % (model, nshell, K)), "w") as fh:
    json.dump(dict(rows=rows, solvers=solv, ecut=ecut, emax=emax, t=t,
                   dims=dims), fh)
