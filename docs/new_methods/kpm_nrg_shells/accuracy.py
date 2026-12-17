"""The accuracy of the KPM of part (b) on real shells at T = 0.

For a few shells n of the chain, the curve of the exact poles of that
shell against the curve of its poles from M Chebyshev moments, with R^n
cut at rcut and a guard band of exact discarded states, both binned and
broadened as nrgspectral does (200 bins per decade, log-Gaussian b = 0.5,
omega0 = omega_N, floor 30 omega_N). Then the headline: every shell but
the last from moments, the last exact, against the whole exact curve.
Prints one JSON line per case and writes data/accuracy_MODEL_kKEEP.json.

usage: python accuracy.py MODEL KEEP [n=40] [shells=3,10,20,30,38]
                          [Ms=16,32,64,128,256,512] [rcuts=0,1e-10,1e-8,1e-6,1e-4]
                          [guards=0,8] [head=64,128,256]
"""

import json
import os
import sys
import time

import numpy as np

import common
from common import nrg

opt = dict(n="40", shells="3,10,20,30,38", Ms="16,32,64,128,256,512",
           rcuts="0,1e-10,1e-8,1e-6,1e-4", guards="0,8", head="64,128,256",
           kernels="none,jackson", bins="200", headkernel="jackson",
           hrcuts="0,1e-8,1e-6", hguards="0,8", tag="")
model, keep = sys.argv[1], int(sys.argv[2])
for a in sys.argv[3:]:
    k, v = a.split("=")
    opt[k] = v
n = int(opt["n"])
Ms = [int(x) for x in opt["Ms"].split(",")]
rcuts = [float(x) for x in opt["rcuts"].split(",")]
guards = [int(x) for x in opt["guards"].split(",")]
kernels = opt["kernels"].split(",")
heads = [int(x) for x in opt["head"].split(",") if x]
bins = int(opt["bins"])


def collector():
    return common.collector(omega_N, w_max, bins)

start, Gamma = common.start_shell(model)
st, eps, hops = common.chain(start, Gamma, n=n)
name = list(st.ops)[0]
t0 = time.time()
shells, RK, RN = common.lean_shells(st, eps, hops, keep)
N = len(shells) - 1
omega_N = shells[-1].omega
spread = max(float(max(np.max(e) for e in sh.e.values())) for sh in shells)
w_max = 2.0*spread + 1e-4*omega_N
out = dict(model=model, keep=keep, n=n, N=N, forward=time.time() - t0)


def emit(row):
    print(json.dumps(row), flush=True)


# the exact curve of every shell, and the whole curve
exact = {}
total = collector()
for m in range(N + 1):
    col = collector()
    common.shell_poles(shells, RK, RN, m, name, col)
    total.absorb(col, 1.0)
    exact[m] = col
A_tot = common.broadened(total, omega_N)
peak_tot = float(np.max(np.abs(A_tot)))
# validation: the sum of the shells is the curve of spectral_poles
ref = nrg.spectral_poles(st, eps, hops, keep=keep, T=0.0, keep0=None,
                         flip=True, bins_per_decade=bins)
A_ref = nrg.curve(common.ES, *ref.by_operator[name], T=0.0, omega_N=omega_N,
                  b=common.B)
out["check_sum_of_shells"] = float(np.max(np.abs(A_ref - A_tot))/peak_tot)
out["peak_total"] = peak_tot
emit(dict(stage="check", **out))

sel = [int(x) for x in opt["shells"].split(",") if int(x) < N
       and len(exact[int(x)].poles()[0])] # shells that discard states
diag = {}
for m in sel:
    sh = shells[m]
    # (i) the eigenvalues of R^n on the kept states
    p = np.sort(np.concatenate([np.linalg.eigvalsh(R) for R in RK[m].values()
                                if R.size]))[::-1]
    # (ii) where the weight of the shell sits
    col = collector()
    common.shell_poles(shells, RK, RN, m, name, col)
    om, wt = col.poles()
    a = np.abs(om)
    order = np.argsort(a)
    cw = np.cumsum(np.abs(wt[order]))/np.sum(np.abs(wt))
    q = {str(x): float(a[order][np.searchsorted(cw, x)]/sh.omega)
         for x in (0.01, 0.1, 0.5, 0.9, 0.99)}
    ecut = max(float(e[k - 1]) for lab, e in sh.e.items()
               for k in [sh.nk[lab]] if k > 0)
    # (iii) the gap at the cut per block, over the block spread
    gaps = []
    for lab, e in sh.e.items():
        k = sh.nk[lab]
        if 0 < k < len(e):
            gaps.append((e[k] - e[k - 1])/(e[-1] - e[0]))
    # (iv) the kept fraction of the largest blocks
    big = sorted(sh.e, key=lambda lab: -len(sh.e[lab]))[:5]
    A_n = common.broadened(col, omega_N)
    fine = common.collector(omega_N, w_max, 10*bins)
    common.shell_poles(shells, RK, RN, m, name, fine)
    A_f = common.broadened(fine, omega_N)
    diag[m] = dict(binning_err_shell=float(np.max(np.abs(A_f - A_n))
                                           /np.max(np.abs(A_n))),
                   n=m, omega=sh.omega, ecut_over_omega=ecut/sh.omega,
                   emax_over_omega=float(max(np.max(e) for e in sh.e.values()))
                   /sh.omega,
                   R_trace=float(np.sum(p)),
                   ranks_per_label={str(c): {
                       "%d,%d" % lab: int(np.sum(np.linalg.eigvalsh(R) > c))
                       for lab, R in RK[m].items() if R.size}
                       for c in (1e-8, 1e-6, 1e-4)},
                   R_above={str(c): int(np.sum(p > c))
                            for c in (1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12)},
                   nkept=int(sum(sh.nk.values())),
                   weight_quantiles_over_omega=q,
                   total_weight=float(np.sum(wt)),
                   min_gap_over_spread=float(min(gaps)) if gaps else None,
                   median_gap_over_spread=float(np.median(gaps)) if gaps else None,
                   big_blocks=[(len(sh.e[lab]), sh.nk[lab]) for lab in big],
                   shell_peak=float(np.max(np.abs(A_n))),
                   shell_peak_over_total=float(np.max(np.abs(A_n)))/peak_tot)
    emit(dict(stage="diag", **diag[m]))

# the per-shell scan
rows = []
for m in sel:
    A_ex = common.broadened(exact[m], omega_N)
    pk = float(np.max(np.abs(A_ex)))
    for kernel in kernels:
        for guard in guards:
            for rcut in rcuts:
                for M in Ms:
                    col = collector()
                    info = common.shell_kpm(shells, RK, m, name, M, col,
                                            rcut=rcut, kernel=kernel,
                                            guard=guard)
                    A = common.broadened(col, omega_N)
                    err = np.abs(A - A_ex)
                    i = int(np.argmax(err))
                    row = dict(stage="shell", n=m, M=M, rcut=rcut,
                               kernel=kernel, guard=guard,
                               rank=info["rank"], nkept=info["nkept"],
                               err_shell=float(err[i]/pk),
                               err_total=float(err[i]/peak_tot),
                               at_w_over_omega=float(common.ES[i]
                                                     /shells[m].omega))
                    rows.append(row)
                    emit(row)

# the headline: every shell but the last from moments
head = []
for M in heads:
    for rcut in [float(x) for x in opt["hrcuts"].split(",")]:
        for guard in [int(x) for x in opt["hguards"].split(",")]:
            col = collector()
            ranks = []
            for m in range(N):
                info = common.shell_kpm(shells, RK, m, name, M, col,
                                        rcut=rcut, kernel=opt["headkernel"],
                                        guard=guard)
                ranks.append(info["rank"])
            col.absorb(exact[N], 1.0)
            A = common.broadened(col, omega_N)
            err = np.abs(A - A_tot)
            i = int(np.argmax(err))
            row = dict(stage="headline", M=M, rcut=rcut, guard=guard,
                       err_total=float(err[i]/peak_tot),
                       at_w=float(common.ES[i]),
                       rms_total=float(np.sqrt(np.mean(err**2))/peak_tot),
                       bins=bins, mean_rank=float(np.mean(ranks[1:])),
                       max_rank=int(max(ranks)))
            head.append(row)
            emit(row)

out.update(diag=diag, rows=rows, head=head, time=time.time() - t0)
f = os.path.join(common.HERE, "data", "accuracy_%s_k%d%s.json"
                 % (model, keep, opt["tag"]))
os.makedirs(os.path.dirname(f), exist_ok=True)
with open(f, "w") as fh:
    json.dump(out, fh)
