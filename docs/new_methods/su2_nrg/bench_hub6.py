"""Time the exact-shell NRG on the six-orbital hub cluster of
../impurity_cluster_nrg/ladder.py ("ladder.py exact 6 hub keeps=K
tips=1"): the abelian route of nrgspectral against the multiplet route of
nrgsu2, one route and one keep per process, so that the peak memory is
that of one run.

usage:
    python bench_hub6.py ROUTE KEEP [T]     ROUTE abelian or su2
    python bench_hub6.py compare A.npz B.npz

Each run prints one JSON line (time, eigh time and sum d^3 over the
blocks of every shell, peak resident memory, kept states) and writes
hub6_<route>_k<KEEP>_T<T>.npz with the binned poles and the curve of each
tip on the grid ES of ladder.py, broadened as there (b = 0.5). compare
prints the largest difference of the two curves of each tip in units of
its peak, and that of the total weights. Run it with BLAS on one thread
(MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1)."""

import numpy as np

import json
import os
import resource
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "src"))
sys.path.insert(0, os.path.join(HERE, "..", "impurity_cluster_nrg"))

import ladder # noqa: E402
from dmrgpy import nrgspectral, nrgsu2 # noqa: E402


def build(model, tips):
    """ladder.build_cluster with the total S^+ between the eigenstates."""
    ns = len(model["e"])
    c = ladder.sparse_modes(2*ns)
    cu, cd = c[0::2], c[1::2]
    nu = [x.T @ x for x in cu]
    nd = [x.T @ x for x in cd]
    dim = 4**ns
    import scipy.sparse as sp
    H = sp.csr_matrix((dim, dim))
    for i in range(ns):
        H = H + model["e"][i]*(nu[i] + nd[i]) + model["U"][i]*(nu[i] @ nd[i])
    for (i, j), t in model["hop"].items():
        for cc in (cu, cd):
            h = cc[i].T @ cc[j]
            H = H + t*(h + h.T)
    H = H.tocsr()
    Ne = np.rint(sum(x.diagonal() for x in nu)
                 + sum(x.diagonal() for x in nd)).astype(int)
    s2 = np.rint(sum(x.diagonal() for x in nu)
                 - sum(x.diagonal() for x in nd)).astype(int)
    labs = sorted(set(zip(Ne.tolist(), s2.tolist())))
    idx = {lab: np.where((Ne == lab[0]) & (s2 == lab[1]))[0] for lab in labs}
    E, V = {}, {}
    for lab, ix in idx.items():
        E[lab], V[lab] = np.linalg.eigh(H[ix][:, ix].toarray())
    E0 = {}
    for (n, _), x in E.items():
        E0[n] = min(E0.get(n, np.inf), float(x[0]))
    no = ladder.electrons(ns)
    mu = 0.5*(E0[no + 1] - E0[no - 1])

    def blocks(A, shift):
        out = {}
        for lab in labs:
            other = (lab[0] + shift[0], lab[1] + shift[1])
            if other in idx:
                M = A[idx[other]][:, idx[lab]].toarray()
                if np.any(M):
                    out[(lab, other)] = V[other].T @ M @ V[lab]
        return out

    def lowering(A, s): # {(lower, upper): <lower|A|upper>}
        return {(lo, up): M for (up, lo), M in blocks(A, (-1, -s)).items()}

    F = {1: lowering(cu[0], 1), -1: lowering(cd[0], -1)}
    ops = {}
    for name, k in tips.items():
        ops[name + "_up"] = (1, F[1] if k == 0 else lowering(cu[k], 1), 1.0)
    Sp = blocks(sum(cu[i].T @ cd[i] for i in range(ns)), (0, 2))
    return E, F, ops, Sp, mu


class EighTimer(object):
    """np.linalg.eigh with its time and sum d^3 counted."""

    def __init__(self):
        self.real = np.linalg.eigh
        self.time, self.d3, self.dmax, self.calls = 0.0, 0.0, 0, 0

    def __call__(self, a, *args, **kw):
        t0 = time.perf_counter()
        out = self.real(a, *args, **kw)
        self.time += time.perf_counter() - t0
        d = a.shape[0]
        self.d3 += float(d)**3
        self.dmax = max(self.dmax, d)
        self.calls += 1
        return out


def run(route, keep, T):
    ns, kind = 6, "hub"
    seed, Gamma = ladder.MODELS[kind]["seed"], ladder.MODELS[kind]["Gamma"]
    tips = ladder.tip_dict(ns, 1)
    model = ladder.synthetic(kind, ns, seed)
    t0 = time.time()
    E, F, ops, Sp, mu = build(model, tips)
    t_build = time.time() - t0
    kw = dict(n=ladder.NWILSON, Lambda=ladder.LAMBDA, D=ladder.D, z=0.0,
              mesh="zp", keep=keep, T=T, keep0=None)
    timer = EighTimer()
    t1 = time.time()
    if route == "abelian":
        start = nrgspectral.fermion_impurity_shell(E, F, ops, mu=mu)
        del E, F, ops, Sp
        t_conv = 0.0
        np.linalg.eigh = timer
        r = nrgspectral.impurity_poles(start, Gamma, flip=True, **kw)
    else:
        start = nrgsu2.multiplets(nrgsu2.fermion_impurity_shell(
            E, F, ops, Sp=Sp, mu=mu))
        del E, F, ops, Sp
        t_conv = time.time() - t1
        np.linalg.eigh = timer
        r = nrgsu2.impurity_poles(start, Gamma, **kw)
    dt = time.time() - t1
    np.linalg.eigh = timer.real
    A = {k: nrgspectral.curve(ladder.ES, om, wt, T=T, b=ladder.B)
         for k, (om, wt) in r.by_operator.items()}
    row = dict(route=route, keep=keep, T=T, time=dt, convert_time=t_conv,
               build_time=t_build, eigh_time=timer.time, eigh_d3=timer.d3,
               eigh_dmax=timer.dmax, eigh_calls=timer.calls,
               maxrss_gb=resource.getrusage(
                   resource.RUSAGE_SELF).ru_maxrss/1e6,
               stored_gb=r.stored_bytes/1e9, nshells=int(r.nshells),
               nkept_max=int(np.max(r.nkept)), total=float(r.total),
               sum_rule=r.sum_rule, trace=float(r.trace))
    tag = "hub6_%s_k%d_T%g" % (route, keep, T)
    arrays = {}
    for k, (om, wt) in r.by_operator.items():
        arrays["om_" + k], arrays["w_" + k], arrays["A_" + k] = om, wt, A[k]
    np.savez(os.path.join(os.getcwd(), tag + ".npz"), es=ladder.ES,
             nkept=r.nkept, meta=np.array(json.dumps(row)), **arrays)
    print(json.dumps(row), flush=True)


def compare(fa, fb):
    a, b = np.load(fa), np.load(fb)
    out = {}
    for k in a.files:
        if k.startswith("A_"):
            x, y = a[k], b[k]
            out[k] = float(np.max(np.abs(x - y))/np.max(np.abs(x)))
        if k.startswith("w_"):
            out["total_" + k] = float(abs(np.sum(a[k]) - np.sum(b[k])))
    out["nkept_equal"] = bool(np.array_equal(a["nkept"], b["nkept"]))
    print(json.dumps(out))


if __name__ == "__main__":
    if sys.argv[1] == "compare":
        compare(sys.argv[2], sys.argv[3])
    else:
        run(sys.argv[1], int(sys.argv[2]),
            float(sys.argv[3]) if len(sys.argv) > 3 else 4e-4)
