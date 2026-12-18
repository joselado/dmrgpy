"""The timing of section 9 of the README: one twist of the shared-bath
free dimer (U = 0, constant F of 3D at k_F R = 1.5, zp mesh, 20 pairs at
Lambda = 4, Gamma = 0.05, D = 1, z = 0), on one route per process.

usage (from the root of the repository, BLAS on one thread):
    python bench_shared.py run ROUTE KEEP STEP T   ROUTE abelian or su2
    python bench_shared.py compare A.npz B.npz

run saves the binned poles to bench_ROUTE_KEEP_STEP_T.npz and prints the
time and the peak resident memory of the process; compare prints the
largest difference of the curves of two such files (b = 0.3, above the
floor at T = 0) in units of the peak of the first."""
import os
import resource
import sys
import time
import warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tests"))
import numpy as np
warnings.simplefilter("ignore")
from dmrgpy import nrgspectral, sharedbath
from test_impurity_cluster_nrg import cluster_h, modes


def run(route, keep, step, T):
    model = dict(e=[0.02, -0.03], hop={(0, 1): 0.1}, U=[0.0, 0.0])
    c = modes(4)
    H = cluster_h(c[0::2], c[1::2], **model)
    E, F2, ops = nrgspectral.dense_cluster_blocks(
        H, c[0::2], c[1::2], v=0, v2=1, tips={"o0": 0, "o1": 1})
    st = nrgspectral.fermion_impurity_shell(E, F2, ops)
    F = sharedbath.nonlocal_ratio(1.5, 3)
    t0 = time.time()
    r = sharedbath.shared_bath_poles(st, 0.05, F, n=20, D=1.0, mesh="zp",
                                     Lambda=4.0, keep=keep, z=0.0, step=step,
                                     T=T, su2=(route == "su2"))
    dt = time.time() - t0
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6
    assert r.su2 == (route == "su2")
    out = dict(omega_n=r.omega_n, nkept=r.nkept, T=T)
    for name, (om, wt) in r.by_operator.items():
        out[name + "_w"], out[name + "_W"] = om, wt
    np.savez("bench_%s_%d_%s_%g.npz" % (route, keep, step, T), **out)
    print("%s keep=%d step=%s T=%g: %.1f s, peak %.2f GB, stored %.2f GB, "
          "shells %d, nkept last %d, total-sum_rule %.2g"
          % (route, keep, step, T, dt, peak, r.stored_bytes/1e9, r.nshells,
             r.nkept[-1], r.total - r.sum_rule), flush=True)


def compare(fa, fb):
    a, b = np.load(fa), np.load(fb)
    T = float(a["T"])
    es = np.concatenate([-np.logspace(0, -6, 80), np.logspace(-6, 0, 80)])
    floor = nrgspectral.FLOOR*a["omega_n"][-1]
    sel = np.abs(es) > floor if T == 0.0 else np.ones(len(es), bool)
    print("nkept equal", np.array_equal(a["nkept"], b["nkept"]))
    for name in ("o0_up", "o1_up"):
        kw = dict(T=T, omega_N=a["omega_n"][-1], b=0.3, tip_fermi=False)
        ca = nrgspectral.curve(es, a[name + "_w"], a[name + "_W"], **kw)
        cb = nrgspectral.curve(es, b[name + "_w"], b[name + "_W"], **kw)
        top = np.max(np.abs(ca[sel]))
        print("%s curve %.3g of the peak, weights %.3g" % (
            name, np.max(np.abs(ca - cb)[sel])/top,
            np.max(np.abs(a[name + "_W"] - b[name + "_W"]))
            if len(a[name + "_W"]) == len(b[name + "_W"]) else np.nan))


if __name__ == "__main__":
    if sys.argv[1] == "run":
        run(sys.argv[2], int(sys.argv[3]), sys.argv[4], float(sys.argv[5]))
    else:
        compare(sys.argv[2], sys.argv[3])
