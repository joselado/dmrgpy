"""Phase 4 gate on "python" MPS: block_davidson_pairs on the non-reciprocal
chain, 10 sites, the two lowest levels, three seeds, at the maxm and the
cutoff of the command line (python phase4_gate_mps.py 64 1e-12)."""
import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../src"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../tests"))
import warnings
import numpy as np, scipy.linalg as dlg
from dmrgpy.algebra import algebra, blockdavidson as bd
from test_block_davidson import nonreciprocal_chain, dense

maxm, cutoff = int(sys.argv[1]), float(sys.argv[2])
ed, h = nonreciprocal_chain(10)
A = dense(ed, h)
w, VL, VR = dlg.eig(A, left=True, right=True)
o = algebra.eigen_order(w)
kex = np.array([np.linalg.norm(VL[:, k]) * np.linalg.norm(VR[:, k])
                / abs(np.vdot(VL[:, k], VR[:, k])) for k in range(len(w))])
rscale, e_id = bd._scale(h)
print("maxm", maxm, "cutoff", cutoff, "lowest", np.round(w[o[:4]], 8))
for seed in range(3):
    ch, h = nonreciprocal_chain(10)
    ch.setup_python()
    ch.maxm, ch.cutoff = maxm, cutoff
    ch.set_hamiltonian(h)
    t0 = time.time()
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        es, R, L, info = bd.block_davidson_pairs(ch, h, 2, mps=True, seed=seed)
    dt = time.time() - t0
    B = info["biorthogonality"]
    dev = max(np.abs(B[np.ix_(ri, ri)] - np.eye(len(ri))).max()
              for ri, li in info["groups"])
    print(" seed", seed, "pairs", len(es), "time %.0f s" % dt, "products",
          info["right_info"]["nmv"], "+", info["left_info"]["nmv"],
          "groups", [g[0] for g in info["groups"]],
          "max |L'^dag R - 1| in groups %.1e" % dev,
          "warnings", [str(x.message)[:100] for x in ws])
    left = list(o[:6])
    for i, e in enumerate(es):
        k = left[int(np.argmin(np.abs(w[left] - e)))]
        sc = rscale + abs(e - e_id)
        print("  E %s cert %.1e (r %.1e l %.1e) kappa %.4g exact %.4g "
              "dist bi %.1e (%.1f cert) one-sided %.1e"
              % (np.round(e, 9), info["residuals"][i], info["right_residuals"][i],
                 info["left_residuals"][i], info["kappa"][i], kex[k],
                 abs(w[k] - e), abs(w[k] - e) / (info["residuals"][i] * sc),
                 abs(w[k] - info["one_sided"][i])))
