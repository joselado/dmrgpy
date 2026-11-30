"""Phase 4 gate on ED vectors: block_davidson_pairs on the non-reciprocal
chain (tol 1e-8) and on the Hatano-Nelson chain with open ends at
t_r/t_l = 0.05 (tol 1e-6), 10 sites, four levels, three seeds."""
import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../src"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../tests"))
import warnings
import numpy as np, scipy.linalg as dlg
from dmrgpy.algebra import algebra, blockdavidson as bd
from test_block_davidson import nonreciprocal_chain, hatano_nelson, dense

for name, fn, tol in [("non-reciprocal", nonreciprocal_chain, 1e-8),
                      ("Hatano-Nelson 0.05", hatano_nelson, 1e-6)]:
    ch, h = fn()
    A = dense(ch, h)
    w, VL, VR = dlg.eig(A, left=True, right=True)
    o = algebra.eigen_order(w)
    kex = np.array([np.linalg.norm(VL[:, k]) * np.linalg.norm(VR[:, k])
                    / abs(np.vdot(VL[:, k], VR[:, k])) for k in range(len(w))])
    rscale, e_id = bd._scale(h)
    print("==", name, "tol", tol)
    print("lowest levels", np.round(w[o[:6]], 8))
    for seed in range(3):
        t0 = time.time()
        with warnings.catch_warnings(record=True) as ws:
            warnings.simplefilter("always")
            es, R, L, info = bd.block_davidson_pairs(ch, h, 4, mps=False,
                    tol=tol, seed=seed)
        dt = time.time() - t0
        sc = rscale + np.abs(es - e_id)
        left = list(o[:len(es) + 2])
        print(" seed", seed, "pairs", len(es), "time %.1f s" % dt,
              "products", info["right_info"]["nmv"], "+",
              info["left_info"]["nmv"], "warnings", [str(x.message)[:80] for x in ws])
        dev = 0.
        for rights, lefts in info["groups"]:
            Bg = info["biorthogonality"][np.ix_(rights, rights)]
            dev = max(dev, np.abs(Bg - np.eye(len(rights))).max())
        print("  groups", [g[0] for g in info["groups"]], "max |L'^dag R - 1| in groups %.1e" % dev)
        for i, e in enumerate(es):
            d = np.abs(w[left] - e)
            k = left[int(np.argmin(d))]
            d_bi = abs(w[k] - e)
            d_one = abs(w[k] - info["one_sided"][i])
            print("  E %s  cert %.1e (r %.1e l %.1e)  kappa %.3g exact %.3g  "
                  "kappa*r(abs) %.1e  dist bi %.1e one-sided %.1e"
                  % (np.round(e, 8), info["residuals"][i],
                     info["right_residuals"][i], info["left_residuals"][i],
                     info["kappa"][i], kex[k], info["kappa_r"][i] * sc[i],
                     d_bi, d_one))
