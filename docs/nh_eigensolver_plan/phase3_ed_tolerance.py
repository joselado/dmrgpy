# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 phase3_ed_tolerance.py
# Phase 3, first step: on ED vectors, the block Davidson solver at the tolerance of MPS
# (1e-6 of the scale) on the gate chains and on the Hatano-Nelson chain at t_r/t_l = 0.2
# and 0.05, where the levels are ill-conditioned. What is the distance of a returned value
# to the exact level, against the residual r? The gate of Phase 3 reads distance < 50 r.
import sys, time, warnings
import numpy as np, scipy.linalg as dlg
from dmrgpy.algebra import algebra, blockdavidson
from proto_models import pt, asym, mat
from phase2_below_spectrum_models import hn

# The open Hatano-Nelson chain is similar to the Hermitian chain with hopping sqrt(t_r t_l),
# whose spectrum is the exact reference: at t_r/t_l = 0.05 dense eig is off by up to 1.4e-2
# (phase2_pseudospectrum.out), so the distances of that chain are taken against it.
import numpy as np
cases = [("pt", lambda: pt(10), None), ("asym", lambda: asym(10), None),
         ("hn tr=0.2", lambda: hn(10, 0.2), lambda: hn(10, np.sqrt(0.2), np.sqrt(0.2))),
         ("hn tr=0.05", lambda: hn(10, 0.05), lambda: hn(10, np.sqrt(0.05), np.sqrt(0.05)))]
for name, mk, herm in cases:
    ch, h = mk(); hm = mat(ch).toarray()
    w, vl, vr = dlg.eig(hm, left=True, right=True)
    o = algebra.eigen_order(w); wo = w[o]
    if herm is not None:
        exact = np.linalg.eigvalsh(mat(herm()[0]).toarray())
        print("   %s: max distance of dense eig to the exact spectrum %.1e" % (
              name, max(np.min(abs(exact - x)) for x in w)))
        w = exact.astype(complex)
    kap = [1/abs(np.vdot(vl[:, k], vr[:, k])) * np.linalg.norm(vl[:, k]) * np.linalg.norm(vr[:, k]) for k in o[:4]]
    rscale, e_id = blockdavidson._scale(h)
    print("== %s: lowest 4 %s, kappa %s, scale c=%.2f" % (name, np.round(wo[:4], 5),
          ["%.0e" % k for k in kap], rscale))
    for seed in range(3):
        t0 = time.time()
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            th, X, res, info = blockdavidson.block_davidson(ch, h, 4, mode="ED", seed=seed, tol=1e-6)
        out = []
        for t, r in zip(th, res):
            d = np.min(abs(w - t)); ra = r * (rscale + abs(t - e_id))
            out.append("%+.5f r=%.0e d=%.0e d/r=%.0f" % (t.real, ra, d, d / ra))
        print("  seed %d: products %d, %d warnings, %.0fs | %s" % (seed, info["nmv"], len(wl),
              time.time() - t0, "; ".join(out)))
        sys.stdout.flush()
