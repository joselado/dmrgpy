# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 phase2_checks.py
# Two checks of the review of item 7, on the Hatano-Nelson chain at t_r/t_l = 0.05, 10 sites:
#  (1) nwant=3, whose cut falls between the two copies of -1.82298: how many pairs come back,
#      the rank of their vectors, and their distance d to the exact levels;
#  (2) the prototype with the harmonic extraction about sigma=-4 (below the numerical range,
#      -3.74) against the standard one: products and the trace of the smallest real part.
import warnings, numpy as np
from dmrgpy.algebra import blockdavidson
from proto_models import mat
from phase2_below_spectrum_models import hn
import block_davidson as proto
warnings.simplefilter("ignore")
ch, h = hn(10, 0.05); hm = mat(ch)
herm, _ = hn(10, np.sqrt(0.05), tl=np.sqrt(0.05))
exact = np.sort(np.linalg.eigvalsh(mat(herm).toarray()))
print("exact lowest 5", np.round(exact[:5], 5))
print("(1) nwant=3")
for seed in range(3):
    th, vecs, res, info = blockdavidson.block_davidson(ch, h, 3, mode="ED", seed=seed)
    X = np.array([x.v/np.linalg.norm(x.v) for x in vecs]).T
    rank = int(np.sum(np.linalg.svd(X, compute_uv=False) > 1e-6))
    print("  seed %d: %d pairs, rank %d, values %s, d %s, products %d" % (seed, len(th), rank,
          np.round(th.real, 5), ["%.0e" % np.min(abs(exact - t)) for t in th], info["nmv"]))
print("(2) prototype, standard against harmonic about sigma=-4")
for label, kw in (("standard", {}), ("harmonic", {"extraction": "harmonic", "sigma": -4.0})):
    for seed in range(3):
        th, res, nmv, it, X = proto.block_gd(hm, 6, 4, mmax=60, seed=seed, maxmv=8000, **kw)
        print("  %s seed %d: products %d, iterations %d, values %s, d %s, max res %.0e" % (label, seed, nmv, it,
              np.round(th.real, 5), ["%.0e" % np.min(abs(exact - t)) for t in th], np.max(res)))
