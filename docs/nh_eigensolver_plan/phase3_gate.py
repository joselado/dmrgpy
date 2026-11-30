# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 phase3_gate.py MAXM CUTOFF DIRECTION SEEDS
# The gate of Phase 3: block_davidson_mps on "python", 10 sites, the four lowest levels of
# the PT chain and the two lowest of the non-reciprocal one, compared with dense eig as
# sets. For every returned pair: the measured relative residual r (the session's
# residual_norm, nothing truncated), the distance d of its one-sided energy to the nearest
# exact level, and the ratio d/r. The gate reads r < 3e-5 (maxm=64, cutoff 1e-12), r < 1e-6
# (maxm=64, cutoff 1e-16), r < 1e-3 (maxm=20), and d < 50 r in each.
import sys, time, warnings
import numpy as np, scipy.linalg as dlg
from dmrgpy.algebra import algebra, blockdavidson
from proto_models import pt, asym, mat

maxm, cutoff, direction = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
seeds = [int(s) for s in sys.argv[4].split(",")]
verbose = int(sys.argv[5]) if len(sys.argv) > 5 else 0
print("maxm=%d cutoff=%g direction=%s" % (maxm, cutoff, direction))
for name, mk, n in (("pt", pt, 4), ("asym", asym, 2)):
    ed, h = mk(10); w = dlg.eigvals(mat(ed).toarray()); wo = w[algebra.eigen_order(w)]
    print("== %s, exact lowest %d: %s" % (name, n, np.round(wo[:n], 5)))
    for seed in seeds:
        ch, h = mk(10); ch.setup_python(); ch.maxm = maxm; ch.cutoff = cutoff
        ch.set_hamiltonian(h)
        t0 = time.time()
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            es, xs, rs, info = blockdavidson.block_davidson_mps(ch, h, n, seed=seed,
                    direction=direction, verbose=verbose)
        dt = time.time() - t0
        left = list(wo[:n]); matched = 0
        for e in es:
            d = [abs(e - x) for x in left]
            if d and min(d) < 1e-2: left.pop(int(np.argmin(d))); matched += 1
        print("  seed %d: %.0fs, products %d, iterations %d, measures %d, converged %s, matched %d of %d, "
              "%d warnings" % (seed, dt, info["nmv"], info["iterations"], info["measures"],
              info["converged"], matched, n, len(wl)))
        for x in wl: print("     warning:", str(x.message)[:200])
        for e, r, rho in zip(es, rs, info["matrix_residuals"]):
            d = np.min(abs(w - e))
            print("     E=%+.6f%+.6fj r=%.1e d=%.1e d/r=%.2f (matrix residual %.1e)" % (
                e.real, e.imag, r, d, d / r, rho))
        sys.stdout.flush()
