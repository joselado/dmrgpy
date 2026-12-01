# Run from this folder, one process, BLAS at one thread, the checkout to test first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 restart_rule_gate.py <backend> <seeds>
# The gate of two changes of arpacktk's implicit restart, run on 2026-12-01: znaup2's
# kev and convergence count (restart_rule.patch, tried and not kept) and V*Q with the
# zeros of Q left out (kept). The protocol of checks_phase1_public.py, ch.get_excited_states(n=4) at maxm=64 on 10 sites,
# both chains, with more seeds. Printed: wall time, the number of MPS sums, how many of
# the four lowest exact levels are matched to 1e-4 (copies counted), the largest relative
# residual of ch.excited_residuals and the largest distance to an exact level.
import sys, time, warnings
import numpy as np, scipy.linalg as dlg
from dmrgpy import mps
from dmrgpy.algebra import algebra
from proto_models import pt, asym, mat
warnings.simplefilter("ignore")
backend, nseed = sys.argv[1], int(sys.argv[2])
nsum = [0]
add = mps.MPS.__add__
def counted(*a, **k): nsum[0] += 1; return add(*a, **k)
mps.MPS.__add__ = counted
for name, mk in (("pt", pt), ("asym", asym)):
    ed, _ = mk(10); w = dlg.eigvals(mat(ed).toarray()); wo = w[algebra.eigen_order(w)]
    for seed in range(nseed):
        ch, h = mk(10)
        if backend == "python": ch.setup_python()
        ch.maxm = 64; ch.set_hamiltonian(h); ch.is_hermitian(h)
        np.random.seed(seed); nsum[0] = 0; t0 = time.time()
        es, wfs = ch.get_excited_states(n=4)
        t = time.time()-t0
        left = list(wo[:4]); m = 0
        for e in es:
            d = [abs(e-x) for x in left]
            if d and min(d) < 1e-4: left.pop(int(np.argmin(d))); m += 1
        dist = max(np.min(abs(w[:, None]-es[None, :]), axis=0))
        print("%s seed %d: %.1f s, %d sums, matched %d of 4, max relative residual %.1e, max distance %.1e"
              % (name, seed, t, nsum[0], m, max(ch.excited_residuals), dist))
        sys.stdout.flush()
