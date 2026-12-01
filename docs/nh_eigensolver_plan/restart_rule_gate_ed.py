# Run from this folder, one process, BLAS at one thread, the checkout to test first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 restart_rule_gate_ed.py
# The ED half of the gate of two changes of arpacktk's implicit restart, 2026-12-01:
# znaup2's kev and convergence count (restart_rule.patch, tried and not kept) and
# V*Q with the zeros of Q left out (kept).
import sys, warnings, numpy as np, scipy.linalg as dlg
from proto_models import pt, asym, mat
warnings.simplefilter("ignore")
from dmrgpy.algebra import arpacktk as A, arnolditk, algebra
arnolditk.arnoldimode = "ED"
stat = {"prod":0, "rest":0}
f_ext, f_sh = A.arnoldi_extend, A.apply_shifts
def ext(*a, **k): stat["prod"] += a[7]; return f_ext(*a, **k)
def sh(*a, **k): stat["rest"] += 1; return f_sh(*a, **k)
A.arnoldi_extend, A.apply_shifts = ext, sh
for name, mk in (("pt", pt), ("asym", asym)):
    ed, _ = mk(10); w = dlg.eigvals(mat(ed).toarray()); wo = w[algebra.eigen_order(w)]
    for seed in range(10):
        ch, h = mk(10); stat.update(prod=0, rest=0); np.random.seed(seed)
        es, wfs = ch.get_excited_states(n=4)
        left = list(wo[:4]); m = 0
        for e in es:
            d = [abs(e-x) for x in left]
            if d and min(d) < 1e-6: left.pop(int(np.argmin(d))); m += 1
        print("%s seed %d: products %d restarts %d matched %d of 4, max residual %.1e"
              % (name, seed, stat["prod"], stat["rest"], m, max(ch.excited_residuals)))
