# Run from this folder against the code before the restart rule (commit c9d188df):
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo at c9d188df>/src python3 restart_rule_early_stop.py
# The loop of mpsiram as it was, on ED vectors, one search for 10 levels with ncv=40,
# logging at the stop how many of the 10 most wanted Ritz values had converged.
# znaup2 counts only those; mpsiram counts all kev kept values. restart_rule.patch
# changes the count and was not kept (docs/nh_eigensolver_plan.md).
import sys, warnings, numpy as np
from proto_models import pt, asym
warnings.simplefilter("ignore")
from dmrgpy.algebra import arpacktk as A, arnolditk
from dmrgpy.algebra.arpacktk import *
arnolditk.arnoldimode = "ED"
def mpsiram_log(self, H, which="SR", nev=1, ncv=None, tol=1e-8, maxiter=200):
    M = self.toMPO(H, mode="ED"); Op = lambda x: M * x
    eps23 = np.finfo(float).eps ** (2. / 3.); kev = nev
    resid = A.random_state(self); rnorm = 1.0
    V, Hm, resid, rnorm = A.arnoldi_extend(self, Op, [], np.zeros((0,0),complex), A.random_state(self), 1.0, 0, kev)
    nops = kev
    for it in range(maxiter):
        npcur = ncv - kev
        if npcur > 0:
            V, Hm, resid, rnorm = A.arnoldi_extend(self, Op, V, Hm, resid, rnorm, kev, npcur); nops += npcur
        ritz, bounds, Y = A.hessenberg_ritz(Hm, rnorm); ritz, bounds = A.sort_ritz(which, ritz, bounds)
        np_apply = ncv - kev
        wb = bounds[np_apply:]; wr = ritz[np_apply:]
        conv = wb <= tol*np.maximum(eps23, np.abs(wr)); nconv = int(conv.sum())
        if nconv >= nev or np_apply == 0:
            top = conv[-nev:]  # the nev most wanted
            return it, kev, nconv, int(top.sum()), bounds[-nev:].max(), nops
        if nconv > 0:
            bump = min(nconv, np_apply // 2)
            if bump > 0: kev = min(kev + bump, ncv - 2)
        np_apply = ncv - kev
        shifts = A.select_shifts(ritz, bounds, np_apply)
        V, Hm, resid, rnorm = A.apply_shifts(V, Hm, resid, shifts, kev)
    return it, kev, nconv, -1, bounds[-nev:].max(), nops
for name, mk in (("pt", pt), ("asym", asym)):
    for seed in range(6):
        ch, h = mk(10); np.random.seed(seed)
        r = mpsiram_log(ch, h, nev=10, ncv=40, maxiter=40)
        print("%s seed %d: restarts %d kev %d nconv(among kev) %d, of the 10 most wanted converged %d, max bound of the 10 %.1e, products %d" % ((name, seed) + r))
