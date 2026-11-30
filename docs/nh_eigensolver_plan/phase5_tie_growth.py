"""Phase 5, the growth of the wanted set over a tie in the residuals, on ED
vectors. On the driven XXZ Lindbladian of 4 sites the relative residuals
of the first iterations are about 0.5, the sum of two residuals then joins
every gap, and the wanted set sits at its cap of 11 for 300 iterations. The
rule as it is (sum of the two residuals) against two variants: (a) the
residual of a pair counts only once it is below RCAP, (b) the tie window
only. Products, wanted set, and whether the gate chains of Phase 2 still
return their levels with the copies."""
import os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../src"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../tests"))
import warnings
import numpy as np, scipy.linalg as dlg
from dmrgpy.algebra import algebra, blockdavidson as bd
from test_block_davidson import driven_xxz, pt_chain, nonreciprocal_chain, hatano_nelson, dense, matched
warnings.simplefilter("ignore")
orig = bd._tie_grow


def variant(rcap):
    """rcap "all": every residual counts (the rule before 2026-12-01);
    "default": the rule of the code, residuals at most
    TIE_RESIDUAL_FACTOR*tol; a number: residuals below it."""
    def grow(theta, o, res, nwant, cap, nlook, rscale, e_id, tol=None):
        if rcap == "all": return orig(theta, o, res, nwant, cap, nlook, rscale, e_id)
        if rcap == "default": return orig(theta, o, res, nwant, cap, nlook, rscale, e_id, tol)
        r = np.where(res <= rcap, res, 0.)
        return orig(theta, o, r, nwant, cap, nlook, rscale, e_id)
    return grow


cases = [("lindblad 4", lambda: driven_xxz(4), 4), ("PT 10", lambda: pt_chain(10), 4),
         ("non-reciprocal 10", lambda: nonreciprocal_chain(10), 4),
         ("PT 10, nwant 2", lambda: pt_chain(10), 2),
         ("Hatano-Nelson 0.05", lambda: hatano_nelson(10), 4)]
for label, rcap in [("every residual (before 2026-12-01)", "all"),
                    ("residuals below 10 tol (the default since)", "default"),
                    ("residuals below 1e-2", 1e-2),
                    ("residuals below 1e-4", 1e-4), ("tie window only", 0.)]:
    bd._tie_grow = variant(rcap)
    print("== rule:", label)
    for name, mk, nw in cases:
        for tol in (1e-8, 3e-5):
            out = []
            for seed in range(3):
                ch, h = mk()
                w = dlg.eigvals(dense(ch, h))
                wo = w[algebra.eigen_order(w)]
                th, v, r, info = bd.block_davidson(ch, h, nw, mode="ED", mmax=40,
                        tol=tol, maxmv=6000, seed=seed)
                # matched at 50 times the tolerance (relative to |E|, about
                # the scale here), and on the Hatano-Nelson chain at 2e-2,
                # since its condition numbers reach 1e7 (Phase 3 pre-step)
                if "Hatano" in name: win = 2e-2 if tol > 1e-7 else 1e-3
                else: win = max(1e-6, 50 * tol * 4)
                found = matched(th, wo[:len(th)], win)
                out.append("%d/%d %s %d" % (found, len(th), "ok" if info["converged"] else "NO",
                           info["nmv"]))
            print("  %-20s tol %.0e: %s" % (name, tol, "; ".join(out)))
            sys.stdout.flush()
