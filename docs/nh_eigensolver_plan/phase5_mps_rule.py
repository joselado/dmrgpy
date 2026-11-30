# The growth rule of 2026-12-01 (a residual widens a tie only near the
# tolerance) on MPS, the cases a Fable read named:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 phase5_mps_rule.py CASE
# CASE "pt_nwant2": the PT chain at 10 sites, nwant=2 on "python" at maxm 20 and 64, three
# seeds, where the growth has to return the four levels of one real part with the copies;
# "lind4": the driven XXZ Lindbladian of 4 sites, nwant=4 at maxm 64, three seeds, where the
# rule of before spent the budget of 4000 products.
import os, sys, time, warnings
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../tests"))
import numpy as np, scipy.linalg as dlg
from dmrgpy.algebra import algebra, blockdavidson as bd
from test_block_davidson import pt_chain, driven_xxz, dense

case = sys.argv[1]
runs = ([(pt_chain, 10, 2, m) for m in (20, 64)] if case == "pt_nwant2"
        else [(lambda n: driven_xxz(n), 4, 4, 64)])
for mk, n, nw, maxm in runs:
    ed, h = mk(n)
    w = dlg.eigvals(dense(ed, h))
    wo = w[algebra.eigen_order(w)]
    print("== %s n=%d nwant=%d maxm=%d, exact lowest %s" % (case, n, nw, maxm, np.round(wo[:6], 6)))
    for seed in range(3):
        ch, h = mk(n)
        ch.setup_python()
        ch.maxm, ch.cutoff = maxm, 1e-12
        ch.set_hamiltonian(h)
        t0 = time.time()
        with warnings.catch_warnings(record=True) as ws:
            warnings.simplefilter("always")
            es, xs, rs, info = bd.block_davidson_mps(ch, h, nw, seed=seed)
        G = np.array([[a.dot(b) for b in xs] for a in xs])
        smin = np.linalg.svd(G, compute_uv=False).min()
        d = [np.min(np.abs(wo[:12] - e)) for e in es]
        print("  seed %d: %.0f s, products %d, %d levels, converged %s, locked %s, max r %.1e, "
              "max dist %.1e, smallest singular value of the Gram matrix %.2f"
              % (seed, time.time() - t0, info["nmv"], len(es), info["converged"],
                 info["locked"], rs.max(), max(d), smin))
        for m in ws: print("     warning:", str(m.message)[:200])
        sys.stdout.flush()
