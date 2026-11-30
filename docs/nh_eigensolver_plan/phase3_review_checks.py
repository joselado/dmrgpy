# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src:<repo>/tests python3 phase3_review_checks.py A|B
# Two checks asked for by the Fable read of the Phase 3 code.
#  (A) The Hatano-Nelson chain with open ends, 8 sites, t_r/t_l = 0.05, maxm=64, cutoff 1e-16:
#      8 sites hold at most bond dimension 16, so nothing truncates, and a warning that blames
#      maxm, or a lock, is wrong.
#  (B) The PT chain, 10 sites, maxm=20, seed 0, with the exact sum of a Ritz vector done in one
#      group (arpacktk.EXACT_SUM_GROUP = 64) instead of groups of 4 cut to maxm one by one: if
#      the residual drops clearly below the 6.5e-5 of phase3_gate_maxm20.out, the grouping
#      was the limit and not maxm.
import sys, time, warnings
import numpy as np, scipy.linalg as dlg
from dmrgpy.algebra import algebra, blockdavidson, arpacktk
from proto_models import pt, mat
from test_block_davidson import hatano_nelson

part = sys.argv[1]
if part == "A":
    ch, h = hatano_nelson(8, tr=0.05); ch.setup_python()
    ch.maxm, ch.cutoff = 64, 1e-16; ch.set_hamiltonian(h)
    herm, _ = hatano_nelson(8, tr=np.sqrt(0.05), tl=np.sqrt(0.05))
    exact = np.sort(np.linalg.eigvalsh(mat(herm).toarray()))
    t0 = time.time()
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        es, xs, rs, info = blockdavidson.block_davidson_mps(ch, h, 3, maxmv=20000)
    print("(A) %.0fs nmv %d iterations %d measures %d converged %s" % (
          time.time() - t0, info["nmv"], info["iterations"], info["measures"], info["converged"]))
    for e, r in zip(es, rs):
        print("    E=%+.6f%+.6fj r=%.1e d=%.1e" % (e.real, e.imag, r, np.min(abs(exact - e))))
    for w in wl: print("    warning:", str(w.message)[:240])
else:
    arpacktk.EXACT_SUM_GROUP = 64
    ch, h = pt(10); ch.setup_python(); ch.maxm = 20; ch.set_hamiltonian(h)
    w = dlg.eigvals(mat(ch).toarray())
    t0 = time.time()
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        es, xs, rs, info = blockdavidson.block_davidson_mps(ch, h, 4, seed=0)
    print("(B) %.0fs nmv %d iterations %d measures %d converged %s" % (
          time.time() - t0, info["nmv"], info["iterations"], info["measures"], info["converged"]))
    for e, r in zip(es, rs):
        print("    E=%+.6f%+.6fj r=%.1e d=%.1e" % (e.real, e.imag, r, np.min(abs(w - e))))
    for x in wl: print("    warning:", str(x.message)[:240])
sys.stdout.flush()
