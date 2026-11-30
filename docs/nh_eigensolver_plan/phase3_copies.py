# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 phase3_copies.py
# phase3_gate.py matches energies only, so one state returned twice would still read
# "matched 4 of 4". The PT chain has an exactly degenerate pair. Here: the singular values of
# the Gram matrix <x_i|x_j> of the four returned states, 10 sites, seed 0, maxm=20 and 64,
# and the same for the two exact copies alone (the two returned states closest to E=-2.56678).
import sys, time, warnings
import numpy as np
from dmrgpy.algebra import blockdavidson
from proto_models import pt

warnings.simplefilter("ignore")
for maxm in (20, 64):
    ch, h = pt(10); ch.setup_python(); ch.maxm = maxm; ch.set_hamiltonian(h)
    t0 = time.time()
    es, xs, rs, info = blockdavidson.block_davidson_mps(ch, h, 4, seed=0)
    G = np.array([[a.dot(b) for b in xs] for a in xs])
    sv = np.linalg.svd(G, compute_uv=False)
    real = [i for i, e in enumerate(es) if abs(e.imag) < 1e-3]
    Gc = G[np.ix_(real, real)]
    print("maxm=%d (%.0fs): energies %s" % (maxm, time.time() - t0, np.round(es, 5)))
    print("   singular values of the Gram matrix of the four states: %s" % (
          " ".join("%.3f" % x for x in sv)))
    print("   the %d states of the degenerate pair: |overlap| %s, singular values %s" % (
          len(real), np.round(abs(Gc[0, 1]), 4) if len(real) == 2 else "-",
          " ".join("%.3f" % x for x in np.linalg.svd(Gc, compute_uv=False))))
    sys.stdout.flush()
