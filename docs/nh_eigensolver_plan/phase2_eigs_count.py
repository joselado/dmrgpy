# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 phase2_eigs_count.py
# Products of scipy eigs (which="SR", k=4, tol=0) on the chains of phase2_below_spectrum.py,
# three seeds of the start vector, for the gate of Phase 2 (block Davidson at most 5 times this).
import numpy as np, scipy.sparse.linalg as slg
from proto_models import pt, asym, mat
from phase2_below_spectrum_models import hn
for name, mk in (("pt", lambda: pt(10)), ("asym", lambda: asym(10)), ("hn tr=0.5", lambda: hn(10, 0.5)),
                 ("hn tr=0.2", lambda: hn(10, 0.2)), ("hn tr=0.05", lambda: hn(10, 0.05))):
    ch, h = mk(); m = mat(ch); out = []
    for seed in range(3):
        cnt = [0]
        def mv(x): cnt[0] += 1; return m @ x
        op = slg.LinearOperator(m.shape, matvec=mv, dtype=complex)
        v0 = np.random.default_rng(seed).normal(size=m.shape[0]) + 0j
        slg.eigs(op, k=4, which="SR", tol=0, v0=v0)
        out.append(cnt[0])
    print("%-11s scipy eigs products: %s" % (name, out))
