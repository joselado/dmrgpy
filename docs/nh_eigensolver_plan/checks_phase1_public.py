# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 checks_phase1_public.py
# The MPS half of the gate of Phase 1 through the shipped path, ch.get_excited_states(n=4)
# on "python" at maxm=64, 10 sites, both chains, three seeds: the grouped exact sum, the
# windowed Ritz order, the measured residuals. Printed: wall time, the absolute residual
# ||H x - E x|| (the session's residual_norm), the relative one of ch.excited_residuals,
# the distance to the nearest exact level, and how many of the four lowest are matched.
import sys, time, warnings
import numpy as np, scipy.linalg as dlg
from dmrgpy import mps
from dmrgpy.algebra import algebra
from proto_models import pt, asym, mat
warnings.simplefilter("ignore")

n = 4
for name, mk in (("pt", pt), ("asym", asym)):
    ed, _ = mk(10); w = dlg.eigvals(mat(ed).toarray()); wo = w[algebra.eigen_order(w)]
    print("%s exact lowest 6: %s" % (name, np.round(wo[:6], 5)))
    for seed in range(3):
        ch, h = mk(10); ch.setup_python(); ch.maxm = 64; ch.set_hamiltonian(h)
        np.random.seed(seed); t0 = time.time()
        es, wfs = ch.get_excited_states(n=n)
        t = time.time()-t0
        left = list(wo[:n]); matched = 0
        for e in es:
            d = [abs(e-x) for x in left]
            if d and min(d) < 1e-4: left.pop(int(np.argmin(d))); matched += 1
        print("  seed %d: %.0fs, matched %d of 4, session maxm %d" % (seed, t, matched, ch._session.maxm))
        for e, x, rel in zip(es, wfs, ch.excited_residuals):
            x = x.normalize(); b = x*complex(e)
            r = float(ch._session.residual_norm(h.to_terms(), x.cpp_handle, b.cpp_handle))
            print("     E=%+.6f%+.6fj residual=%.1e relative=%.1e dist=%.1e" % (e.real, e.imag, r, rel, np.min(abs(w-e))))
        sys.stdout.flush()
