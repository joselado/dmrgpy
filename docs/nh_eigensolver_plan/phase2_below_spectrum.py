# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 phase2_below_spectrum.py
# Phase 2, item 7: is there a case where a Ritz value below the spectrum persists in the
# basis of algebra/blockdavidson.py? Strongly non-normal chains: the interacting Hatano-Nelson
# chain with open ends, hopping t_r to the right and t_l to the left, whose spectrum lies far
# inside its numerical range when t_r/t_l is small. For every iteration we record the wanted
# Ritz value of smallest real part against the smallest real part of the exact spectrum.
import sys, time, warnings
import numpy as np, scipy.linalg as dlg
from dmrgpy import fermionchain
from dmrgpy.algebra import algebra, blockdavidson
from proto_models import pt, asym, mat

def hn(n, tr, tl=1.0, v=0.5):
    fc = fermionchain.Fermionic_Chain(n); h = 0
    for i in range(n-1): h = h + tr*fc.Cdag[i]*fc.C[i+1] + tl*fc.Cdag[i+1]*fc.C[i]
    for i in range(n-1): h = h + v*(fc.N[i]-0.5)*(fc.N[i+1]-0.5)
    fc.set_hamiltonian(h); return fc, h

trace = []
real_ritz = blockdavidson._Basis.ritz
def ritz(self):
    th, C = real_ritz(self)
    trace.append(np.min(th.real))
    return th, C
blockdavidson._Basis.ritz = ritz

cases = [("pt", lambda: pt(10)), ("asym", lambda: asym(10))]
for tr in (0.5, 0.2, 0.05):
    cases.append(("hn tr=%g" % tr, lambda tr=tr: hn(10, tr)))
for name, mk in cases:
    ch, h = mk(); hm = mat(ch).toarray()
    w = dlg.eigvals(hm); emin = np.min(w.real)
    # the numerical range reaches down to the smallest eigenvalue of the Hermitian part
    fov = np.min(np.linalg.eigvalsh((hm + hm.conj().T)/2))
    wo = w[algebra.eigen_order(w)]
    print("== %s: min Re spectrum %.5f, min of the numerical range %.5f, lowest 4 %s" % (
        name, emin, fov, np.round(wo[:4], 4)))
    for seed in range(3):
        trace.clear(); t0 = time.time()
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            th, X, res, info = blockdavidson.block_davidson(ch, h, 4, mode="ED", seed=seed)
        below = np.array(trace) < emin - 1e-6
        last_below = int(np.max(np.where(below)[0])) + 1 if below.any() else 0
        found = sum(1 for x in wo[:4] if np.min(abs(th - x)) < 1e-6)
        print("  seed %d: products %d, iterations %d, converged %s, found %d of 4, iterations with a Ritz value"
              " below the spectrum %d (last at %d), deepest %.4f, max res %.1e, %d warnings, %.0fs" % (
              seed, info["nmv"], info["iterations"], info["converged"], found, int(below.sum()), last_below,
              np.min(trace) - emin, np.max(res), len(wl), time.time() - t0))
        sys.stdout.flush()
