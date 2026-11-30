# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 block_davidson_shift_invert.py
# See docs/nh_eigensolver_plan.md, "What was measured".
# Same block Davidson, with an exact or a loose shift-invert preconditioner T = (H - sigma)^-1,
# sigma = (smallest Ritz real part) - d. Counts solves, to see what a good T buys.
import sys
import numpy as np, scipy.linalg as dlg, scipy.sparse as sp, scipy.sparse.linalg as slg
from dmrgpy.algebra import algebra
from proto_models import pt, asym, mat

def block_gd_si(hm, b, nwant, d, mmax=40, tol=1e-8, maxit=400, seed=0, loose=None):
    n = hm.shape[0]; rng = np.random.default_rng(seed); I = sp.identity(n, format="csc")
    Z = []; HZ = []; nsol = 0; lu = None; sg = None
    def add(v):
        v = v/np.linalg.norm(v)
        for _ in range(2):
            for z in Z: v = v - np.vdot(z, v)*z
        nv = np.linalg.norm(v)
        if nv < 1e-10: return False
        Z.append(v/nv); HZ.append(hm@Z[-1]); return True
    for k in range(b): add(rng.normal(size=n)+1j*rng.normal(size=n))
    for it in range(maxit):
        Zm = np.array(Z).T; HZm = np.array(HZ).T
        th, C = np.linalg.eig(Zm.conj().T@HZm); X = Zm@C; HX = HZm@C; nrm = np.linalg.norm(X, axis=0)
        res = np.linalg.norm(HX - X*th, axis=0)/nrm; o = algebra.eigen_order(th)
        if np.all(res[o[:nwant]] < tol): return th[o[:nwant]], nsol, len(Z)+0, it
        if sg is None and it >= 2: # freeze the shift once, after two plain steps
            sg = th[o[0]].real - d; lu = slg.splu((hm - sg*I).tocsc())
        if len(Z) + b > mmax:
            newZ = [X[:,k]/nrm[k] for k in o[:2*b]]; Z = []; HZ = []
            for v in newZ: add(v)
            continue
        for k in o[:b]:
            if res[k] < tol: continue
            r = (HX[:,k] - th[k]*X[:,k])/nrm[k]
            if lu is not None:
                y = lu.solve(r); nsol += 1
                if loose: y = y + loose*np.linalg.norm(y)*(rng.normal(size=n)+1j*rng.normal(size=n))/np.sqrt(2*n)
                r = y
            add(r)
    return th[o[:nwant]], nsol, len(Z), maxit

for name, mk, n in (("pt", pt, 10), ("asym", asym, 10)):
    ch, h = mk(n); hm = mat(ch); w = dlg.eigvals(hm.toarray()); wo = w[algebra.eigen_order(w)]
    for d in (2.0, 0.5, 0.1):
        for loose in (None, 1e-2, 1e-1):
            out = []
            for sd in range(3):
                th, nsol, nz, it = block_gd_si(hm, 6, 4, d, seed=sd, loose=loose)
                out.append((nsol, it, sum(1 for x in wo[:4] if np.min(abs(th-x)) < 1e-6)))
            print("  %-5s sigma = Re E0 - %.1f, solve error %-6s (solves, iterations, levels of the lowest 4 found): %s" % (name, d, loose, out))
    sys.stdout.flush()
