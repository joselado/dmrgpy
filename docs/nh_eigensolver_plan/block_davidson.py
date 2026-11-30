# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 block_davidson.py
# See docs/nh_eigensolver_plan.md, "What was measured".
# Flat-vector prototype: block generalized Davidson with thick restart, Rayleigh-Ritz from
# measured Gram matrices (no Arnoldi relation used anywhere), Re-first selection, soft locking.
import sys, time
import numpy as np, scipy.linalg as dlg, scipy.sparse as sp, scipy.sparse.linalg as slg
from dmrgpy.algebra import algebra
from proto_models import pt, asym, ferro, mat

def block_gd(hm, b, nwant, mmax=40, tol=1e-8, maxmv=6000, prec=None, noise=0.0, seed=0, extraction="standard", sigma=None):
    """prec: None (T = 1) or an integer k, k GMRES steps on (H - sigma) r.
    noise: relative random error added to every new basis vector and to every H*z,
    to mimic truncated MPS arithmetic. The Gram matrices are always measured."""
    n = hm.shape[0]; rng = np.random.default_rng(seed); nmv = [0]
    def rnd(v): return v + noise*np.linalg.norm(v)*(rng.normal(size=n)+1j*rng.normal(size=n))/np.sqrt(2*n) if noise else v
    def H(v): nmv[0] += 1; return rnd(hm@v)
    Z = []; HZ = []
    def add(v):
        v = v/np.linalg.norm(v)
        for _ in range(2):
            for z in Z: v = v - np.vdot(z, v)*z
        nv = np.linalg.norm(v)
        if nv < 1e-10: return False
        v = rnd(v/nv); Z.append(v); HZ.append(H(v)); return True
    for k in range(b): add(rng.normal(size=n)+1j*rng.normal(size=n))
    I = sp.identity(n, format="csr"); it = 0
    while True:
        it += 1
        Zm = np.array(Z).T; HZm = np.array(HZ).T
        S = Zm.conj().T@Zm; A = Zm.conj().T@HZm
        es, U = np.linalg.eigh(S); keep = es > 1e-10*es.max(); T = U[:, keep]/np.sqrt(es[keep])
        if extraction == "standard":
            th, C = np.linalg.eig(T.conj().T@A@T); C = T@C
        else: # harmonic about sigma: test space (H - sigma) Z
            Q = HZm - sigma*Zm
            th, C = dlg.eig(Q.conj().T@HZm, Q.conj().T@Zm); 
        X = Zm@C; HX = HZm@C; nrm = np.linalg.norm(X, axis=0)
        th = np.array([np.vdot(X[:,k], HX[:,k])/nrm[k]**2 for k in range(len(th))]) if extraction != "standard" else th
        res = np.linalg.norm(HX - X*th, axis=0)/nrm
        o = algebra.eigen_order(th) if (extraction == "standard" or sigma is None) else np.argsort(abs(th-sigma))
        # Re-first among the Ritz pairs. There is no rule here for a Ritz value below the spectrum that never
        # converges: it would block the stop. None was met in these runs (see the plan, Phase 2, item 7).
        want = list(o[:b])
        if np.all(res[o[:nwant]] < tol) or nmv[0] > maxmv:
            return th[o[:nwant]], res[o[:nwant]], nmv[0], it, X[:, o[:nwant]]/nrm[o[:nwant]]
        if len(Z) + b > mmax: # thick restart on the 2b best Ritz vectors, as explicit vectors
            keepv = o[:min(2*b, len(o))]
            newZ = [X[:,k]/nrm[k] for k in keepv]; Z = []; HZ = []
            for v in newZ: add(v)
            continue
        added = 0
        for k in want:
            if res[k] < tol: continue
            r = (HX[:,k] - th[k]*X[:,k])/nrm[k]
            if prec is not None:
                sg = (th[o[0]].real - 1.0) if sigma is None else sigma
                Aop = (hm - sg*I)
                y, info = slg.gmres(Aop, r, restart=prec, maxiter=1, rtol=1e-12); nmv[0] += prec; r = y
            added += add(r)
        if added == 0: add(rng.normal(size=n)+1j*rng.normal(size=n))

if __name__ == "__main__":
    for name, mk, n, b, nwant in (("pt", pt, 10, 6, 4), ("asym", asym, 10, 6, 4), ("ferro11", ferro, 10, 8, 6), ("pt", pt, 12, 6, 4), ("asym", asym, 12, 6, 4)):
        ch, h = mk(n); hm = mat(ch)
        if n <= 10: w = dlg.eigvals(hm.toarray())
        else:
            w = slg.eigs(hm, k=30, which="SR", ncv=100, tol=0)[0]
        wo = w[algebra.eigen_order(w)]
        print("== %s n=%d lowest %d exact: %s" % (name, n, nwant+2, np.round(wo[:nwant+2], 5)))
        for label, kw in (("T=1", {}), ("T=1 mmax=60", {"mmax": 60}), ("T=gmres5", {"prec": 5}), ("T=1 noise 1e-6", {"noise": 1e-6, "tol": 1e-5}),
                          ("T=1 noise 1e-4", {"noise": 1e-4, "tol": 1e-3})):
            out = []
            for sd in range(3):
                th, res, nmv, it, X = block_gd(hm, b, nwant, seed=sd, **kw)
                found = sum(1 for x in wo[:nwant] if np.min(abs(th-x)) < 1e-5)
                # copies: rank of the returned vectors
                rank = int(np.sum(np.linalg.svd(X, compute_uv=False) > 1e-6))
                out.append((nmv, "%.0e" % res.max(), "%.0e" % max(np.min(abs(w-t)) for t in th), found, rank))
            print("   %-16s (products, max resid, max dist, levels of the lowest %d matched, rank): %s" % (label, nwant, out))
        sys.stdout.flush()
