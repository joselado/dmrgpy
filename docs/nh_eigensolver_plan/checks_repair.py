# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 checks_repair.py
# (A) two candidate repairs of the skipped level, on ED vectors at 10 sites, four levels wanted:
#     the recursive search with a larger Krylov space, and one search for n+2 levels,
#     each followed by the diagonalization of H in the span of the returned states.
# (B) the residual floor of the Arnoldi route on "python" MPS at maxm=64 against the cutoff.
import sys, time, warnings
import numpy as np, scipy.linalg as dlg
from dmrgpy.edtk.edchain import EDOperator, State
from dmrgpy.algebra import arnolditk, arpacktk, algebra
from proto_models import pt, asym, mat
warnings.simplefilter("ignore")

count = [0]
mul = EDOperator.__mul__
def counted(self, v):
    if isinstance(v, State): count[0] += 1
    return mul(self, v)
EDOperator.__mul__ = counted

def back(hm, wf):
    Q = np.array([x.v/np.linalg.norm(x.v) for x in wf]).T
    S = Q.conj().T@Q; A = Q.conj().T@(hm@Q)
    th, Y = dlg.eig(A, S); X = Q@Y; X /= np.linalg.norm(X, axis=0)
    o = algebra.eigen_order(th); return th[o], X[:, o]

print("=== (A) repairs of the skipped level, ED vectors, 10 sites, four levels wanted")
arnolditk.arnoldimode = "ED"
n = 4
for name, mk in (("pt", pt), ("asym", asym)):
    ch, h = mk(10); hm = mat(ch); w = dlg.eigvals(hm.toarray()); wo = w[algebra.eigen_order(w)]
    print("  %s exact lowest 6: %s" % (name, np.round(wo[:6], 5)))
    cases = [("recursive ncv=10 maxiter=40 (today)", dict(nwf=n, recursive=True, ncv=10, maxiter=40)),
             ("recursive ncv=20 maxiter=200", dict(nwf=n, recursive=True, ncv=20, maxiter=200)),
             ("recursive ncv=30 maxiter=200", dict(nwf=n, recursive=True, ncv=30, maxiter=200)),
             ("recursive n+2, ncv=30 maxiter=200", dict(nwf=n+2, recursive=True, ncv=30, maxiter=200)),
             ("one search n+2, ncv=30 maxiter=200", dict(nwf=n+2, recursive=False, ncv=30, maxiter=200)),
             ("one search n+6, ncv=40 maxiter=200", dict(nwf=n+6, recursive=False, ncv=40, maxiter=200))]
    for label, kw in cases:
        out = []
        for seed in range(3):
            np.random.seed(seed); count[0] = 0
            e, wf = arpacktk.excited_states(ch, h, which="SR", **kw)
            th, X = back(hm, wf); th, X = th[:n], X[:, :n]
            res = max(np.linalg.norm(hm@X[:, k]-th[k]*X[:, k]) for k in range(n))
            # the returned set against the n lowest of dense eig, copies counted
            left = list(wo[:n]); matched = 0
            for t in th:
                d = [abs(t-x) for x in left]
                if d and min(d) < 1e-6: left.pop(int(np.argmin(d))); matched += 1
            rank = int(np.sum(np.linalg.svd(X, compute_uv=False) > 1e-6))
            out.append((count[0], "%.0e" % res, matched, rank))
        print("   %-36s (products, max residual, of the 4 lowest matched, rank): %s" % (label, out))
        sys.stdout.flush()

print("=== (B) residual floor of the Arnoldi route, 'python' MPS, PT chain, 10 sites, maxm=64, one level")
arnolditk.arnoldimode = "DMRG"
ed, hh = pt(10); w = dlg.eigvals(mat(ed).toarray())
for cutoff in (1e-12, 1e-16, 1e-20):
    ch, h = pt(10); ch.setup_python(); ch.maxm = 64; ch.cutoff = cutoff; ch.set_hamiltonian(h)
    ch._session.set_sweep_params(ch.maxm, ch.nsweeps, ch.cutoff, ch.noise)
    np.random.seed(2); t0 = time.time()
    e, wf = arpacktk.excited_states(ch, h, nwf=1, which="SR", recursive=True, maxiter=40, ncv=10)
    x = wf[0].normalize(); b = x*complex(e[0])
    r = float(ch._session.residual_norm(h.to_terms(), x.cpp_handle, b.cpp_handle))
    print("   cutoff=%g session cutoff=%g: dist=%.1e residual=%.1e time=%.0fs" % (cutoff, ch._session.cutoff, np.min(abs(w-e[0])), r, time.time()-t0))
    sys.stdout.flush()
