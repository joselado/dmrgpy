# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 baseline_flat.py
# See docs/nh_eigensolver_plan.md, "What was measured".
# Baseline of the current iterative non-Hermitian solvers on flat (ED) vectors.
import sys, time
import numpy as np, scipy.linalg as dlg, scipy.sparse.linalg as slg
from dmrgpy import spinchain, fermionchain
from dmrgpy.edtk.edchain import EDOperator, State
from dmrgpy.algebra import arnolditk, arpacktk, algebra

def pt(n, g=0.3):
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = 0
    for i in range(n-1): h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
    for i in range(n): h = h + 1j*g*(-1)**i*sc.Sz[i]
    sc.set_hamiltonian(h); return sc, h

def asym(n, tr=1.0, tl=0.6, gamma=0.7):
    fc = fermionchain.Fermionic_Chain(n)
    h = 0
    for i in range(n-1): h = h + tr*fc.Cdag[i]*fc.C[i+1] + tl*fc.Cdag[i+1]*fc.C[i]
    for i in range(n): h = h + 1j*gamma*(-1)**i*fc.N[i]
    for i in range(n-1): h = h + 0.5*(fc.N[i]-0.5)*(fc.N[i+1]-0.5)
    fc.set_hamiltonian(h); return fc, h

count = [0]
mul = EDOperator.__mul__
def counted(self, v):
    if isinstance(v, State): count[0] += 1
    return mul(self, v)
EDOperator.__mul__ = counted
arnolditk.arnoldimode = "ED"

def report(name, es, vecs, hm, wex, nmv, t):
    es = np.atleast_1d(es)
    for k, (e, v) in enumerate(zip(es, vecs)):
        v = np.asarray(v).reshape(-1); v = v/np.linalg.norm(v)
        res = np.linalg.norm(hm@v - e*v)
        d = np.min(np.abs(wex - e))
        print("   %-22s k=%d E=%+.8f%+.8fj dist=%.1e resid=%.1e" % (name, k, e.real, e.imag, d, res))
    V = np.array([np.asarray(v).reshape(-1)/np.linalg.norm(np.asarray(v).reshape(-1)) for v in vecs])
    G = np.abs(V.conj()@V.T); off = G - np.diag(np.diag(G))
    print("   %-22s matvecs=%d time=%.1fs max|<i|j>|=%.2e" % (name, nmv, t, off.max() if len(vecs)>1 else 0))

for model, n in [("pt",10),("asym",10),("pt",12),("asym",12)]:
    ch, h = (pt if model=="pt" else asym)(n)
    ed = ch.get_ED_obj(); hm = ed.get_hamiltonian()
    hm = hm.tocsr() if hasattr(hm,"tocsr") else hm
    t0 = time.time(); w, VL, VR = dlg.eig(hm.toarray(), left=True, right=True); tden = time.time()-t0
    o = algebra.eigen_order(w); w = w[o]; VR = VR[:,o]; VL = VL[:,o]
    cond = [1/abs(np.vdot(VL[:,k],VR[:,k])) for k in range(6)]
    print("== %s n=%d dim=%d dense eig %.1fs" % (model, n, hm.shape[0], tden))
    print("   exact lowest 8:", np.round(w[:8], 6))
    print("   eigenvalue condition numbers of the lowest 6: ", np.round(cond, 2))
    nwant = 4
    # scipy eigs as algebra.lowest_states calls it
    cnt = [0]
    def mv(x): cnt[0] += 1; return hm@x
    L = slg.LinearOperator(hm.shape, matvec=mv, dtype=complex)
    k = algebra._arpack_k(nwant, hm.shape[0])
    t0 = time.time()
    try:
        e, v = slg.eigs(L, k=k, which="SR", maxiter=int(1e6), tol=0.0, ncv=algebra._ncv(k, hm.shape[0]))
        e, v = algebra.sorteigen(e, v.T)
        report("scipy eigs k=%d" % k, e[:nwant], v[:nwant], hm, w, cnt[0], time.time()-t0)
    except Exception as ex: print("   scipy eigs failed:", repr(ex)[:200])
    # the IRAM port, the way excited_states_non_hermitian calls it
    for rec in (True, False):
        count[0] = 0; t0 = time.time(); np.random.seed(1)
        try:
            e, wf = arpacktk.excited_states(ch, h, nwf=nwant, which="SR", recursive=rec, maxiter=40, ncv=10)
            report("iram recursive=%s" % rec, e, [x.v if hasattr(x,"v") else x for x in wf], hm, w, count[0], time.time()-t0)
        except Exception as ex: print("   iram recursive=%s failed:" % rec, repr(ex)[:300])
    sys.stdout.flush()
