# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 checks_flat.py
# See docs/nh_eigensolver_plan.md, "What was measured".
# Flat-vector checks for the plan: (A) Schur back-transform of the recursive IRAM output,
# (B) scipy eigs on a degenerate non-Hermitian level, (C) block Cayley subspace iteration.
import sys, time
import numpy as np, scipy.linalg as dlg, scipy.sparse as sp, scipy.sparse.linalg as slg
from dmrgpy import spinchain, fermionchain
from dmrgpy.edtk.edchain import EDOperator, State
from dmrgpy.algebra import arnolditk, arpacktk, algebra
arnolditk.arnoldimode = "ED"

def pt(n, g=0.3):
    sc = spinchain.Spin_Chain(["S=1/2"]*n); h = 0
    for i in range(n-1): h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
    for i in range(n): h = h + 1j*g*(-1)**i*sc.Sz[i]
    sc.set_hamiltonian(h); return sc, h
def asym(n, tr=1.0, tl=0.6, gamma=0.7):
    fc = fermionchain.Fermionic_Chain(n); h = 0
    for i in range(n-1): h = h + tr*fc.Cdag[i]*fc.C[i+1] + tl*fc.Cdag[i+1]*fc.C[i]
    for i in range(n): h = h + 1j*gamma*(-1)**i*fc.N[i]
    for i in range(n-1): h = h + 0.5*(fc.N[i]-0.5)*(fc.N[i+1]-0.5)
    fc.set_hamiltonian(h); return fc, h
def ferro(n, g=0.5):
    sc = spinchain.Spin_Chain(["S=1/2"]*n); h = 0
    for i in range(n-1):
        ss = sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        h = h + (-1+1j*g)*ss - 1j*g*0.25
    sc.set_hamiltonian(h); return sc, h

def mat(ch): return sp.csr_matrix(ch.get_ED_obj().get_hamiltonian())

print("=== (A) Schur back-transform of the recursive IRAM output, n=10")
for name, mk in (("pt", pt), ("asym", asym)):
    ch, h = mk(10); hm = mat(ch); w = dlg.eigvals(hm.toarray())
    np.random.seed(1)
    e, wf = arpacktk.excited_states(ch, h, nwf=4, which="SR", recursive=True, maxiter=40, ncv=10)
    Q = np.array([x.v/np.linalg.norm(x.v) for x in wf]).T
    r0 = [np.linalg.norm(hm@Q[:,k]-e[k]*Q[:,k]) for k in range(4)]
    T = Q.conj().T@(hm@Q); th, Y = np.linalg.eig(T); X = Q@Y; X /= np.linalg.norm(X, axis=0)
    r1 = [np.linalg.norm(hm@X[:,k]-th[k]*X[:,k]) for k in range(4)]
    print("  %-5s residuals as returned: %s" % (name, np.array2string(np.array(r0), precision=1)))
    print("  %-5s after eig of Q^dag H Q: %s  dist to spectrum: %s" % (name, np.array2string(np.array(r1), precision=1),
          np.array2string(np.array([np.min(abs(w-t)) for t in th]), precision=1)))

print("=== (B) scipy eigs as lowest_states calls it, on a 13-fold (n=12) degenerate level of a normal non-Hermitian H")
ch, h = ferro(12); hm = mat(ch); e0 = -(12-1)*0.25
for nwant in (4, 13):
    k = algebra._arpack_k(nwant, hm.shape[0])
    for seed in range(3):
        v0 = np.random.default_rng(seed).normal(size=hm.shape[0]) + 0j
        e, v = slg.eigs(hm, k=k, which="SR", maxiter=int(1e6), tol=0.0, ncv=algebra._ncv(k, hm.shape[0]), v0=v0)
        e = e[algebra.eigen_order(e)]
        print("  n=%d k=%d seed=%d copies of E0=%.2f among the first n: %d, among all k: %d" % (nwant, k, seed, e0,
              int(np.sum(abs(e[:nwant]-e0) < 1e-8)), int(np.sum(abs(e-e0) < 1e-8))))

print("=== (C) block Cayley subspace iteration with Rayleigh-Ritz on Gram matrices, n=10")
def block_cayley(hm, w, b, nwant, beta, usep, gm, seed=0, maxit=60, tol=1e-8):
    n = hm.shape[0]; rng = np.random.default_rng(seed)
    X = rng.normal(size=(n, b)) + 1j*rng.normal(size=(n, b)); X /= np.linalg.norm(X, axis=0)
    P = None; I = sp.identity(n, format="csc"); nsolve = 0; nmv = 0
    s = min((X[:,k].conj()@(hm@X[:,k])).real for k in range(b)); lu = None; s_lu = None
    for it in range(maxit):
        A = (I + beta*(hm - s*I)).tocsc(); B = (I - beta*(hm - s*I))
        if gm is None:
            if lu is None or abs(s-s_lu) > 1e-12: lu = slg.splu(A); s_lu = s
            W = np.array([lu.solve(B@X[:,k]) for k in range(b)]).T
        else: # a fixed number of GMRES iterations from the current vector, to mimic an inexact sweep solve
            cols = []
            for k in range(b):
                cnt = [0]
                def mv(x): cnt[0] += 1; return A@x
                y, info = slg.gmres(slg.LinearOperator((n, n), matvec=mv, dtype=complex), B@X[:,k], x0=X[:,k], restart=gm, maxiter=1, rtol=1e-12)
                cols.append(y); nmv += cnt[0]
            W = np.array(cols).T
        nsolve += b
        Z = np.hstack([X, W] + ([P] if (usep and P is not None) else []))
        Z /= np.linalg.norm(Z, axis=0); HZ = hm@Z
        S = Z.conj().T@Z; Am = Z.conj().T@HZ
        es, U = np.linalg.eigh(S); keep = es > 1e-10*es.max(); T = U[:, keep]/np.sqrt(es[keep])
        th, C = np.linalg.eig(T.conj().T@Am@T); C = T@C
        Rv = HZ@C - (Z@C)*th; nrm = np.linalg.norm(Z@C, axis=0); res = np.linalg.norm(Rv, axis=0)/nrm
        o = algebra.eigen_order(th)[:b]
        P = X; X = (Z@C[:, o])/nrm[o]; th_b, res_b = th[o], res[o]
        s = th_b[0].real
        if np.all(res_b[:nwant] < tol): break
    err = max(np.min(abs(w - t)) for t in th_b[:nwant])
    wsort = w[algebra.eigen_order(w)]
    found = sum(1 for x in wsort[:nwant] if np.min(abs(th_b[:nwant]-x)) < 1e-6)
    return it+1, nsolve, nmv, res_b[:nwant].max(), err, found

for name, mk in (("pt", pt), ("asym", asym)):
    ch, h = mk(10); hm = mat(ch); w = dlg.eigvals(hm.toarray()); wo = w[algebra.eigen_order(w)]
    print("  %s exact lowest 6: %s" % (name, np.round(wo[:6], 5)))
    for b, nwant in ((6, 4),):
        for beta in (0.5, 2.0, 8.0):
            for usep in (False, True):
                for gm in (None, 10):
                    out = [block_cayley(hm, w, b, nwant, beta, usep, gm, seed=sd) for sd in range(3)]
                    print("   b=%d beta=%4.1f P=%-5s solve=%-8s | iters %s solves %s matvecs %s maxres %s err %s levels found %s" % (
                        b, beta, usep, "exact" if gm is None else "gmres%d" % gm, [o[0] for o in out], [o[1] for o in out], [o[2] for o in out],
                        ["%.0e" % o[3] for o in out], ["%.0e" % o[4] for o in out], [o[5] for o in out]))
    sys.stdout.flush()
