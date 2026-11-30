# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 phase2_pseudospectrum.py
# Follow-up of phase2_below_spectrum.out: on the Hatano-Nelson chain at t_r/t_l = 0.05 the block
# Davidson solver returned pairs with residuals below 1e-8 that are not levels. Here:
#  (A) the exact spectrum from the Hermitian chain the open chain is similar to (hopping
#      sqrt(t_r t_l)), against dense eig of the non-Hermitian matrix;
#  (B) the eigenvalue condition numbers 1/|<l|r>| of the lowest levels;
#  (C) what scipy eigs, the Phase 1 route (get_excited_states on ED vectors) and block Davidson
#      return, each pair with its right residual r and its distance d to the exact spectrum;
#  (D) the same for t_r/t_l = 0.2 and 0.5.
import sys, warnings
import numpy as np, scipy.linalg as dlg, scipy.sparse.linalg as slg
from dmrgpy import fermionchain
from dmrgpy.algebra import algebra, arnolditk, blockdavidson
from proto_models import mat
warnings.simplefilter("ignore")

def hn(n, tr, tl=1.0, v=0.5):
    fc = fermionchain.Fermionic_Chain(n); h = 0
    for i in range(n-1): h = h + tr*fc.Cdag[i]*fc.C[i+1] + tl*fc.Cdag[i+1]*fc.C[i]
    for i in range(n-1): h = h + v*(fc.N[i]-0.5)*(fc.N[i+1]-0.5)
    fc.set_hamiltonian(h); return fc, h

for tr in (0.05, 0.2, 0.5):
    print("== Hatano-Nelson, 10 sites, t_r/t_l = %g" % tr)
    ch, h = hn(10, tr); hm = mat(ch).toarray()
    herm, _ = hn(10, np.sqrt(tr), tl=np.sqrt(tr))
    exact = np.sort(np.linalg.eigvalsh(mat(herm).toarray()))
    w, vl, vr = dlg.eig(hm, left=True, right=True)
    o = np.argsort(w.real)
    print("  (A) exact lowest 5 %s; dense eig lowest 5 %s; max |dense - exact| over the spectrum %.1e" % (
        np.round(exact[:5], 5), np.round(w[o][:5], 5),
        max(np.min(abs(exact - x)) for x in w)))
    kap = [1/abs(np.vdot(vl[:, k], vr[:, k])/np.linalg.norm(vl[:, k])/np.linalg.norm(vr[:, k])) for k in o[:5]]
    print("  (B) condition numbers of the lowest 5: %s" % ["%.1e" % k for k in kap])
    def report(label, th, X):
        X = X/np.linalg.norm(X, axis=0)
        out = []
        for k in range(len(th)):
            r = np.linalg.norm(hm@X[:, k] - th[k]*X[:, k])
            out.append("%s r=%.0e d=%.0e" % (np.round(th[k], 4), r, np.min(abs(exact - th[k]))))
        print("  (C) %-16s %s" % (label, "; ".join(out)))
    for seed in range(2):
        np.random.seed(seed)
        th, X = slg.eigs(mat(ch), k=4, which="SR", tol=0, ncv=20)
        oo = algebra.eigen_order(th); report("eigs seed %d" % seed, th[oo], X[:, oo])
        arnolditk.arnoldimode = "ED"; np.random.seed(seed)
        es, wfs = ch.get_excited_states(n=4)
        report("Phase 1 seed %d" % seed, np.array(es), np.array([x.v for x in wfs]).T)
        th, vecs, res, info = blockdavidson.block_davidson(ch, h, 4, mode="ED", seed=seed)
        report("Davidson seed %d" % seed, th, np.array([x.v for x in vecs]).T)
    sys.stdout.flush()
