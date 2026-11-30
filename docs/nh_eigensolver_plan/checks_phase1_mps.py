# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 checks_phase1_mps.py
# The MPS half of the gate of Phase 1: one search for n+6 levels with ncv=40 on
# "python" MPS at maxm=64, 10 sites, n=4, three seeds, then H diagonalized in the
# span of the returned states with the measured Gram matrix (floored as
# nhlevels.GRAM_FLOOR), the vectors formed by the exact sum, and the residual
# measured with the session's residual_norm.
import sys, time, warnings
import numpy as np, scipy.linalg as dlg
from dmrgpy import mps
from dmrgpy.algebra import arnolditk, arpacktk, algebra
from dmrgpy.multioperatortk.staticoperator import StaticOperator
from proto_models import pt, asym, mat
warnings.simplefilter("ignore")

count = [0]
mul = StaticOperator.__mul__
def counted(self, v):
    count[0] += 1
    return mul(self, v)
StaticOperator.__mul__ = counted

def back(ch, h, wf):
    S = np.array([[a.dot(b) for b in wf] for a in wf])
    A = np.array([[a.aMb(h, b) for b in wf] for a in wf])
    w, U = np.linalg.eigh(S)
    keep = w > 1e-10*w.max()
    P = U[:, keep]/np.sqrt(w[keep])
    th, Y = np.linalg.eig(P.conj().T@A@P); C = P@Y
    o = algebra.eigen_order(th)
    return th[o], C[:, o], np.linalg.cond(S)

arnolditk.arnoldimode = "DMRG"
n = 4
for name, mk in (("pt", pt), ("asym", asym)):
    ed, _ = mk(10); w = dlg.eigvals(mat(ed).toarray()); wo = w[algebra.eigen_order(w)]
    print("%s exact lowest 6: %s" % (name, np.round(wo[:6], 5)))
    for seed in range(3):
        ch, h = mk(10); ch.setup_python(); ch.maxm = 64; ch.set_hamiltonian(h)
        ch._session.set_sweep_params(ch.maxm, ch.nsweeps, ch.cutoff, ch.noise)
        np.random.seed(seed); count[0] = 0; t0 = time.time()
        e, wf = arpacktk.excited_states(ch, h, nwf=n+6, which="SR", recursive=False, ncv=40, maxiter=40)
        t1 = time.time(); p1 = count[0]
        th, C, cond = back(ch, h, wf)
        out = []
        for k in range(n):
            hd = ch._session.sum_mps_weighted([x.cpp_handle for x in wf], [complex(z) for z in C[:, k]], method="exact")
            x = mps.MPS(ch, cpp_handle=hd).copy().normalize()
            ek = x.aMb(h, x); b = x*complex(ek)
            r = float(ch._session.residual_norm(h.to_terms(), x.cpp_handle, b.cpp_handle))
            out.append((ek, r))
        left = list(wo[:n]); matched = 0
        for ek, r in out:
            d = [abs(ek-x) for x in left]
            if d and min(d) < 1e-4: left.pop(int(np.argmin(d))); matched += 1
        print("  seed %d: search %.0fs %d products, back %.0fs, cond(S)=%.1e, matched %d of 4" % (
            seed, t1-t0, p1, time.time()-t1, cond, matched))
        for ek, r in out:
            print("     E=%+.6f%+.6fj residual=%.1e dist=%.1e" % (ek.real, ek.imag, r, np.min(abs(w-ek))))
        sys.stdout.flush()
