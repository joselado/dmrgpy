# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 checks_mps.py
# (A) does the chain's maxm reach the session on the path of get_excited_states?
# (B) NH-DMRG on the same chains at maxm 20 and 64, with the untruncated residual,
#     as the reference for baseline_mps.py.
# (C) rank of the back-transformed states of checks_flat.py part A.
import sys, time, warnings
import numpy as np, scipy.linalg as dlg
from dmrgpy.algebra import arnolditk, arpacktk, algebra
from proto_models import pt, asym, mat
warnings.simplefilter("ignore")

print("=== (A) session maxm on the path of get_excited_states, 'python', 10 sites")
ch, h = pt(10); ch.setup_python(); ch.maxm = 64; ch.set_hamiltonian(h)
print("  after set_hamiltonian: chain maxm %d, session maxm %d" % (ch.maxm, ch._session.maxm))
ch.is_hermitian(h)
print("  after the first is_hermitian(h): session maxm %d" % ch._session.maxm)
ch2, h2 = pt(10); ch2.setup_python(); ch2.set_hamiltonian(h2); ch2.is_hermitian(h2); ch2.maxm = 64; ch2.is_hermitian(h2)
print("  maxm raised after a cached is_hermitian(h): chain maxm %d, session maxm %d" % (ch2.maxm, ch2._session.maxm))

print("=== (B) nhdmrg() on 'python', 10 sites")
for name, mk in (("pt", pt), ("asym", asym)):
    ed, hh = mk(10); w = dlg.eigvals(mat(ed).toarray())
    for maxm in (20, 64):
        ch, h = mk(10); ch.setup_python(); ch.maxm = maxm; ch.set_hamiltonian(h)
        t0 = time.time(); e, psil, psir = ch.nhdmrg(); t = time.time()-t0
        x = psir.normalize(); b = x*complex(e)
        r = float(ch._session.residual_norm(h.to_terms(), x.cpp_handle, b.cpp_handle))
        print("  %-5s maxm=%d E=%+.8f%+.8fj dist=%.1e resid=%.1e time=%.1fs" % (name, maxm, e.real, e.imag, np.min(abs(w-e)), r, t))
        sys.stdout.flush()

print("=== (C) singular values of the back-transformed states (ED vectors, 10 sites)")
arnolditk.arnoldimode = "ED"
for name, mk in (("pt", pt), ("asym", asym)):
    ch, h = mk(10); hm = mat(ch); np.random.seed(1)
    e, wf = arpacktk.excited_states(ch, h, nwf=4, which="SR", recursive=True, maxiter=40, ncv=10)
    Q = np.array([x.v/np.linalg.norm(x.v) for x in wf]).T
    th, Y = np.linalg.eig(Q.conj().T@(hm@Q)); X = Q@Y; X /= np.linalg.norm(X, axis=0)
    print("  %-5s eigenvalues %s singular values %s" % (name, np.round(th, 5), np.round(np.linalg.svd(X, compute_uv=False), 3)))

print("=== (D) one-sided energy <r|H|r>/<r|r> of the nhdmrg() right state, against its biorthogonal energy")
for name, mk in (("pt", pt), ("asym", asym)):
    ed, hh = mk(10); w = dlg.eigvals(mat(ed).toarray())
    for maxm in (20, 64):
        ch, h = mk(10); ch.setup_python(); ch.maxm = maxm; ch.set_hamiltonian(h)
        e, psil, psir = ch.nhdmrg()
        x = psir.normalize(); e1 = x.aMb(h, x)
        b = x*complex(e1)
        r1 = float(ch._session.residual_norm(h.to_terms(), x.cpp_handle, b.cpp_handle))
        print("  %-5s maxm=%d biorthogonal E dist=%.1e, one-sided E dist=%.1e, residual with the one-sided E=%.1e" % (
            name, maxm, np.min(abs(w-e)), np.min(abs(w-e1)), r1))
        sys.stdout.flush()
