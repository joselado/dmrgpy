# Run from this folder, one process, BLAS at one thread, this checkout first:
#   MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONPATH=<repo>/src python3 baseline_mps.py
# See docs/nh_eigensolver_plan.md, "What was measured".
# Baseline of the IRAM port on MPS vectors ("python" backend): Ritz bound against the
# true residual, and the states of get_excited_states(n=3) on a non-Hermitian chain.
import sys, time
import numpy as np, scipy.linalg as dlg
from dmrgpy import spinchain, fermionchain
from dmrgpy.algebra import arpacktk, algebra

def pt(n, g=0.3):
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = 0
    for i in range(n-1): h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
    for i in range(n): h = h + 1j*g*(-1)**i*sc.Sz[i]
    return sc, h

def asym(n, tr=1.0, tl=0.6, gamma=0.7):
    fc = fermionchain.Fermionic_Chain(n)
    h = 0
    for i in range(n-1): h = h + tr*fc.Cdag[i]*fc.C[i+1] + tl*fc.Cdag[i+1]*fc.C[i]
    for i in range(n): h = h + 1j*gamma*(-1)**i*fc.N[i]
    for i in range(n-1): h = h + 0.5*(fc.N[i]-0.5)*(fc.N[i+1]-0.5)
    return fc, h

nop = [0]
bounds_log = []
_hr = arpacktk.hessenberg_ritz
def hr(H, rnorm):
    out = _hr(H, rnorm); bounds_log.append((out[0].copy(), out[1].copy())); return out
arpacktk.hessenberg_ritz = hr

n = 10
MAXM = int(sys.argv[1]) if len(sys.argv) > 1 else 40
for model in ("pt", "asym"):
    ch, h = (pt if model=="pt" else asym)(n)
    ch.setup_python(); ch.maxm = MAXM; ch.set_hamiltonian(h)
    # the chain's maxm reaches the session only through set_sweep_params, which
    # nothing on the path of arpacktk.excited_states calls: send it here
    ch._session.set_sweep_params(ch.maxm, ch.nsweeps, ch.cutoff, ch.noise)
    ed, hh = (pt if model=="pt" else asym)(n); ed.set_hamiltonian(hh)
    w = dlg.eigvals(ed.get_ED_obj().get_hamiltonian().toarray()); w = w[algebra.eigen_order(w)]
    print("== %s n=%d chain maxm=%d session maxm=%d cutoff=%g exact lowest 6:" % (model, n, ch.maxm, ch._session.maxm, ch._session.cutoff), np.round(w[:6], 6)); sys.stdout.flush()
    M = ch.toMPO(h, mode="DMRG")
    def resid(e, wf):
        # the session's untruncated residual ||H x - e x||, as check_bicgstab reads it
        wf = wf.normalize(); b = wf*complex(e)
        return float(ch._session.residual_norm(h.to_terms(), wf.cpp_handle, b.cpp_handle))
    for nev, rec in [(1, True), (3, True), (3, False)]:
        bounds_log.clear(); t0 = time.time(); np.random.seed(2)
        try:
            e, wf = arpacktk.excited_states(ch, h, nwf=nev, which="SR", recursive=rec, maxiter=40, ncv=10)
            print("      session maxm after the search: %d" % ch._session.maxm)
        except Exception as ex:
            print("   nev=%d recursive=%s failed: %s" % (nev, rec, repr(ex)[:300])); continue
        t = time.time()-t0
        ritz, bnd = bounds_log[-1]
        print("   nev=%d recursive=%s time=%.0fs restarts logged=%d, last Ritz bounds (smallest 3): %s" % (nev, rec, t, len(bounds_log), np.sort(bnd)[:3]))
        for k in range(len(wf)):
            print("      k=%d E=%+.8f%+.8fj dist=%.1e true resid=%.1e" % (k, e[k].real, e[k].imag, np.min(np.abs(w-e[k])), resid(e[k], wf[k])))
        if len(wf) > 1:
            print("      max|<i|j>| = %.2e" % max(abs(wf[i].dot(wf[j])) for i in range(len(wf)) for j in range(i)))
        sys.stdout.flush()
