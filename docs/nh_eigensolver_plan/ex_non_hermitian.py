"""submode="EX" on a non-Hermitian H, the item outside the phases of the
plan: the correlator of the EX route against the exact Lehmann sum of the
house convention, <GS|A (z-H)^-1 B|GS> with <GS| the conjugate of the right
ground state, z = w + E0 + i delta, i (G(+delta) - G(-delta)) / (2 pi). The
chain is the non-reciprocal fermion chain at 6 sites, EX on ED vectors
(mode="ED") with nex = 64, the whole Fock space, so that the EX sum has to
be exact."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../src"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../tests"))
import warnings
import numpy as np, scipy.linalg as dlg
from dmrgpy.algebra import algebra
from test_block_davidson import nonreciprocal_chain, dense

n = 6
es = np.linspace(-1., 8., 200)
delta = 0.2
ch, h = nonreciprocal_chain(n)
A = dense(ch, h)
w, VL, VR = dlg.eig(A, left=True, right=True)
k0 = algebra.eigen_order(w)[0]
e0, r0 = w[k0], VR[:, k0] / np.linalg.norm(VR[:, k0])
ed = ch.get_ED_obj()
Am = np.asarray(ed.MO2matrix(ch.C[2]).todense()) if hasattr(ed.MO2matrix(ch.C[2]), "todense") else ed.MO2matrix(ch.C[2])
Bm = np.asarray(ed.MO2matrix(ch.Cdag[2]).todense()) if hasattr(ed.MO2matrix(ch.Cdag[2]), "todense") else ed.MO2matrix(ch.Cdag[2])
# exact: sum_n <r0|A|R_n><L_n|B|r0>/(z - E_n), with <L_n|R_m> = delta_nm
Lb = VL.conj().T
Lb = Lb / np.diag(Lb @ VR)[:, None]
a = (r0.conj() @ Am) @ VR
b = Lb @ (Bm @ r0)
def G(d): return np.array([np.sum(a * b / (x + e0 + 1j * d - w)) for x in es])
ref = 1j * (G(delta) - G(-delta)) / (2 * np.pi)
print("E0", e0, "peak of |reference|", np.abs(ref).max())
# the exact sum restricted to the 20 lowest levels, with their true left
# states: what EX with nex=20 would give with true left states
low = algebra.eigen_order(w)[:20]
def G20(d): return np.array([np.sum(a[low] * b[low] / (x + e0 + 1j * d - w[low])) for x in es])
ref20 = 1j * (G20(delta) - G20(-delta)) / (2 * np.pi)
print("exact sum over the 20 lowest levels, true left states: max |. - exact| %.3e"
      % np.abs(ref20 - ref).max())
for label, setup in [("ED", lambda c: setattr(c, "mode", "ED"))]:
    c, hh = nonreciprocal_chain(n)
    setup(c)
    c.set_hamiltonian(hh)
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        try:
            x, y = c.get_dynamical_correlator(submode="EX", name=(c.C[2], c.Cdag[2]),
                    es=es, delta=delta, nex=64)
            print(label, "max |EX - exact| %.3e" % np.abs(y - ref).max(),
                  "at w = %.2f" % es[np.argmax(np.abs(y - ref))])
        except Exception as ex:
            print(label, "raised:", type(ex).__name__, str(ex)[:200])
    for m in ws[:3]: print("   warning:", str(m.message)[:160])
# the reference itself against the non-Hermitian CVM of the library, which
# inverts (z-H) on ED vectors
c, hh = nonreciprocal_chain(n)
c.mode = "ED"
c.set_hamiltonian(hh)
x, y = c.get_dynamical_correlator(submode="CVM", name=(c.C[2], c.Cdag[2]), es=es, delta=delta)
print("CVM on ED: max |CVM - exact| %.3e" % np.abs(y - ref).max())
# nex=20, the default, on ED and on "python" MPS at maxm=64: the basis is
# then the 20 lowest levels of the Fock space, so the sum misses the
# weight of B|GS> outside them, the same on both
for label, setup in [("ED nex=20", lambda c: setattr(c, "mode", "ED")),
                     ("python nex=20", lambda c: (c.setup_python(), setattr(c, "maxm", 64)))]:
    c, hh = nonreciprocal_chain(n)
    setup(c)
    c.set_hamiltonian(hh)
    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        x, y = c.get_dynamical_correlator(submode="EX", name=(c.C[2], c.Cdag[2]),
                es=es, delta=delta, nex=20)
    print(label, "max |EX - exact| %.3e" % np.abs(y - ref).max())
    exw = [m for m in ws if "submode='EX'" in str(m.message)]
    print("   %d warnings of the excited-state search" % (len(ws) - len(exw)))
    for m in exw: print("   warning:", str(m.message)[:200])
