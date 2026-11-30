"""The non-Hermitian correlators of three submodes on one chain, ED: the
4-site non-reciprocal chain, pair (c_0, c^dag_2), delta=0.3. The exact sum
with the conjugate of the right ground state as bra (what CVM and EX
compute), the exact sum with the left ground state as bra (what the guide
writes), and the non-Hermitian KPM at E_max=20 and three moment counts."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../src"))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../../tests"))
import warnings
warnings.simplefilter("ignore")
import numpy as np, scipy.linalg as dlg
from dmrgpy.algebra import algebra
from test_block_davidson import nonreciprocal_chain, dense

es = np.linspace(-1., 8., 60)
delta = 0.3
ch, h = nonreciprocal_chain(4)
ch.mode = "ED"
ch.set_hamiltonian(h)
A, B = ch.C[0], ch.Cdag[2]
w, VL, VR = dlg.eig(dense(ch, h), left=True, right=True)
k0 = algebra.eigen_order(w)[0]
r0 = VR[:, k0] / np.linalg.norm(VR[:, k0])
l0 = VL[:, k0] / np.conj(np.vdot(VL[:, k0], r0))
ed = ch.get_ED_obj()
def mat(op):
    m = ed.MO2matrix(op)
    return m.toarray() if hasattr(m, "toarray") else np.asarray(m)
Lb = VL.conj().T
Lb = Lb / np.diag(Lb @ VR)[:, None]
b = Lb @ (mat(B) @ r0)
def exact(bra):
    a = (bra.conj() @ mat(A)) @ VR
    G = lambda d: np.array([np.sum(a * b / (x + w[k0] + 1j * d - w)) for x in es])
    return 1j * (G(delta) - G(-delta)) / (2 * np.pi)
yR, yL = exact(r0), exact(l0)
_, ycvm = ch.get_dynamical_correlator(submode="CVM", name=(A, B), es=es, delta=delta)
_, yex = ch.get_dynamical_correlator(submode="EX", name=(A, B), es=es, delta=delta, nex=16)
print("max |conj(right) bra| %.3f, max |left bra| %.3f, max difference %.3f"
      % (np.abs(yR).max(), np.abs(yL).max(), np.abs(yR - yL).max()))
print("CVM against the conj(right) bra %.1e, EX %.1e" % (np.abs(ycvm - yR).max(), np.abs(np.asarray(yex) - yR).max()))
for n in (50, 100, 200):
    _, y = ch.get_dynamical_correlator(submode="KPM", name=(A, B), es=es, delta=delta, E_max=20, n=n)
    y = np.asarray(y)
    print("KPM E_max=20 n=%d: max |KPM| %.3g, max |KPM - left bra| %.3g" % (n, np.abs(y).max(), np.abs(y - yL).max()))
