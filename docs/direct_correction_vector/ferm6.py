"""The 6-site fermion chain of the tests: CVM_explicit at the default
cvm_weight_tol against ED, and at a tight one. python3 ferm6.py backend"""
import sys, warnings
import numpy as np
from dmrgpy import fermionchain

warnings.simplefilter("ignore")
v = sys.argv[1]
v = int(v) if v.isdigit() else v
n = 6
fc = fermionchain.Fermionic_Chain(n, itensor_version=v)
h = 0
for i in range(n-1):
    h = h + fc.Cdag[i]*fc.C[i+1] + 0.5*fc.N[i]*fc.N[i+1]
h = h + h.get_dagger()
for i in range(n):
    h = h + 0.2*(1 + 0.1*i)*fc.N[i]
fc.set_hamiltonian(h)
fc.maxm, fc.nsweeps, fc.cvm_maxm = 40, 12, 40
es = np.linspace(-2.0, 2.0, 5)
A, B = fc.Cdag[2], fc.C[2]
_, ref = fc.get_dynamical_correlator(mode="ED", submode="INV", name=(A, B),
                                     es=es, delta=0.2)
ref = np.real(np.asarray(ref))
print("ED      ", np.array2string(ref, precision=8))
for tol in (1e-2, 1e-7):
    fc.cvm_weight_tol = tol
    _, y, rep = fc.get_dynamical_correlator(submode="CVM_explicit", name=(A, B),
                                           es=es, delta=0.2, info=True)
    y = np.real(y)
    print("tol=%g" % tol, np.array2string(y, precision=8))
    print("   relative error", np.array2string(y/ref - 1, precision=2),
          "sweeps", rep["sweeps"], "change",
          ["%.1e" % c for c in rep["change"]])
