"""Debug: the non-Hermitian CVM_explicit on v3 against "python"."""
import sys, warnings
import numpy as np
from dmrgpy import spinchain

warnings.simplefilter("ignore")


def chain(version, n=6):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h + 0.3*sc.Sz[0] + 0.3j*sc.Sz[0] + 0.2*sc.Sx[2])
    sc.maxm, sc.nsweeps, sc.cvm_maxm = 40, 12, 40
    sc.cvm_weight_tol = 1e-7
    return sc


es = np.linspace(0.2, 2.6, 4)
for v in ("python", 3):
    sc = chain(v)
    print(v, "E0", sc.gs_energy())
    _, y, rep = sc.get_dynamical_correlator(submode="CVM_explicit",
                                           name=(sc.Sz[1], sc.Sz[1]), es=es,
                                           delta=0.2, info=True)
    print(v, np.round(y, 6))
    print("  sweeps", rep["sweeps"], "at cap", rep["solves_at_cap"],
          "matvecs", rep["matvecs"], "change", rep["change"])
