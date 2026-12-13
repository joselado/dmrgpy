# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Ground state energy of the S=1 bilinear-biquadratic chain
# H = sum_i S_i.S_{i+1} + 1/3 (S_i.S_{i+1})^2, the AKLT model.
# On an open chain its ground state energy is exactly -2/3 per bond,
# so we check DMRG and ED against -2/3 (L-1) for several lengths L.
# Note that the biquadratic term is the square of the full S_i.S_{i+1}.
import numpy as np
from dmrgpy import spinchain

Ls = range(3,9) # chain lengths
edmrg, eed = [], []
for L in Ls:
    sc = spinchain.Spin_Chain(["S=1" for i in range(L)]) # S=1 chain
    h = 0
    for i in range(L-1): # loop over bonds
        ss = sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        h = h + ss + 1./3.*ss*ss # bilinear and biquadratic
    sc.set_hamiltonian(h)
    sc.maxm = 20 # bond dimension
    sc.nsweeps = 10 # number of DMRG sweeps
    edmrg.append(sc.gs_energy(mode="DMRG"))
    eed.append(sc.gs_energy(mode="ED"))
eaklt = [-2./3.*(L-1) for L in Ls] # exact AKLT energy
print("Max difference to AKLT", np.max(np.abs(np.array(edmrg)-eaklt)))
assert np.max(np.abs(np.array(eed)-eaklt)) < 1e-6
assert np.max(np.abs(np.array(edmrg)-eaklt)) < 1e-5

import matplotlib.pyplot as plt
plt.plot(Ls, eaklt, linewidth=6, alpha=0.4, label="exact AKLT")
plt.plot(Ls, eed, "o", label="ED")
plt.plot(Ls, edmrg, "x", markersize=10, label="DMRG")
plt.xlabel("chain length L")
plt.ylabel("ground state energy")
plt.legend()
plt.show()
