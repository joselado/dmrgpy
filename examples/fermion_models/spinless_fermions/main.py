# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Ground state energy of spinless fermions with a pairing on every bond,
# H = sum_i c_i c_{i+1} + h.c. The pairing does not conserve the number of
# particles. We compare DMRG with exact diagonalization (ED). Note that the
# default DMRG needs at least 3 sites, a shorter chain is solved with ED.
import numpy as np
import matplotlib.pyplot as plt
from dmrgpy import fermionchain

ns = [4, 6, 8, 10] # chain lengths
e0, e1 = [], []
for n in ns:
    fc = fermionchain.Fermionic_Chain(n) # create the chain
    fc.maxm = 40 # bond dimension
    fc.nsweeps = 10 # number of DMRG sweeps
    h = 0
    for i in range(n-1):
        h = h + fc.C[i]*fc.C[i+1]
    h = h + h.get_dagger()
    fc.set_hamiltonian(h)
    e0.append(fc.gs_energy(mode="ED")) # energy with exact diagonalization
    e1.append(fc.gs_energy(mode="DMRG")) # energy with DMRG
print("Max difference DMRG-ED =", np.max(np.abs(np.array(e0)-np.array(e1))))

plt.plot(ns, e0, linewidth=4, label="ED")
plt.plot(ns, e1, "o--", label="DMRG")
plt.xlabel("number of sites n")
plt.ylabel("ground state energy")
plt.legend()
plt.show()
