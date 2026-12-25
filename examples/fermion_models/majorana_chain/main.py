# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Ground state energy of a chain of n interacting Majorana modes,
# H = i sum_i t_i G_i G_{i+1} + g sum_i G_i G_{i+1} G_{i+2} G_{i+3},
# with random couplings t_i. Two Majorana modes make one fermion, and
# G_i^2 = 1/2. We compare DMRG with exact diagonalization (ED).
import numpy as np
from dmrgpy import fermionchain

g = 0.5 # interaction
ns = [6, 8, 10, 12] # number of Majorana modes
edmrg, eed = [], []
for n in ns:
    np.random.seed(1) # same random numbers in every run
    fc = fermionchain.Majorana_Chain(n)
    G = fc.G # Majorana operators
    h = 0
    for i in range(n-1): # hopping between neighboring modes
        h = h + 1j*np.random.random()*G[i]*G[i+1]
    for i in range(n-3): # interaction of four modes
        h = h + g*G[i]*G[i+1]*G[i+2]*G[i+3]
    fc.set_hamiltonian(h)
    fc.maxm = 20 # bond dimension
    fc.nsweeps = 20 # number of DMRG sweeps
    edmrg.append(fc.gs_energy(mode="DMRG"))
    eed.append(fc.gs_energy(mode="ED"))
print("Max difference DMRG-ED =", np.max(np.abs(np.array(edmrg)-eed)))

import matplotlib.pyplot as plt
plt.plot(ns, eed, linewidth=4, label="ED")
plt.plot(ns, edmrg, "--", linewidth=2, label="DMRG")
plt.xlabel("number of Majorana modes")
plt.ylabel("ground state energy")
plt.legend()
plt.show()
