# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Total spin <S^2> = S(S+1) of a Heisenberg chain with five spins S=1 and one
# spin S=1/2 at the end, in a magnetic field B. Without field the ground
# state has S=1/2. The field raises S in steps of one, up to 11/2, where all
# the spins are parallel. We compare DMRG with exact diagonalization (ED).
import numpy as np
from dmrgpy import spinchain

ns = 6 # number of sites
sc = spinchain.Spin_Chain(["S=1" for i in range(ns-1)]+["S=1/2"])
sc.maxm = 40 # bond dimension
sc.nsweeps = 60 # many sweeps, since levels cross in the field
h = 0
for i in range(ns-1): # Heisenberg Hamiltonian
    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
Mx, My, Mz = sum(sc.Sx), sum(sc.Sy), sum(sc.Sz) # total spin components
S2 = Mx*Mx + My*My + Mz*Mz

bs = np.linspace(0.1, 4.6, 16) # magnetic fields
s2, s2ed = [], []
for b in bs:
    sc.set_hamiltonian(h + b*Mz)
    s2.append(sc.vev(S2, mode="DMRG").real)
    s2ed.append(sc.vev(S2, mode="ED").real)
print("S(S+1) DMRG", np.round(s2, 4))
print("S(S+1) ED  ", np.round(s2ed, 4))

import matplotlib.pyplot as plt
plt.plot(bs, s2ed, "o", markersize=10, label="ED")
plt.plot(bs, s2, "x", markersize=8, label="DMRG")
plt.xlabel("magnetic field B")
plt.ylabel("S(S+1)")
plt.legend()
plt.show()
