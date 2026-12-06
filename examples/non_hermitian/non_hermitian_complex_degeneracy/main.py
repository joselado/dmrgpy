# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

import numpy as np
from dmrgpy import spinchain

def get(tol):
    n = 2
    spins = ["S=1/2" for i in range(n)] # spin 1/2 heisenberg chain
    sc = spinchain.Spin_Chain(spins) # create the spin chain
    h = 0
    for i in range(n-1):
        h = h +sc.Sx[i]*sc.Sx[i+1]
        h = h +sc.Sy[i]*sc.Sy[i+1]
        h = h +sc.Sz[i]*sc.Sz[i+1]
    H = -h - 1j*h # degeneracy
    sc.set_hamiltonian(H) # set Hamiltonian
    return sc.get_gs_degeneracy(mode="ED",dmode="complex",tol=tol)

tols = np.linspace(1e-3,0.3,30) # window relative to the energy per site
degs = [get(tol) for tol in tols]

import matplotlib.pyplot as plt

plt.plot(tols,degs)
plt.xlabel("Relative window tol")
plt.ylabel("Degeneracy")
plt.ylim([0,max(degs)+1])
plt.show()


