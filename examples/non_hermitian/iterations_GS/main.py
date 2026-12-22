# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Ground state of a non-Hermitian Heisenberg chain with an imaginary field,
# H = sum_i S_i . S_{i+1} + 0.4 i sum_i Sz_i.
# The ground state is the level with the smallest real part. We compute it as a
# matrix product state, and see how the error of the energy goes down with the
# bond dimension. A bond dimension of 32 is exact for 10 sites. dmrgpy warns
# when the bond dimension is too small.
import numpy as np
from dmrgpy import spinchain

n = 10 # number of sites
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = 0
for i in range(n-1):
    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
for i in range(n):
    h = h + 1j*0.4*sc.Sz[i] # non-Hermitian part
sc.set_hamiltonian(h)
sc.nsweeps = 10 # number of DMRG sweeps
e0 = sc.gs_energy(mode="ED") # exact energy

ms = [4, 8, 16, 32] # bond dimensions
des = []
for m in ms:
    sc.maxm = m
    sc.set_hamiltonian(h) # solve again for each bond dimension
    e = sc.gs_energy(mode="DMRG")
    des.append(np.abs(e0-e))
    print("bond dimension =", m, "error =", des[-1])

import matplotlib.pyplot as plt
plt.plot(ms, des, "o-")
plt.yscale("log")
plt.xlabel("bond dimension")
plt.ylabel("energy error")
plt.show()
