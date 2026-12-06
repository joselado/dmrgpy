# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Spin correlation <Sz_i Sz_{i+r}> in the S=1 Heisenberg chain (Haldane chain).
# The chain has a gap, so the correlation decays exponentially,
# |<Sz_i Sz_{i+r}>| ~ exp(-r/xi)/sqrt(r), with a correlation length xi = 6.03.
# An open S=1 chain has a free S=1/2 at each edge. We put S=1/2 spins at
# the two ends to screen them, so that the ground state is a single singlet.
import numpy as np
from dmrgpy import spinchain

n = 30 # number of sites
spins = ["S=1/2"] + ["S=1" for i in range(n-2)] + ["S=1/2"]
sc = spinchain.Spin_Chain(spins)

# Heisenberg Hamiltonian, H = sum_i S_i . S_{i+1}
h = 0
for i in range(n-1):
    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
sc.set_hamiltonian(h)
sc.maxm = 60 # bond dimension
sc.nsweeps = 20 # number of DMRG sweeps

i0 = 7 # first site, away from the edge
rs = range(1, n-2*i0) # distances
cs = [sc.vev(sc.Sz[i0]*sc.Sz[i0+r]).real for r in rs]
print("Correlation at r=1 and r=%d:" % rs[-1], cs[0], cs[-1])

import matplotlib.pyplot as plt
rs = np.array(rs)
plt.semilogy(rs, np.abs(cs), "o", markersize=8, label="DMRG")
plt.semilogy(rs, abs(cs[0])*np.exp(-(rs-1)/6.03)/np.sqrt(rs), "--",
             label="exp(-r/xi)/sqrt(r), xi = 6.03")
plt.xlabel("distance r")
plt.ylabel("|<Sz_i Sz_{i+r}>|")
plt.legend()
plt.show()
