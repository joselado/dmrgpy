# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Density profile <N_i> of three bosonic sites with onsite repulsion U,
# H = sum_i (b_i^dagger b_{i+1} + h.c.) + U sum_i n_i^2.
# A larger U makes extra bosons costly, so the density drops. This is
# what cold-atom experiments measure with in situ imaging. The number of
# bosons is not fixed, and it has no bound at U = 0, so we take U > 0 and
# keep enough bosons per site. We use exact diagonalization.
import numpy as np
from dmrgpy import bosonchain

n = 3 # number of sites
Us = [0.2, 0.3, 0.4, 0.8] # onsite interaction
maxnb = 12 # states per site, 0 to 11 bosons

import matplotlib.pyplot as plt
for U in Us:
    bc = bosonchain.Bosonic_Chain(n, maxnb=[maxnb]*n)
    h = 0
    for i in range(n-1): # hopping
        h = h + bc.Adag[i]*bc.A[i+1] + bc.Adag[i+1]*bc.A[i]
    for i in range(n): # onsite repulsion
        h = h + U*bc.Adag[i]*bc.A[i]*bc.Adag[i]*bc.A[i]
    bc.set_hamiltonian(h)
    ds = [bc.vev(bc.N[i], mode="ED").real for i in range(n)]
    print("U =", U, " energy =", bc.gs_energy(mode="ED"))
    plt.plot(range(n), ds, "o-", label="U=%s" % U)
plt.xlabel("site i")
plt.ylabel("<N_i>")
plt.legend()
plt.show()
