# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Gaps of a chain of interacting spinless fermions at half filling,
# H = sum_i (Cdag_i C_{i+1} + h.c.) + V sum_i (N_i - 1/2)(N_{i+1} - 1/2).
# The many-body gap is E_1 - E_0, and the charge gap is the energy to add
# one fermion, E_0(N+1) - E_0(N). At large V the fermions order in one of
# two patterns, so the many-body gap closes and the charge gap grows.
import numpy as np
from dmrgpy import fermionchain

n = 6 # number of sites
vs = np.linspace(0., 6., 7) # interactions
gaps, cgaps = [], []
for v in vs:
    fc = fermionchain.Fermionic_Chain(n)
    h = 0
    for i in range(n-1): # hopping
        h = h + fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
    for i in range(n-1): # interaction
        h = h + v*(fc.N[i]-.5)*(fc.N[i+1]-.5)
    fc.set_hamiltonian(h)
    gaps.append(fc.get_gap())
    cgaps.append(fc.get_charge_gap(d=1)) # d is the number of added fermions
    print("V =", v, " many-body gap =", gaps[-1], " charge gap =", cgaps[-1])

import matplotlib.pyplot as plt
plt.plot(vs, gaps, "o-", label="many-body gap")
plt.plot(vs, cgaps, "s-", label="charge gap")
plt.xlabel("interaction V")
plt.ylabel("gap")
plt.legend()
plt.show()
