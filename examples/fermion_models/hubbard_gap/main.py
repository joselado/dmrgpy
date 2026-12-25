# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Charge gap of the Hubbard chain at half filling, as a function of U,
# H = sum_{i,s} c^+_{i,s} c_{i+1,s} + h.c. + U/2 sum_i (n_i - 1)^2.
# For U>0 a Mott gap opens, which transport or tunneling spectroscopy measures.
# The gap is E(N+1) + E(N-1) - 2 E(N), computed with DMRG. At U=0 it is
# the level spacing of the short chain. Note that get_gap() is another
# quantity, the lowest excitation, which at large U is a spin excitation.
import numpy as np
from dmrgpy import fermionchain

ns = 6 # number of spinful sites

def gap(U):
    fc = fermionchain.Fermionic_Chain(2*ns) # sites 2*i and 2*i+1 are spin up and down
    h = 0
    for i in range(ns-1):
        for s in range(2):
            h = h + fc.Cdag[2*i+s]*fc.C[2*(i+1)+s]
    h = h + h.get_dagger()
    for i in range(ns):
        d = fc.N[2*i] + fc.N[2*i+1]
        h = h + U/2*(d*d - 2*d) # Hubbard term, U n_up n_dn - U/2 n
    fc.set_hamiltonian(h)
    fc.maxm = 64 # bond dimension
    fc.nsweeps = 20 # number of DMRG sweeps
    # energies to add and to remove one electron, E(N+1)-E(N) and E(N-1)-E(N)
    return fc.get_charge_gap(d=1) + fc.get_charge_gap(d=-1)

us = np.linspace(0.0, 10.0, 6)
gs = [gap(u) for u in us]
print("U =", us, "charge gap =", np.round(gs, 4))

import matplotlib.pyplot as plt
plt.plot(us, gs, marker="o")
plt.xlabel("Hubbard U")
plt.ylabel("charge gap")
plt.show()
