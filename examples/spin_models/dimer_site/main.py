# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Two spinless fermionic levels without hopping, H = N_0 + N_1. The ground
# state is empty, with energy 0. Adding a fermion costs an energy 1, so
# the correlator of C_0 and Cdag_0 has a single peak at w = 1.
# We compare DMRG with exact diagonalization (ED).
from dmrgpy import fermionchain

n = 2 # number of spinless fermionic sites
fc = fermionchain.Fermionic_Chain(n) # create the chain
fc.setup_python() # DMRG of ITensor v3 needs at least 3 sites
h = fc.N[0] + fc.N[1]
fc.set_hamiltonian(h)
print("Energy", fc.gs_energy(mode="DMRG"), fc.gs_energy(mode="ED"))
print("N", fc.vev(fc.N[0], mode="DMRG"), fc.vev(fc.N[0], mode="ED"))

delta = 0.1 # broadening of the peaks
name = (fc.C[0], fc.Cdag[0])
(x, y) = fc.get_dynamical_correlator(delta=delta, name=name)
(x1, y1) = fc.get_dynamical_correlator(delta=delta, name=name, mode="ED", submode="INV")

import matplotlib.pyplot as plt
plt.plot(x, y.real, marker="o", label="DMRG")
plt.plot(x1, y1.real, marker="o", label="ED")
plt.xlabel("energy w")
plt.ylabel("A(w), first site")
plt.legend()
plt.show()
