# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# One spinful level with s-wave pairing, H = Cup Cdn + h.c. The ground
# state mixes the empty and the doubly occupied level, with energy -1, and
# the states with one electron have energy 0. Adding an electron then
# gives a single peak at w = 1. We compare DMRG with exact diagonalization.
from dmrgpy import fermionchain

fc = fermionchain.Spinful_Fermionic_Chain(1) # one level, two spinless sites
fc.setup_python() # DMRG of ITensor v3 needs at least 3 sites
h = fc.Cup[0]*fc.Cdn[0]
h = h + h.get_dagger()
fc.set_hamiltonian(h)
print("Lowest energies", fc.get_excited(n=2, mode="ED"))
print("Energy", fc.gs_energy(mode="DMRG"), fc.gs_energy(mode="ED"))
print("Sz", fc.vev(fc.Sz[0], mode="DMRG"), fc.vev(fc.Sz[0], mode="ED"))

delta = 0.1 # broadening of the peaks
name = (fc.Cup[0], fc.Cdagup[0])
(x, y) = fc.get_dynamical_correlator(delta=delta, name=name)
(x1, y1) = fc.get_dynamical_correlator(delta=delta, name=name, mode="ED", submode="INV")

import matplotlib.pyplot as plt
plt.plot(x, y.real, marker="o", label="DMRG")
plt.plot(x1, y1.real, marker="o", label="ED")
plt.xlabel("energy w")
plt.ylabel("A(w)")
plt.legend()
plt.show()
