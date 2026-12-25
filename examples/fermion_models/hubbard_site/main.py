# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# One Hubbard site in a small Zeeman field,
# H = (n_up-1/2)(n_dn-1/2) + 0.01 Sz. The ground state is one electron with
# spin down, and adding a spin up electron costs the energy 0.505.
# We compare DMRG with exact diagonalization (ED).
from dmrgpy import fermionchain
n = 1 # number of spinful fermionic sites
fc = fermionchain.Spinful_Fermionic_Chain(n, itensor_version="python") # v3 needs 3 sites, up and down are 2
h = (fc.Nup[0]-.5)*(fc.Ndn[0]-.5) # interaction
h = h + 1e-2*fc.Sz[0] # small Zeeman field
fc.set_hamiltonian(h)
print(fc.gs_energy(mode="DMRG"))
print(fc.gs_energy(mode="ED"))
print("Sz",fc.vev(fc.Sz[0],mode="DMRG"))
print("Sz",fc.vev(fc.Sz[0],mode="ED"))
delta = 0.1 # energy resolution (approximate)
name = (fc.C[0],fc.Cdag[0]) # add a spin up electron
(x,y) = fc.get_dynamical_correlator(delta=delta,name=name)
(x1,y1) = fc.get_dynamical_correlator(delta=delta,name=name,mode="ED",
        submode="INV")
import matplotlib.pyplot as plt
# plot the result
plt.plot(x,y.real,marker="o",label="DMRG")
plt.plot(x1,y1.real,marker="o",label="ED")
plt.xlabel("energy w")
plt.ylabel("S(w)")
plt.legend()
plt.show()
