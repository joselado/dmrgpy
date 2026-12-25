# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Correlator <Sx_i Sx_{i+1}> on every bond of an open S=1/2 Heisenberg chain.
# The open ends make the bonds alternate between strong and weak.
from dmrgpy import spinchain
n = 10
spins = ["S=1/2" for i in range(n)]
sc = spinchain.Spin_Chain(spins) # create the chain
h = 0
for i in range(n-1): 
    h = h + sc.Sx[i]*sc.Sx[i+1]
    h = h + sc.Sy[i]*sc.Sy[i+1]
    h = h + sc.Sz[i]*sc.Sz[i+1]
sc.set_hamiltonian(h)
pairs = [sc.Sx[i]*sc.Sx[i+1] for i in range(n-1)] # correlators
sc.gs_energy() # compute the ground state
cs = [sc.vev(p).real for p in pairs] # compute the correlator between these sites
import matplotlib.pyplot as plt
plt.plot(range(len(cs)),cs,marker="o") # correlator using DMRG
plt.xlabel("bond i")
plt.ylabel("<Sx_i Sx_{i+1}>")
plt.show()











