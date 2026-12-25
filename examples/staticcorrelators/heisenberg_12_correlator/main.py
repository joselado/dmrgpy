# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Spin correlator <Sx_0 Sx_i> of the open S=1/2 Heisenberg chain with 100
# sites, between the first spin and spin i. The sign alternates
# (antiferromagnetic correlations) and the size decays with the distance.
from dmrgpy import spinchain
n = 100
spins = ["S=1/2" for i in range(n)] # spin 1/2 heisenberg chain
sc = spinchain.Spin_Chain(spins) # create the spin chain
h = 0
for i in range(n-1):
    h = h +sc.Sx[i]*sc.Sx[i+1]
    h = h +sc.Sy[i]*sc.Sy[i+1]
    h = h +sc.Sz[i]*sc.Sz[i+1]

sc.set_hamiltonian(h)
sxi = [sc.vev(sc.Sx[0]*sc.Sx[i]).real for i in range(n)]

import matplotlib.pyplot as plt

plt.plot(range(n),sxi,marker="o")
plt.xlabel("site i")
plt.ylabel("<Sx_0 Sx_i>")
plt.show()

