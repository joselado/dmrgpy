# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Time evolution of a wavefunction, |psi(t)> = exp(i H t)|psi(0)>, the sign
# that this function uses. exp(-i H t) gives the same entropy here, since
# H and |psi(0)> are real.
# We start from the Neel state of four spins, which is the ground state of a
# staggered field, and evolve it with the Heisenberg coupling.
# The entropy of the first site measures how it entangles with the rest.
import numpy as np
from dmrgpy import spinchain
from dmrgpy.timeevolution import imaginary_exponential as evolve

n = 4 # number of sites
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])

h0 = 0 # staggered field, to create the initial state
for i in range(n):
    h0 = h0 + (-1)**i*sc.Sz[i]
sc.set_hamiltonian(h0)
sc.maxm = 20 # bond dimension
sc.nsweeps = 10 # number of DMRG sweeps
wf0 = sc.get_gs() # initial state

h = 0 # Heisenberg Hamiltonian, to evolve the state
for i in range(n-1):
    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]

ts = np.linspace(0., 8., 40) # times
ss = [wf.get_site_entropy(0) for wf in evolve(h, wf0, ts=ts)]

import matplotlib.pyplot as plt
plt.plot(ts, ss, "o-")
plt.xlabel("time")
plt.ylabel("entropy of the first site")
plt.show()
