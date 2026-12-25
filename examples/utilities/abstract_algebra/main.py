# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Many-body states and operators behave as vectors and matrices. We
# build a random state |2>, multiply it by a complex number, sum states,
# apply the Heisenberg Hamiltonian H and compute overlaps <2|H|2>.
# In a random state it is a random number of either sign, far above the
# ground state energy, which goes down linearly with the number of sites.
import numpy as np
from dmrgpy import spinchain

def overlap(n):
    sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    psi1 = sc.random_state(mode="MPS") # random state |1>
    psi2 = sc.random_state(mode="MPS") # random state |2>
    psi3 = (0.3+0.1j)*psi2 # |3> = z |2>
    psi4 = h*psi2 # |4> = H |2>
    psi5 = psi2 + psi4 # |5> = |2> + |4>
    sc.set_hamiltonian(h)
    return psi2.dot(psi4).real, sc.gs_energy() # <2|H|2> and ground state energy

print("Overlap <2|H|2> for n = 6:", overlap(6)[0])
ns = range(4, 13, 2) # chain lengths
out = np.array([overlap(n) for n in ns])

import matplotlib.pyplot as plt
plt.plot(ns, out[:, 0], "o-", label="random state, <2|H|2>")
plt.plot(ns, out[:, 1], "s-", label="ground state")
plt.xlabel("number of sites n")
plt.ylabel("energy")
plt.legend()
plt.show()
