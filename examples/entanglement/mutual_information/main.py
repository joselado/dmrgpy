# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Mutual information I(A:B) = S_A + S_B - S_AB of a Heisenberg chain with
# four spins, the total correlation between two parts A and B. We take the
# two halves of the chain, and the two spins in the middle. The whole chain is
# in a pure state, S_AB = 0, so for the halves I = 2 S_A. We weaken the
# coupling in the middle and see how the correlations disappear.
import numpy as np
from dmrgpy import spinchain

n = 4 # number of sites

def get(c01):
    sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
    h = 0
    for i in range(n-1):
        c = 1.0
        if i == 1: c = c01 # coupling in the middle
        h = h + c*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1])
    sc.set_hamiltonian(h)
    sc.maxm = 20 # bond dimension
    sc.nsweeps = 10 # number of DMRG sweeps
    wf = sc.get_gs() # ground state
    halves = 2*wf.get_bond_entropy(1, 2) # cut between sites 1 and 2 (from 0)
    return halves, wf.get_mutual_information(1, 2)

cs = np.linspace(0., 1., 10) # coupling between the two halves
ss = np.array([get(c) for c in cs])

import matplotlib.pyplot as plt
plt.plot(cs, ss[:, 0], marker="o", label="two halves")
plt.plot(cs, ss[:, 1], marker="o", label="two middle spins")
plt.xlabel("coupling in the middle")
plt.ylabel("mutual information")
plt.legend()
plt.show()
