# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Selecting a total spin sector with a non-Hermitian term. We add the
# imaginary term i(S^2 - S0(S0+1)) to the Heisenberg chain, with S^2 the
# total spin operator. It commutes with H, so the real part of each energy
# stays the same, and the imaginary part is zero only for the states with
# S=S0. The lowest real energy is then the lowest state of that sector.
import numpy as np
from dmrgpy import spinchain

n = 4 # number of sites
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])

# Heisenberg Hamiltonian, H = sum_i S_i . S_{i+1}
h = 0
for i in range(n-1):
    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
s2 = sum(sc.Sx)*sum(sc.Sx) + sum(sc.Sy)*sum(sc.Sy) + sum(sc.Sz)*sum(sc.Sz)

import matplotlib.pyplot as plt
for S0, marker in [(0., "o"), (1., "s"), (2., "^")]: # total spin S0
    sc.set_hamiltonian(h + 1j*(s2 - S0*(S0+1.))) # non-Hermitian Hamiltonian
    es, wfs = sc.get_excited_states(n=16, mode="ED") # all the states
    k = np.where(np.abs(es.imag) < 1e-6)[0] # the states with a real energy
    k = k[np.argmin(es[k].real)] # the lowest one of them
    ss = wfs[k].dot(s2*wfs[k]).real # S(S+1) of this state
    print("S0 =", S0, " energy =", es[k].real, " S(S+1) =", ss)
    assert abs(ss - S0*(S0+1.)) < 1e-6
    plt.plot(es.real, es.imag, marker, label="S0 = %d" % S0)
plt.axhline(0, color="black", linestyle="--")
plt.xlabel("Re E")
plt.ylabel("Im E")
plt.legend()
plt.show()
