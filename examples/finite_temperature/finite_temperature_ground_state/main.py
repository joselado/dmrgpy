# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Energy <H> of a S=1/2 Heisenberg chain at temperature T. The thermal
# state is written as a pure state of the chain and an auxiliary copy of
# it. At low T the energy goes to the ground state energy. We compare with
# the Boltzmann average over all the eigenvalues of H.
import numpy as np
from dmrgpy import spinchain, thermal

n = 4 # number of sites

def heisenberg(sc): # H = sum_i S_i . S_{i+1}
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    return h

sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
es = np.linalg.eigvalsh(np.array(sc.get_full_matrix(heisenberg(sc)).todense()))

tc = thermal.Thermal_Spin_Chain(["S=1/2" for i in range(n)], mode="ED")
h = heisenberg(tc)
tc.set_hamiltonian(h)
ts = [0.01, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0] # temperatures
e1, e2 = [], []
for T in ts:
    tc.T = T
    wf = tc.get_gs() # purified thermal state
    e1.append(wf.dot(h*wf).real)
    p = np.exp(-(es-es[0])/T) # Boltzmann weights
    e2.append(np.sum(p*es)/np.sum(p))
print("Max difference =", np.max(np.abs(np.array(e1)-e2)))

import matplotlib.pyplot as plt
plt.plot(ts, e2, linewidth=4, label="Boltzmann average")
plt.plot(ts, e1, "o", label="thermal state")
plt.axhline(es[0], color="gray", linestyle="--", label="ground state")
plt.xlabel("temperature T")
plt.ylabel("energy <H>")
plt.legend()
plt.show()
