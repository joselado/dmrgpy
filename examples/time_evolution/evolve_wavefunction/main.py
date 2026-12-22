# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Time evolution of a local spin flip in the S=1/2 Heisenberg chain. We
# raise the first spin of the ground state, |psi(0)> = S^+_0|GS>, and
# compute |psi(t)> = exp(iHt)|psi(0)>. We follow the overlap with the initial
# state and <Sz_0>(t). The magnetization starts at 1/2 on the first site
# and spreads into the chain.
import numpy as np
from dmrgpy import spinchain
from dmrgpy.timeevolution import imaginary_exponential # computes exp(iHt)|psi>

n = 4 # number of sites
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = 0 # Heisenberg Hamiltonian, H = sum_i S_i . S_{i+1}
for i in range(n-1):
    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
sc.set_hamiltonian(h)
sc.maxm = 20 # bond dimension
sc.nsweeps = 10 # number of DMRG sweeps

wf0 = sc.get_gs() # ground state
wf0 = ((sc.Sx[0] + 1j*sc.Sy[0])*wf0).normalize() # raise the first spin

ts = np.linspace(0.0, 6.0, 30) # times
wfs = imaginary_exponential(h, wf0, ts=ts)
overlaps = [abs(wf0.dot(wf)) for wf in wfs] # |<psi(0)|psi(t)>|
sz0 = [wf.dot(sc.Sz[0]*wf).real for wf in wfs] # <Sz_0>(t)

import matplotlib.pyplot as plt
plt.plot(ts, overlaps, "o-", label="|<psi(0)|psi(t)>|")
plt.plot(ts, sz0, "o-", label="<Sz_0>(t)")
plt.xlabel("time t")
plt.ylabel("overlap and magnetization")
plt.legend()
plt.show()
