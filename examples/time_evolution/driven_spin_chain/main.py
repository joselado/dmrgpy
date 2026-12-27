# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# Spin resonance of a Heisenberg chain. The spins point along a field B, and
# a small field b that oscillates at the frequency w is applied along x,
#    H(t) = sum_i S_i . S_{i+1} - B Mz + 2 b cos(w t) Mx.
# At resonance, w = B, the magnetization turns over with the frequency b (Rabi
# oscillations). The exchange does not change it, since it conserves the
# total spin. Away from resonance the spins turn only in part.
import numpy as np
from dmrgpy import spinchain, timedependent

n = 10 # number of sites
B, b = 4.0, 0.3 # static field and drive
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
Mx, Mz = sum(sc.Sx), sum(sc.Sz)
h = -B*Mz
for i in range(n-1):
    h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
sc.maxm = 20 # bond dimension
sc.nsweeps = 10 # number of DMRG sweeps
sc.set_hamiltonian(h)
wf = sc.get_gs() # all the spins along the field

import matplotlib.pyplot as plt
for w in [B, B + 0.6]: # at resonance, and away from it
    drive = lambda t: h + 2*b*np.cos(w*t)*Mx
    (ts, mz) = timedependent.evolve_and_measure(sc, operator=Mz, h=drive,
                                                nt=250, dt=0.05, wf=wf)
    plt.plot(ts, np.real(mz)/n, label="w = "+str(w))
plt.plot(ts, 0.5*np.cos(b*ts), "--", label="Rabi oscillation, w = B")
plt.xlabel("time t")
plt.ylabel("magnetization per site")
plt.legend()
plt.show()
