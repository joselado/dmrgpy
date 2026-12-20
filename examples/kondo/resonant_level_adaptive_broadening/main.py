# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# A resonant level at eps_d = -50 Gamma below the Fermi level, by the NRG.
# Its spectral function is a Lorentzian of half width Gamma at eps_d,
# which STM measures as a peak in dI/dV. The fixed kernel gives every pole
# the width b|w|, here 7 Gamma, and smears the peak. Adaptive broadening
# narrows the poles that do not move with the twist of the mesh.
import numpy as np
from dmrgpy import nrgspectral

ed, Gamma = -0.05, 1e-3 # level energy and half width, band [-1, 1]
a, Z = np.array([[0.0, 1.0], [0.0, 0.0]]), np.diag([1.0, -1.0])
cu, cd = np.kron(a, np.eye(2)), np.kron(Z, a) # d_up and d_dn
H = ed*(cu.T @ cu + cd.T @ cd) # a free level, U = 0
blocks = nrgspectral.dense_cluster_blocks(H, [cu], [cd])
start = nrgspectral.fermion_impurity_shell(*blocks)

es = np.linspace(ed - 6*Gamma, ed + 6*Gamma, 200) # biases
nrg = dict(Lambda=2.0, n=40, nz=16, b=0.15, keep=2000) # the defaults
A = {}
for ad in [False, True]: # fixed kernel, adaptive broadening (the default)
    (e, out, info) = nrgspectral.impurity_didv(es, start, Gamma, 0.0, D=1.0,
                                               spin_factor=1.0, adaptive=ad,
                                               **nrg)
    A[ad] = out["d_up"]

# the exact spectral function of the level on the flat band
shift = Gamma/np.pi*np.log(np.abs((1 + es)/(1 - es)))
exact = Gamma/np.pi/((es - ed - shift)**2 + Gamma**2)
for ad in [False, True]:
    print("adaptive", ad, "peak over the exact one", max(A[ad])/max(exact))
assert np.linalg.norm(A[True] - exact) < np.linalg.norm(A[False] - exact)

import matplotlib.pyplot as plt
plt.plot(es/Gamma, exact, linewidth=4, label="exact")
plt.plot(es/Gamma, A[False], "--", linewidth=2, label="fixed kernel")
plt.plot(es/Gamma, A[True], "--", linewidth=2, label="adaptive broadening")
plt.xlabel("energy w/Gamma")
plt.ylabel("A(w)")
plt.legend()
plt.show()
