# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# The dynamical structure factor S(q, w) of three spins on a metal, by the
# NRG. The spins form a Heisenberg chain, and the last one is Kondo coupled
# to the metal. S(q, w) = (1/N) sum_ij cos(q (i - j)) chi''_ij(w)/pi sums
# the spectra of every spin and the cross spectra of every two of them.
# The odd chain has a doublet, which the metal screens at low energy.
import numpy as np
import matplotlib.pyplot as plt
from dmrgpy import nrgspectral, ysr

A = ysr.lambda_factor(4.0) # the coupling on the default mesh
es = np.logspace(-6, 0, 49) # positive energies
(es, cur, info) = nrgspectral.spin_correlations(es, ns=3, n=40, Js=0.05,
                                                JK=0.4*A, Lambda=4.0)
for i, j in sorted(cur):
    print("static chi", (i, j), "=", info["static"][(i, j)]["zz"])
qs = np.linspace(0.0, np.pi, 4) # wave vectors
S = nrgspectral.structure_factor(cur, qs)
for k, q in enumerate(qs):
    plt.semilogx(es, S["zz"][k], label="q = %.2f" % q)
plt.xlabel("w")
plt.ylabel("S(q, w), zz")
plt.legend()
plt.show()
