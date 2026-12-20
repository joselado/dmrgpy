# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# The Josephson current through an Anderson level between two
# superconductors, by the NRG. Each lead has the gap Delta and a phase, and
# the current from lead 1 into the level is I = (2e/hbar) dF/dphi, with phi
# the phase of lead 1. A level with U = 0 is a 0 junction: I > 0 for
# 0 < phi < pi. With a large U the level holds one electron, its ground
# state is a doublet and the current changes sign: a pi junction.
import numpy as np
import matplotlib.pyplot as plt
from dmrgpy import nrgspectral, nrgpairing

cu = np.kron([[0.0, 1.0], [0.0, 0.0]], np.eye(2)) # d_up on |n_up n_dn>
cd = np.kron(np.diag([1.0, -1.0]), [[0.0, 1.0], [0.0, 0.0]]) # d_dn
nu, nd = cu.T @ cu, cd.T @ cd
Delta, Gamma = 0.1, 0.03 # gap of both leads, width of the level from each
phases = np.linspace(0.0, np.pi, 7) # the current is odd in phi

for U in [0.0, 0.25]:
    H = -U/2*(nu + nd) + U*nu @ nd # the level at its symmetric point
    # the level couples to lead 0 (v) and to lead 1 (v2)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, [cu], [cd], v=0, v2=0, tips={"d": 0})
    st = nrgspectral.fermion_impurity_shell(E, F, ops, parity=True)
    # one twisted mesh (nz=1) to keep it short; the default nz=2 is closer to the continuum
    (ph, I, info) = nrgpairing.josephson_current(st, (Delta, Delta), (Gamma, Gamma), phases,
                                                 nz=1, D=1.0, info=True)
    print("U =", U, " parity of the ground state:", info["parity"][0])
    if U == 0.0:
        assert np.all(I[1:-1] > 0.0) # 0 junction
    else:
        assert np.all(I[1:-1] < 0.0) # pi junction
    plt.plot(ph, I, "o-", linewidth=2, label="U = %g" % U)
plt.axhline(0.0, color="k", linewidth=0.5)
plt.xlabel("phase difference phi")
plt.ylabel("dF/dphi, the current in units of 2e/hbar")
plt.legend()
plt.show()
