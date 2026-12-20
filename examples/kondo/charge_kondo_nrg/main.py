# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# The charge Kondo effect of an Anderson level with an attractive U, by the
# NRG. The empty and the doubly occupied level act as a pseudospin,
# eta^z = (n - 1)/2, and the metal screens it as it screens a spin. Turning
# the down spin into a hole maps this level to a repulsive level at -U, so
# the charge spectrum at U < 0 is the spin spectrum at -U. Moving the level
# away from ed = -U/2 acts on the pseudospin as a field.
import numpy as np
import matplotlib.pyplot as plt
from dmrgpy import nrgspectral

cu = np.kron([[0.0, 1.0], [0.0, 0.0]], np.eye(2)) # d_up on |n_up n_dn>
cd = np.kron(np.diag([1.0, -1.0]), [[0.0, 1.0], [0.0, 0.0]]) # d_dn
nu, nd = cu.T @ cu, cd.T @ cd
Gamma, U = 0.05, 0.5 # half width of the level and size of U
es = np.logspace(-7, 0, 57) # positive energies
kw = dict(D=1.0, Lambda=4.0, nz=8, b=0.3, keep=400)

# the spin of the repulsive level, at ed = -U/2
E, F, ops = nrgspectral.dense_cluster_blocks(-U/2*(nu + nd) + U*nu @ nd, [cu], [cd], v=0, spins={"d": 0})
st = nrgspectral.fermion_impurity_shell(E, F, spins=ops)
(e, spin, info) = nrgspectral.impurity_spin_spectrum(es, st, Gamma, 0.0, **kw)
plt.loglog(es, spin["d"]["zz"], "k", linewidth=4, label="spin, U = %g" % U)

# the charge of the attractive level, at and away from ed = -U/2
for ed in [U/2, U/2 + 0.002]:
    E, F, ops = nrgspectral.dense_cluster_blocks(ed*(nu + nd) - U*nu @ nd, [cu], [cd], v=0, charges={"d": 0})
    st = nrgspectral.fermion_impurity_shell(E, F, charges=ops)
    (e, eta, info) = nrgspectral.impurity_charge_spectrum(es, st, Gamma, 0.0, **kw)
    plt.loglog(es, eta["d"]["zz"], "--", linewidth=2, label="charge, U = %g, ed = %g" % (-U, ed))
    if ed == U/2:
        diff = np.max(np.abs(eta["d"]["zz"] - spin["d"]["zz"]))
        print("Max difference charge (U<0) and spin (U>0):", diff)
        assert diff < 1e-8*np.max(spin["d"]["zz"])
plt.xlabel("w")
plt.ylabel("chi''(w)/pi")
plt.legend()
plt.show()
