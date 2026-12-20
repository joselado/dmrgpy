# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# STM spectrum dI/dV of a spin 1/2 on a superconductor with gap Delta, by
# the numerical renormalization group (NRG). The Kondo coupling J binds a
# Yu-Shiba-Rusinov (YSR) state, two lines at eV = +-E_YSR inside the gap,
# E_YSR = |E_odd - E_even|, with the continuum above Delta. As J grows the
# ground state changes from a free doublet to a screened singlet, E_YSR
# goes through zero, and the stronger line changes side.
import numpy as np
from dmrgpy import ysr

Lambda, Delta, U = 4.0, 0.003, 0.3 # Wilson mesh, gap, direct tunneling
es = np.linspace(-4*Delta, 4*Delta, 161) # bias eV
didv = {}
for J in [0.2, 0.35, 0.4]: # Kondo coupling in the continuum
    fc = ysr.kondo_chain(14, J=J*ysr.lambda_factor(Lambda), Delta=Delta,
                         Lambda=Lambda) # spin + 14 Wilson chain sites
    (e, d, info) = ysr.get_stm_spectrum(fc, es, submode="NRG", U=U, nz=4,
                                        keep=1000, return_poles=True)
    gs = "singlet" if np.mean(info["E_parity"]) > 0 else "doublet"
    print("J =", J, "E_YSR/Delta =", info["E_sub_mean"]/Delta, gs)
    didv[J] = (d, gs)

# at the last J: E_odd - E_even of the first mesh against DMRG sectors
fc.maxm = 64 # bond dimension
fc.nsweeps = 20 # number of DMRG sweeps
r = ysr.subgap_energies(fc)
diff = abs(info["E_parity"][0] - r["E_ysr"])/Delta
print("NRG against DMRG, difference over Delta =", diff)
assert diff < 1e-4

import matplotlib.pyplot as plt
for J in didv:
    plt.plot(es/Delta, didv[J][0], label="J = %g, %s" % (J, didv[J][1]))
plt.axvline(1, color="gray", linestyle=":")
plt.axvline(-1, color="gray", linestyle=":")
plt.xlabel("bias eV/Delta")
plt.ylabel("dI/dV")
plt.legend()
plt.show()
