# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# The spin spectral function of one spin 1/2 on a metal, by the NRG:
# chi''(w)/pi, the imaginary part of the dynamical susceptibility of S^z.
# It has a peak near the Kondo temperature T_K, its weights give the local
# susceptibility chi_loc = int chi''/(pi w), and at low energy a screened
# spin has chi''/(pi w) -> 2 chi_loc^2, the Korringa-Shiba relation,
# exact for a wide band; a Kondo spin obeys it as rho J -> 0.
import numpy as np
import matplotlib.pyplot as plt
from dmrgpy import nrgspectral, ysr

Lambda = 4.0 # discretization of the Wilson chain
J = 0.2*ysr.lambda_factor(Lambda) # rho J = 0.1 in the continuum
es = np.logspace(-9, 0, 46) # positive energies, chi'' is odd
(es, chi, info) = nrgspectral.spin_spectrum(es, ns=1, n=40, JK=J, Lambda=Lambda)
chi0 = info["static"]["zz"] # chi_loc, from the weights of the spectrum
TK = 0.4128/(4*chi0) # the Kondo temperature of the local susceptibility
print("T_K =", TK)
low = es < 1e-2*TK
lift = np.exp(0.3**2/2) # the kernel of width b = 0.3 lifts a linear curve
ratio = np.mean(chi["zz"][low]/es[low])/(2*chi0**2)/lift
print("Korringa-Shiba ratio:", ratio) # 0.90 at rho J = 0.1, 1 as rho J -> 0
assert abs(ratio - 0.9) < 0.05

plt.loglog(es/TK, chi["zz"], label="T = 0")
for T in [TK, 10*TK]: # below 2T the shape is that of the broadening
    (e, c, i) = nrgspectral.spin_spectrum(es, ns=1, n=40, JK=J, Lambda=Lambda, T=T)
    plt.loglog(es[es > 2*T]/TK, c["zz"][es > 2*T], label="T = %.3g T_K" % (T/TK))
plt.loglog(es[low]/TK, lift*2*chi0**2*es[low], "k--", label="2 chi_loc^2 w")
plt.xlabel("w/T_K")
plt.ylabel("chi''(w)/pi")
plt.legend()
plt.show()
