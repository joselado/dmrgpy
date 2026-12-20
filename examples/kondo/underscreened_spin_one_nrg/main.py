# Add the root path of the dmrgpy library
import os ; import sys ; sys.path.append(os.getcwd()+'/../../../src')

# An underscreened spin 1 on a metal, by the NRG. Two spins 1/2 bound by a
# ferromagnetic Js make a spin 1, and only one of them is Kondo coupled to
# the metal. One channel screens only half of the spin 1, so a moment 1/2
# stays free at T = 0, coupled ferromagnetically to the metal. Then
# chi''(w)/pi of the spin on the metal grows at low w, and T chi(T) goes to
# a constant, the Curie weight C. A screened spin 1/2 has chi'' linear in w
# and T chi -> 0.
import numpy as np
import matplotlib.pyplot as plt
from dmrgpy import nrgspectral, ysr

Lambda = 4.0 # discretization of the Wilson chain
J = 0.8*ysr.lambda_factor(Lambda) # Kondo coupling, rho J = 0.4 in the continuum
n = 41 # an odd chain, so the spin 1 has a doublet ground state
keep = 400 # states kept per NRG shell
es = np.logspace(-9, 0, 37) # positive energies, chi'' is odd
Ts = np.logspace(-10, -2, 5) # temperatures
models = {"spin 1, underscreened": dict(ns=2, Js=-4.0),
          "spin 1/2, screened": dict(ns=1)}
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
for label, m in models.items():
    (e, chi, info) = nrgspectral.spin_spectrum(es, n=n, JK=J, Lambda=Lambda,
                                               keep=keep, **m)
    print(label, ": Curie weight at T = 0 =", info["curie"]["zz"])
    # at T = 0 the curve below FLOOR*omega_N assumes a screened spin,
    # so we plot only the energies above it
    floor = nrgspectral.FLOOR*max(r.omega_n[-1] for r in info["results"])
    ok = es > floor
    ax1.loglog(es[ok], chi["zz"][ok], label=label)
    Tchi = []
    for T in Ts: # the static susceptibility of S^z at temperature T
        info = nrgspectral.spin_spectrum(es[:1], n=99, nz=1, JK=J, T=T,
                                         Lambda=Lambda, keep=keep, **m)[2]
        Tchi.append(T*info["static"]["zz"])
    print(label, ": T chi =", np.round(Tchi, 4))
    ax2.semilogx(Ts, Tchi, "o-", label=label)
ax1.set_xlabel("w")
ax1.set_ylabel("chi''(w)/pi, T = 0")
ax2.set_xlabel("T")
ax2.set_ylabel("T chi(T)")
ax1.legend()
plt.show()
