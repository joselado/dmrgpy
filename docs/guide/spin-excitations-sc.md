# Spin excitations on a superconductor

On this page a spin is weakly coupled to a superconductor, and we
compute its inelastic tunneling spectrum and the relaxation of its
excited states. The spin is a spin 5/2 with a uniaxial anisotropy:

```python
import numpy as np
from dmrgpy import spinchain
sc = spinchain.Spin_Chain(["S=5/2"])      # a spin 5/2 on its own
h = 0.7e-3*sc.Sz[0]*sc.Sz[0]              # D_z (S^z)^2, D_z = 0.7 meV, in eV
sc.set_hamiltonian(h)
```

## The tunneling spectrum

When the spin is weakly coupled to the superconductor, for instance a
molecule whose ligand separates the magnetic ion from the surface, we do
not need the Wilson chain. The second-order spectrum of
[Second order](kondo.md#second-order) is a golden rule between the
eigenstates of the spin alone, and the gap only changes the density of
states the electron tunnels into. The current is

$$
I(V) = 2\pi T_0^2 \sum_{i,f} p_i |M_{if}|^2
\left[C_{ts}(eV - \epsilon_{if}) - C_{st}(eV + \epsilon_{if})\right],
\qquad
C_{ts}(x) = \int d\omega\, \rho_t(\omega) f(\omega)\, \rho_s(\omega + x)\left[1 - f(\omega + x)\right],
$$

with $T_0$ the tunneling amplitude between tip and sample, $p_i$ the
Boltzmann weight of the eigenstate $i$ of the spin,
$|M_{if}|^2 = |S^x_{fi}|^2 + |S^y_{fi}|^2 + |S^z_{fi}|^2$ the spin matrix
elements, $\epsilon_{if} = E_f - E_i$, and $f$ the Fermi function.
$C_{st}$ is the same as $C_{ts}$ with $f$ and $1-f$ exchanged, and
$\rho_t$, $\rho_s$ are the Dynes densities of states of tip and sample,
$\rho(\omega) = \mathrm{Re}\left[(\omega + i\gamma)/\sqrt{(\omega + i\gamma)^2 - \Delta^2}\right]$,
with the square root on the branch where $\rho > 0$. For $\rho = 1$ this
is the step $\Theta(eV - \epsilon_{if})$ of the normal metal. With a
normal tip at $T=0$, $dI/dV$ of each transition is
$\rho_s(eV - \epsilon_{if})$, meaning that every step becomes a coherence
peak at $eV = \Delta_s + \epsilon_{if}$. With a superconducting tip the
peaks move to $\pm(\Delta_s + \Delta_t + \epsilon_{if})$, and at $T > 0$
thermal quasiparticles add peaks at
$\pm|\Delta_s - \Delta_t| \pm \epsilon_{if}$. This is how a
superconducting tip gives inelastic spectroscopy a resolution better
than the thermal width.

```python
from dmrgpy.ysrtk import bcsperturbative
eV = np.linspace(-6e-3, 6e-3, 2401)
eV, dIdV = bcsperturbative.get_spin_excitation_spectrum(sc, eV, T=1.2,
        U=1.15, Delta_s=1.35e-3, Delta_t=1.35e-3, gamma=1.35e-5)
```

This is the spin 5/2 of Fe-OEP-Cl on Pb, with the anisotropy
$D_z(S^z)^2$ of `h` and the gap $\Delta = 1.35$ meV, measured with a Pb
tip by Heinrich, Braun, Pascual and Franke (arXiv:1405.6984). The ground
doublet is $S^z = \pm 1/2$ and the first excitation is $2D_z = 1.4$ meV.
We find the elastic BCS peak at $2\Delta = 2.70$ meV and the spin
excitation peak at $2\Delta + 2D_z = 4.10$ meV. Their height ratio,
0.44, is set by `U`, which we chose to match the ratio of about 0.4 in
the experiment. With `T=4.8` instead, the state $S^z = \pm 3/2$ is
thermally occupied, so the transition $\pm 3/2 \to \pm 5/2$ adds a peak
at $2\Delta + 4D_z = 5.5$ meV, and the thermal quasiparticles of the two
equal gaps give a small peak at zero bias. $\gamma$ sets the height of a
peak and not its position.

- `Delta_s`, `Delta_t`: the gaps of sample and tip; 0 gives back the
  normal-metal second order.
- `gamma` (or `gamma_s`, `gamma_t`): the Dynes broadening. A gap needs
  $\gamma > 0$; it sets the height of the peaks.
- `T`: the temperature of the electrons and of the spin occupations, in
  kelvin, with the energies in eV.
- `U`: the direct tunneling ratio, as in
  [Second order](kondo.md#second-order). It adds to the elastic BCS peak,
  which the spin also gives through its diagonal matrix elements.

## Relaxation of an excited spin

The gap also protects an excited spin. The substrate relaxes it by
scattering one electron, at the rate

$$
R_{i\to f} = \pi (J\rho)^2 |M_{if}|^2 \int d\omega\, f(\omega)\left[1 - f(\omega - \epsilon_{if})\right]
\left[\rho_s(\omega)\rho_s(\omega - \epsilon_{if}) + F_s(\omega)F_s(\omega - \epsilon_{if})\right],
$$

with $J\rho$ the exchange with the substrate times its density of states
per spin, and
$F_s = \mathrm{Re}\left[\Delta/\sqrt{(\omega + i\gamma)^2 - \Delta^2}\right]$
the anomalous density of states, on the same branch as $\rho_s$, so that
$F_s = \mathrm{sign}(\omega)\,\Delta/\sqrt{\omega^2 - \Delta^2}$ outside
the gap. The $F_s F_s$ term is the coherence factor of the spin vertex.
At $T=0$ the rate is zero for $|\epsilon_{if}| < 2\Delta_s$, meaning that
an excitation below the pair breaking energy cannot decay into the
substrate, and it starts continuously above $2\Delta_s$.

```python
from dmrgpy.kondospectrumtk.edkondo import KondoSpectrum
ks = KondoSpectrum(sc, 0, 1.2)   # eigenstates of the spin, occupations at 1.2 K
R = bcsperturbative.substrate_relaxation_rates(ks, 0.05, Delta_s=1.35e-3,
                                               gamma_s=1.35e-5)
```

`R[f, i]` is the rate of $i \to f$ for $J\rho = 0.05$, in units of
energy$/\hbar$, here eV$/\hbar$. This is second order in the exchange,
valid at small $J\rho$, as for a spin separated from the surface by a
ligand. It has no YSR state and no Kondo effect, the spin occupations
are thermal, and the excited states have no lifetime width. The YSR
state and the Kondo effect are on
[A magnetic atom on a superconductor](superconductors.md).
