# STM spectra of spins

On this page we compute the differential conductance $dI/dV$ measured
by an STM tip above a magnetic atom or a spin chain on a surface. The
electrons tunnel from the tip to the sample, and on the way they exchange
spin and energy with the spins. We follow the perturbation theory of
Ternes, New J. Phys. 17, 063016 (2015), arXiv:1505.04430, to third order
in the coupling. The tip couples to one site of the chain. Here the chain
is a single spin-1/2 in a magnetic field, with $H$ in eV:

```python
import numpy as np
from dmrgpy import spinchain
muB, g, B = 5.7883818066e-5, 2.0, 10.0    # eV/T, g-factor, field in T
sc = spinchain.Spin_Chain(["S=1/2"])
h = g*muB*B*sc.Sz[0]                      # Zeeman energy, in eV
sc.set_hamiltonian(h)
eV = np.linspace(-4e-3, 4e-3, 161)        # bias in eV
eV, dIdV = sc.get_kondo_spectrum(eV, site=0, Jrho_s=-0.05, U=0.25, T=1.0)
```

The spin resonance driven by an RF voltage on the tip is on
[ESR-STM spectra](esr-stm.md), and the spin beyond perturbation theory
starts on [Kondo screening](kondo-screening.md).

## Second order

Second order (`order=2`) is the Fermi golden rule for spin-flip and
elastic tunneling,

$$\frac{dI}{dV}(eV)\propto\sum_{i,f}p_i\Big[\tfrac12|\langle f|S_-|i\rangle|^2+\tfrac12|\langle f|S_+|i\rangle|^2+|\langle f|S_z|i\rangle|^2\Big]\,\Theta(eV-\epsilon_{if})+4U^2,$$

summed over both tunneling directions. Here $p_i$ is the Boltzmann weight
of eigenstate $i$, $\epsilon_{if}=E_f-E_i$, and $\Theta$ a step broadened
by temperature. Each excitation of the spins gives a step in $dI/dV$ at
$eV=\pm\epsilon_{if}$. This is inelastic tunneling spectroscopy (IETS),
and the step positions measure the spin excitation energies, for example
the Zeeman energy.

## Third order

Third order (`order=3`, the default) adds two terms. Both sum over every
eigenstate $m$ as a virtual intermediate state. The Kondo term has three
spin matrix elements and a logarithmic function $F(\epsilon,T)$, roughly
$\ln(\omega_0/|\epsilon|)$ with $\omega_0$ the band cutoff, cut off by $T$
and by a lifetime broadening $\Gamma_0$. It gives a peak at zero bias,
which splits into two peaks at the Zeeman steps in a field, and it is
even in $eV$, as the second order is. The potential-interference term is
present when `U` is not zero and the spin levels are split by a field or
an anisotropy. It is odd in $eV$, so it makes the spectrum asymmetric in
bias, and it vanishes for a free spin 1/2 at $B=0$.

At the parameters of the paper ($S=1/2$, $B=0$, $T=1$ K,
$J\rho_s=-0.05$, $\omega_0=20$ meV), the zero-bias peak divided by $2\pi$
is 1.13 for $U=0$ and 1.39 for $U=0.25$, as in the paper's figures. In a
field the code departs from eq. 25 of the paper in one place. The
exchange diagram of the Kondo term has its logarithm at $F(eV-E_f+E_m)$,
which is what an exact second-order T-matrix gives, while eq. 25 has
$F(eV+E_m-E_i)$. The two agree for a free spin 1/2 at zero field and at
zero bias. The keywords are:

- `site`: the site under the tip. The tip couples to this site only.
- `Jrho_s`: the dimensionless Kondo coupling $J\rho_s$, in the sign
  convention of the paper (which uses $-0.05$).
- `U`: the ratio of potential scattering to spin scattering.
- `T`: the temperature in kelvin. `kB` (default in eV/K) converts it to
  the energy unit of $H$.
- `omega0`, `Gamma0`: the band cutoff $\omega_0$ and the broadening $\Gamma_0$ of $F$.
- `T0`: the tunneling strength. It only sets the overall scale.
- `order`: 2, 3, or `"LL"` (see [Leading logs](#leading-logs)).

![STM spectra of magnetic atoms and chains](img/kondo_dIdV.png#only-light)
![STM spectra of magnetic atoms and chains](img/kondo_dIdV-dark.png#only-dark)

Left: the second-order spectrum of an $S=2$ atom with
$H=D(S^z)^2+E[(S^x)^2-(S^y)^2]$, $D=-1.55$ meV and $E=0.31$ meV (Fe on
Cu$_2$N), at $T=0.5$ K. The steps sit at the excitation energies of the
spin multiplet, 0.18, 3.90 and 5.76 meV (dotted lines), which come from
the exact $5\times5$ Hamiltonian. Middle: the third-order spectrum of an
$S=1/2$ with $J\rho_s=-0.05$, $U=0$ and $T=1$ K, divided by $2\pi$ to
give units of $e^2T_0^2/h$. At $B=0$ there is a Kondo peak at zero bias.
Its height, 1.137, and its value at $\pm4$ mV, 0.885, match the paper's
1.13 and 0.886 (dotted lines). In a field the peak splits. The spectrum drops in the gap
$|eV|<g\mu_BB$, and the Kondo term gives two peaks just outside the
Zeeman steps. Right: the $T=0$ spectrum of a 3-site chain from the
time-evolution route of `mode="DMRG"` (`submode="KPM"`) agrees with
`mode="ED"` to 0.5 per cent (see
[Longer chains and finite temperature](#longer-chains-and-finite-temperature)).

??? example "Code of this figure (docs/figures/kondo_dIdV/)"

    ```python title="compute.py"
    --8<-- "kondo_dIdV/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "kondo_dIdV/plot.py"
    ```

## Leading logs

We will now see how to go beyond third order. Each further order adds one
more power of the same logarithm, $J\rho_s\ln(\omega_0/|eV-\epsilon|)$.
Near zero bias and near the steps this number is not small, and the third
order fails there. `order="LL"` sums these leading logarithms to all
orders with the perturbative renormalization group. The couplings run as
the band cutoff is lowered, and each logarithm stops at the energy of its
own virtual process, so in a field or with anisotropy the couplings depend
on the energy of the electron (Rosch, Paaske, Kroha, Wölfle,
cond-mat/0408506; Rosch, Costi, Paaske, Wölfle, cond-mat/0301106). The
renormalized tip vertex then goes into the second-order formula. To first
order in $J\rho_s$ this is exactly `order=3`, also at $T>0$, where the
cutoff of each logarithm is averaged over the thermal window of the
electrodes. It runs at any temperature:

```python
h0 = 0*sc.Sz[0]                           # the same spin, without a field
sc.set_hamiltonian(h0)
eV = np.linspace(-4e-3, 4e-3, 161) + 1e-5  # avoid eV=0, where the T=0 log diverges
eV, dIdV = sc.get_kondo_spectrum(eV, Jrho_s=-0.05, U=0.0, T=0.0, order="LL")
```

At the coupling of the paper the zero-bias peak is higher than at third
order: $dI/dV/2\pi$ is 1.94 at $eV=10$ $\mu$eV against 1.31. The method is
still perturbative. It fails when the bias and the temperature come down
to the Kondo temperature $T_K$, the energy below which the electrons of
the substrate screen the spin. There the running coupling reaches order
one, and the call returns NaN with a warning (for example at
$J\rho_s=-0.2$ near zero bias). It also warns when the running coupling
passes 0.5, which can happen near a step. It renormalizes the couplings
and not the energies, so the steps stay at the bare excitation energies.

An impurity with many states, such as a short Hubbard chain, has most of
its eigenstates far above $\omega_0$. A virtual state at an energy $E$
above the occupied states enters the flow with a weight that falls as
$\omega_0/E$. So `e_cut=1.0` runs the flow on the eigenstates up to 1
above the ground state only, in the units of $H$, and warns naming
`e_cut` when the cut changes the peak by more than one per cent. How
$T_K$ is computed is on
[The Kondo temperature](nrg.md#the-kondo-temperature).

## Longer chains and finite temperature

`mode="ED"` (the default) needs every eigenstate as a virtual state, so it
works at any temperature but only on small chains. `mode="DMRG"` works at
$T=0$ and at low temperature. Its tangent-space Krylov method
(`submode="TASK"`, [Choosing a correlator method](correlator-methods.md))
gives the ground state and the excited states that the spin of the tip
site reaches, and the sums of `mode="ED"` run over them. Here the chain
has 3 sites, a field on the first one and a weak Heisenberg coupling:

```python
sc3 = spinchain.Spin_Chain(["S=1/2"]*3)
h1 = g*muB*B*sc3.Sz[0]
for i in range(2):
    h1 = h1 + 0.01*(sc3.Sx[i]*sc3.Sx[i+1] + sc3.Sy[i]*sc3.Sy[i+1] + sc3.Sz[i]*sc3.Sz[i+1])
sc3.set_hamiltonian(h1)
eV = np.linspace(-2e-3, 2e-3, 41)
eV, dIdV = sc3.get_kondo_spectrum(eV, Jrho_s=-0.05, U=0.0, T=0.0, order=3,
               omega0=2e-3, Gamma0=2e-3, mode="DMRG", submode="TASK",
               nkry=100)
```

The result is exact when `maxm` holds the whole Hilbert space (with
`sc3.cutoff = 0`, so that no singular value is dropped) and `nkry` is
large enough. With a smaller `maxm` the excited states are one-site
changes of the ground state, which moves the steps slightly. On a long
chain some steps still move with `nkry`, and a warning says how many, so
compare such curves only at a bias resolution above their spacing.

With `T>0` the steps and the Kondo peak are broadened by the temperature
of the tip and of the substrate. While the Boltzmann factor of the lowest
excitation stays below $10^{-3}$, the sample is kept in its ground state.
In a chain with electrons only the excitations that the spin of the site
reaches are checked. At a higher $T$ the excited states of the sample are
occupied. The call then solves the lowest eigenstates one by one, adds their
spectra with their Boltzmann weights, and a warning says how many it took:

```python
eV, dIdV = sc3.get_kondo_spectrum(np.linspace(-2e-3, 2e-3, 41), Jrho_s=-0.05,
               T=2.0, order=3, omega0=2e-3, Gamma0=2e-3, mode="DMRG")
```

This is meant for a few occupied states, since each one costs a DMRG
solve. States with a relative weight below `p_cut` ($10^{-3}$ by default)
are left out, and more than 40 occupied states are refused. A smaller
`p_cut` also lowers the factor at which the excited states enter.

- `nkry`: the size of the Krylov space (default 100). Increase it until
  the spectrum stops changing.
- `n_gs`: the number of degenerate ground states, needed by this chain
  without a field. `mode="ED"` averages over a degenerate ground level,
  and DMRG does it only with `n_gs`
  ([Degenerate ground states](correlator-methods.md#degenerate-ground-states)).
  The value at zero bias depends on this degeneracy, and a warning says
  when `maxm` is too small to tell a degenerate level from a split one.
- `submode="KPM"`: a second route, through a dynamical
  correlator and, at `order=3` and $T=0$ only, a two-time evolution. Its
  broadening `delta` is $2\times10^{-6}$ by default at $T=0$, in the units
  of $H$. Its frequency grid `es`, which has to resolve `delta`, and the two
  time grids, $t_2$ and $\tau$, set by `dt2`, `n_t2_half`, `dtau` and
  `n_tau_half`, have no default. A grid that is too coarse gives a wrong
  result without an error, so compare with `mode="ED"` on a small chain
  first.

When $k_BT$ is comparable to the excitation energies, the sample is not in
its ground state. At second order, `submode="KPM"` takes the thermal
state of the sample, however many states are occupied ([Thermal averages](thermal-averages.md)), so its
excited states are occupied and the steps of the transitions between them
appear:

```python
kT = 8.617e-5*2.0    # 2 K
eV, dIdV = sc3.get_kondo_spectrum(np.linspace(-2e-3, 2e-3, 41), T=2.0, order=2,
               mode="DMRG", submode="KPM", es=np.arange(-12*kT, 2e-3 + 12*kT, 0.1*kT))
```

The transitions from an excited state have a negative frequency, so `es`
starts about $10\,k_BT$ below zero, and it ends as much above the largest
bias. The broadening `delta` is $0.2\,k_BT$ by default.

See `examples/kondo/kondo_third_order_task_VS_ED`.

### Larger clusters at finite temperature

`mode="ED"` stops at about 12 spins 1/2 with $S_z$ conserved and at about
10 without. At a temperature $T$ only the states within a few $k_BT$ of
the ground state are occupied, and an occupied state $i$ reaches through
the tip site only the Krylov space started from $S_a|i\rangle$.
`submode="KRYLOV"` finds the occupied states with a sparse eigensolver
and runs the sums of `mode="ED"` over their Krylov spaces, for any
Hamiltonian, for example in a field that turns from site to site:

```python
n = 8
sc8 = spinchain.Spin_Chain(["S=1/2"]*n)
h2 = 0
for i in range(n-1):
    h2 = h2 + 1e-3*(sc8.Sx[i]*sc8.Sx[i+1] + sc8.Sy[i]*sc8.Sy[i+1] + sc8.Sz[i]*sc8.Sz[i+1])
for i in range(n):
    h2 = h2 + 2e-4*(np.cos(2*np.pi*i/3)*sc8.Sx[i] + np.sin(2*np.pi*i/3)*sc8.Sz[i])
sc8.set_hamiltonian(h2)
eV = np.linspace(-4e-3, 4e-3, 101)
eV, dIdV = sc8.get_kondo_spectrum(eV, site=1, Jrho_s=-0.05, U=0.2, T=1.0,
               submode="KRYLOV", nkry=100)
```

- `nkry`: each Krylov space holds at most `3*nkry` states (default 100).
  Increase it until the spectrum stops changing.
- `p_cut`: occupied states whose Boltzmann weight is below `p_cut` times
  that of the ground state are dropped (default $10^{-8}$), and $dI/dV$
  changes by about that much.

The route is third order. `order="LL"` with `mode="DMRG"` sums the leading
logarithms on the lowest `nstates` eigenstates of the chain (16) and takes
the third order from all of them. It warns when the states left out matter,
and a larger `nstates` is then needed. See
`examples/kondo/kondo_krylov_thermal_VS_ED`.

## Hubbard chains

The same method works on the spinful fermion chains,
`Spinful_Fermionic_Chain` and `Spinful_Fermionic_Chain_Native`. The tip
then couples to the electron spin of the site,
$\mathbf{S}_i=\frac12 c^\dagger_i\boldsymbol{\sigma}c_i$. The spectrum
includes the charge fluctuations that a spin model leaves out. At half
filling and large $U_h$, the Hubbard repulsion and not the keyword `U` of
the call, the Hubbard chain maps onto a Heisenberg chain with
$J=4t^2/U_h$ ([Effective low-energy
Hamiltonians](excited-states.md#effective-low-energy-hamiltonians)), so
the two spectra can be compared with the bias in units of $J$:

```python
from dmrgpy import fermionchain
n, t, Uh = 6, 1.0, 16.0                   # sites, hopping, Hubbard U
J = 4*t**2/Uh
hc = fermionchain.Spinful_Fermionic_Chain_Native(n)
h3 = 0
for i in range(n-1):
    h3 = h3 - t*(hc.Cdagup[i]*hc.Cup[i+1] + hc.Cdagdn[i]*hc.Cdn[i+1])
h3 = h3 + h3.get_dagger()
for i in range(n):
    h3 = h3 + Uh*(hc.Nup[i]-0.5)*(hc.Ndn[i]-0.5)
hc.set_hamiltonian(h3)
hc.set_conserved_sector(Nf=n)       # half filling, for mode="ED"
eV, dIdV = hc.get_kondo_spectrum(np.linspace(-3*J, 3*J, 240), Jrho_s=-0.05,
               T=0.0, kB=1.0, omega0=10*J, Gamma0=1e-2*J)
```

With `mode="ED"` a sector of fixed electron number `Nf` is exact at
$T=0$, since $\mathbf{S}_i$ does not change the number of electrons, and
at $T>0$ it gives the canonical ensemble at that `Nf`. In a sector of fixed
`Sz` the initial states are those of the sector, and the tunneling electron
also takes them to the sectors `Sz` $\pm2$, since $S_\pm$ changes $S^z$ by one
and `Sz` is in units of $1/2$. This gives
$dI/dV$ of a chain that is held in an excited spin state, where the electron
can also gain energy, and the weighted sum over all the sectors is the
thermal spectrum. `mode="DMRG"` with
`submode="TASK"` works on both classes. Use
`Spinful_Fermionic_Chain_Native`: there the site is one tensor, while on
`Spinful_Fermionic_Chain` the spin of the site acts on two tensors, so at
the same `maxm` its spectrum is less accurate. As $U_h/t$ grows the
Hubbard spectrum approaches the Heisenberg one, and the difference falls
as $(t/U_h)^2$ once $U_h/t$ is a few tens; below that, higher orders in
$t/U_h$ still matter. The weight of the steps drops with the double
occupancy, and the steps move with the corrections to $J$. See
`examples/kondo/kondo_third_order_hubbard_VS_heisenberg`.

On a `Mixed_Spin_Fermion_Chain` the tip couples to the local moment or to the
electron spin, whichever the location `site` holds.
