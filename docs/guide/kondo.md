# STM spectra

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
sc.set_hamiltonian(g*muB*B*sc.Sz[0])
eV = np.linspace(-4e-3, 4e-3, 161)        # bias in eV
eV, dIdV = sc.get_kondo_spectrum(eV, site=0, Jrho_s=-0.05, U=0.25, T=1.0)
```

The spin resonance driven by an RF voltage on the tip is on
[ESR-STM spectra](esr-stm.md).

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

Third order (`order=3`, the default) adds two terms. Both sum over
every eigenstate $m$ as a virtual intermediate state. The Kondo term
involves three spin matrix elements and a logarithmic function
$F(\epsilon,T)$. It gives a peak at zero bias, which splits into two
peaks at the Zeeman steps in a field. The potential-interference term,
present when `U` is not zero, makes the spectrum asymmetric in bias. The
second-order and Kondo terms are even in $eV$, and the potential term is
odd in $eV$.

At the parameters of the paper ($S=1/2$, $B=0$, $T=1$ K,
$J\rho_s=-0.05$, $\omega_0=20$ meV), the zero-bias peak divided by $2\pi$
is 1.13 for $U=0$ and 1.39 for $U=0.25$, as in the paper's figures. In a
field the code departs from the paper in one place: the exchange diagram
of the Kondo term has its logarithm at $F(eV-(\epsilon_f-\epsilon_m))$,
which is what an exact second-order T-matrix gives, and not at the
argument of the paper's eq. 25. The two agree at zero field for $S=1/2$
and at zero bias. In the cases tested with a field or anisotropy, they
differ by 5 to 20 per cent of the third-order term. The keywords are:

- `site`: the site under the tip.
- `Jrho_s`: the dimensionless Kondo coupling $J\rho_s$, in the sign
  convention of the paper (which uses $-0.05$).
- `U`: the ratio of potential scattering to spin scattering.
- `T`: the temperature in kelvin. `kB` (default in eV/K) converts it to
  the energy unit of $H$.
- `omega0`, `Gamma0`: the band cutoff and the lifetime broadening of the
  Kondo function $F$.
- `T0`: the tunneling strength. It only sets the overall scale.
- `order`: 2, 3, or `"LL"` (see [Leading logs](#leading-logs)).

![STM spectra of magnetic atoms and chains](img/kondo_dIdV.png#only-light)
![STM spectra of magnetic atoms and chains](img/kondo_dIdV-dark.png#only-dark)

Left: the second-order spectrum of an $S=2$ atom with
$H=D(S^z)^2+E[(S^x)^2-(S^y)^2]$, $D=-1.55$ meV and $E=0.31$ meV (Fe on
Cu$_2$N), at $T=0.5$ K. The steps sit at the excitation energies of the
spin multiplet, 0.18, 3.90 and 5.76 meV (dotted lines), which come from
the exact $5\times5$ Hamiltonian. Middle: the third-order spectrum of an
$S=1/2$ with $J\rho_s=-0.05$, $U=0$ and $T=1$ K, divided by $2\pi$
to give units of $e^2T_0^2/h$. At $B=0$ there is a Kondo peak at zero bias. Its height,
1.137, and its value at $\pm4$ mV, 0.885, match the paper's 1.13 and 0.886
(dotted lines). In a field the peak splits. The spectrum drops in the gap
$|eV|<g\mu_BB$, and the Kondo term gives two peaks just outside the
Zeeman steps. Right: the $T=0$ spectrum of a 3-site chain
from `mode="DMRG"` agrees with `mode="ED"` to 0.5 per cent (see
[ED and DMRG](#ed-and-dmrg)).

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
order in $J\rho_s$ this is exactly `order=3`. At $T>0$ the cutoff of each
logarithm is averaged over the thermal window of the electrodes, with the
same weight as the third order, so the first order is `order=3` at the same
temperature, and the excited states of the sample are occupied as in
`mode="ED"`. At $T>0$ the memory grows with the number of occupied
states, and `mem_gb=4` cuts the biases in groups so that each flow stays
below about 4 GB. When $H$ conserves $S^z$ (no field, or a field along
$z$) the flow at $T=0$ uses this symmetry on its own from 32 states on,
with the same result; `sz_blocks=False` turns this off.

```python
sc = spinchain.Spin_Chain(["S=1/2"])
sc.set_hamiltonian(0*sc.Sz[0])
eV = np.linspace(-4e-3, 4e-3, 161) + 1e-5
eV, dIdV = sc.get_kondo_spectrum(eV, Jrho_s=-0.05, U=0.0, T=0.0, order="LL")
```

At the coupling of the paper the zero-bias peak is higher than at third
order: $dI/dV/2\pi$ is 1.95 at $eV=10$ $\mu$eV against 1.31, and 1.06 at
1 meV against 0.98. Far from zero bias the two agree, 0.92 against 0.88 at
4 meV. The method is still perturbative. It fails at the Kondo temperature,
where the running coupling reaches order one, and there it returns NaN
with a warning (for example at $J\rho_s=-0.2$ near zero bias). It also
warns when the running coupling passes 0.5, which can happen near a step
while the zero-bias coupling is still small. It
renormalizes the couplings and not the energies, so the steps stay at the
bare excitation energies. The derivation and its checks are in
`docs/new_methods/kondo_leading_log/` in the repository.

An impurity with many states, such as a short Hubbard chain, has most of
its eigenstates far above the band cutoff $\omega_0$. A virtual state at
an energy $E$ above the occupied states enters the flow with a weight that
falls as $\omega_0/E$. So `e_cut=1.0` runs the flow on the eigenstates up
to 1 above the ground state only, in the units of $H$. The occupied states
and every final state that is open at a bias are always kept, and the cost
of the flow falls as the cube of the number of kept states. The call
checks the cut. At first order in $J\rho_s$ its error is exactly the third
order on the full spectrum minus the third order on the kept states. A
dropped state two spin flips away from the occupied states is seen only
at second order, through the vertex between kept states, and the check
takes that order too. The logs enlarge both as they enlarge the
coupling. The call warns, naming
`e_cut`, when this estimate is above $10^{-2}$ of the peak. For a Hubbard
chain of 6 spinful orbitals in a sector of 924 states, with $\omega_0=0.5$ eV, `e_cut=1.0` keeps 363 states
and changes $dI/dV$ by $2\times10^{-5}$ of its peak.

!!! note "Backends"
    `order="LL"` works with `mode="ED"` only, at any temperature. It runs
    on a GPU, with the same numbers, when the array backend is JAX:
    `from dmrgpy.pyitensor import backend` and `backend.set_backend("jax")`
    before the call. The memory grows as the square of the number of
    states, so a large impurity needs a card with much memory and full
    double precision: 13 spins 1/2 take about 110 GB. JAX gives a process
    only 75% of the card by default, so for such a run set
    `XLA_PYTHON_CLIENT_MEM_FRACTION=0.95` in the environment before
    Python starts. When $H$ conserves $S_z$ or the electron number it is
    diagonalized block by block, and a block of more than 2000 states is
    refused unless `dmrgpy.algebra.algebra.maxsize` is raised first.

## ED and DMRG

`mode="ED"` (the default) diagonalizes the full
Hamiltonian, since every eigenstate enters as a virtual state. It works
at any temperature, on small chains. `mode="DMRG"`
works at $T=0$ and never needs excited states (`submode="TASK"` below also
takes the temperature of the electrodes). The second-order and
potential terms come from the [dynamical correlator](dynamical-correlators.md), and the
Kondo term from a real-time evolution of a three-point function. It runs
on `itensor_version=3`, `"python"` and `"julia_live"`, on chains of at
least 3 sites.
Here the chain has 3 sites, with the field on the first one and a weak
Heisenberg coupling. Without a field the ground state is degenerate, see
`n_gs` below:

```python
sc = spinchain.Spin_Chain(["S=1/2"]*3)
h = g*muB*B*sc.Sz[0]
for i in range(2):
    h = h + 0.01*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1])
sc.set_hamiltonian(h)
eV = np.linspace(-2e-3, 2e-3, 41)
es = np.linspace(-3e-3, 3e-3, 800)
eV, dIdV = sc.get_kondo_spectrum(eV, Jrho_s=-0.05, U=0.0, T=0.0, order=3,
               omega0=2e-3, Gamma0=2e-3, mode="DMRG", submode="KPM",
               delta=2e-5, es=es,
               dt2=150.0, n_t2_half=20, dtau=150.0, n_tau_half=20)
```

These keywords have no default and must be chosen for the problem:

- `es`: the frequency grid of the dynamical correlator. For `order=2` it
  must cover the transitions below $\max|eV|$. With `U` not zero it must
  cover the whole spin excitation spectrum of the site, plus a few
  `delta`. The grid may be non-uniform. The grid must start several
  `delta` below 0 (the elastic line at zero energy is cut otherwise) and
  pass $\max|eV|$, and a warning says when it does not.
- `delta`, `submode`: the broadening and the method of the dynamical
  correlator.
- `dt2`, `n_t2_half`, `dtau`, `n_tau_half`: the two time grids of the
  Kondo term. They must resolve the time scales $1/\omega_0$ and
  $1/\Gamma_0$, so the default $\omega_0$ and $\Gamma_0$ need very long
  grids. Too coarse a grid gives a wrong result without any error, so
  compare with `mode="ED"` on a small chain first.
- `n_gs`: the number of degenerate ground states. With a degenerate
  ground state, `mode="ED"` averages over the multiplet, while DMRG
  returns one member. `n_gs=g` makes DMRG average over `g` states too.

With `submode="TASK"`, the default on `itensor_version=3`, `"python"`
and `"julia_live"`, there is no frequency or time grid at all. On
`itensor_version=2` the default stays `"KPM"` with the two-time route
above. The tangent-space Krylov method of
[Choosing a correlator method](correlator-methods.md) gives the ground
state and the excited states that the spin of the site reaches, as
discrete energies, and the exact sums of `mode="ED"` run over them:

```python
eV, dIdV = sc.get_kondo_spectrum(eV, Jrho_s=-0.05, U=0.0, T=0.0, order=3,
               omega0=2e-3, Gamma0=2e-3, mode="DMRG", submode="TASK",
               nkry=100)
```

The result is exact when `maxm` holds the whole Hilbert space (with
`sc.cutoff = 0`) and `nkry` is large enough; with a smaller `maxm` the
excited states are one-site changes of the ground state, which moves the
steps slightly. It takes only `nkry` (default 100, increase until the
spectrum stops changing) and `n_gs`.

At $T=0$ every excited state is a sharp step of $dI/dV$. On a long chain
the Krylov space resolves only the lowest excited states one by one, and
the others are steps at energies that still move with `nkry`. A warning
says how many, and how large the largest of these steps is. A larger
`nkry` makes them fewer. On a long chain some always remain, so compare
such curves only at a bias resolution above the spacing of the steps.

With `T>0` the steps and the Kondo peak are broadened by the temperature
of the tip and of the substrate, as in an experiment, and the sample stays
in its ground state:

```python
eV, dIdV = sc.get_kondo_spectrum(eV, Jrho_s=-0.05, U=0.0, T=0.5, order=3,
               omega0=2e-3, Gamma0=2e-3, mode="DMRG", submode="TASK",
               nkry=100)
```

This is the thermal spectrum as long as $k_BT$ is well below the lowest
excitation of the sample. The call raises an error when the Boltzmann
factor of the lowest excitation that the spin of the site reaches is
above $10^{-3}$; use `mode="ED"` then. An excitation that this spin does
not reach is not checked. A degenerate ground state needs `n_gs`, as at
$T=0$. Once the thermal width $5.4\,k_BT$ is larger than the spacing of
the steps, the curve no longer depends on the steps that are not
converged, and a smaller `nkry` is enough, as long as the lowest
excitation itself is converged.

See `examples/kondo/kondo_third_order_dmrg_VS_ED`, which is the right
panel of the figure in [Third order](#third-order), and
`examples/kondo/kondo_third_order_task_VS_ED`. The tip couples to one
site only; several sites with independent couplings are not implemented.

## Larger clusters at finite temperature

`mode="ED"` diagonalizes the whole Hamiltonian, block by block when it
conserves $S_z$, so it stops at about 12 spins 1/2 with $S_z$ conserved
and at about 10 without. At a temperature $T$ only the states within a few $k_BT$ of the
ground state are occupied. An occupied state $i$ reaches, through the spin
of the tip site, only the states in the span of $S_a|i\rangle$ and of $H$
applied to them. `submode="KRYLOV"` uses both facts. It finds the occupied
states with a sparse eigensolver. For each one it builds a single Krylov
space started from $S_x|i\rangle$, $S_y|i\rangle$ and $S_z|i\rangle$
together, and it runs the sums of `mode="ED"` over the states of that
space. It works with any Hamiltonian, also when $S_z$ is not conserved,
for example in a field that turns from site to site:

```python
n = 8
sc = spinchain.Spin_Chain(["S=1/2"]*n)
h = 0
for i in range(n-1):
    h = h + 1e-3*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1])
for i in range(n):
    h = h + 2e-4*(np.cos(2*np.pi*i/3)*sc.Sx[i] + np.sin(2*np.pi*i/3)*sc.Sz[i])
sc.set_hamiltonian(h)
eV = np.linspace(-4e-3, 4e-3, 101) + 1e-5
eV, dIdV = sc.get_kondo_spectrum(eV, site=1, Jrho_s=-0.05, U=0.2, T=1.0,
               submode="KRYLOV", nkry=100)
```

The result is the one of `mode="ED"` once every Krylov space holds all
the states that the spin reaches, apart from the occupied states that are
dropped. On this chain the two differ by about $10^{-8}$ of the peak at 1 K.

- `nkry`: each Krylov space holds at most `3*nkry` states (default 100).
  Increase it until the spectrum stops changing.
- `p_cut`: occupied states whose Boltzmann weight is below `p_cut` times
  that of the ground state are dropped (default $10^{-8}$), and $dI/dV$
  changes by about that much.
- `su2`: when $H$ conserves the total spin, the default (`None`) takes one
  member of each spin multiplet with the weight $2S+1$, which needs fewer
  occupied states, and otherwise every state. `True` raises when $H$ does
  not conserve the total spin, and `False` always takes every state.
- `tol`: with a value such as $10^{-8}$, a Krylov space stops before
  `3*nkry` states once every Ritz state that can still be a final state is
  converged to `tol` times the scale of $H$. A Ritz state counts when its
  energy minus its residual is at most $\max\lvert eV\rvert$ above the
  initial state, plus $40k_BT$. Useful with a large `nkry` and a narrow
  bias window. The default (`None`) never stops early.

The route is third order. `order="LL"` needs every eigenstate and raises
with `submode="KRYLOV"`. See `examples/kondo/kondo_krylov_thermal_VS_ED`.

## Hubbard chains

The same method works on the spinful fermion chains,
`Spinful_Fermionic_Chain` and `Spinful_Fermionic_Chain_Native`. The tip
then couples to the electron spin of the site,
$\mathbf{S}_i=\frac12 c^\dagger_i\boldsymbol{\sigma}c_i$. The spectrum
includes the charge fluctuations that a spin model leaves out. At half
filling and large $U$ the Hubbard chain maps onto a Heisenberg chain with
$J=4t^2/U$, so the two spectra can be compared with the bias in units of
$J$:

```python
import numpy as np
from dmrgpy import fermionchain
n, t, U = 6, 1.0, 16.0
J = 4*t**2/U
fc = fermionchain.Spinful_Fermionic_Chain_Native(n)
h = 0
for i in range(n-1):
    h = h - t*(fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1])
h = h + h.get_dagger()
for i in range(n):
    h = h + U*(fc.Nup[i]-0.5)*(fc.Ndn[i]-0.5)
fc.set_hamiltonian(h)
fc.set_conserved_sector(Nf=n)       # half filling, for mode="ED"
eV, dIdV = fc.get_kondo_spectrum(np.linspace(-3*J, 3*J, 240), Jrho_s=-0.05,
               T=0.0, kB=1.0, omega0=10*J, Gamma0=1e-2*J)
```

With `mode="ED"` a sector of fixed electron number `Nf` is exact at
$T=0$, since $\mathbf{S}_i$ does not change the number of electrons. At
$T>0$ it gives the canonical ensemble at that `Nf`. A sector of fixed
`Sz` raises, since $S_\pm$ leaves it. `mode="DMRG"` with
`submode="TASK"` works on both classes. Use
`Spinful_Fermionic_Chain_Native`: there the site is one tensor, while on
`Spinful_Fermionic_Chain` the spin of the site acts on two tensors, so a
truncated `maxm` was less accurate in our tests. As $U/t$ grows the Hubbard spectrum
approaches the Heisenberg one. The difference falls as $(t/U)^2$ once
$U/t$ is a few tens; below that, higher orders in $t/U$ still matter. The
weight of the steps drops with the double occupancy, and the steps move
with the corrections to $J$. See
`examples/kondo/kondo_third_order_hubbard_VS_heisenberg`.

## Orbital-resolved IETS of a magnetic atom

`dmrgpy.atom` describes a single atom with five $d$ orbitals instead of a
chain. `generate_atom` builds a `Spinful_Fermionic_Chain` whose sites are
the orbitals, with a crystal field `tij`, spin-orbit coupling `soc`, the
interactions `U` and `J`, a magnetic field `B` acting as
$2\mathbf S+\mathbf L$, and `Ne` electrons. Two IETS signals are
available:

```python
from dmrgpy import atom
orbs = ["dxy", "dyz", "dz2", "dxz", "dx2y2"]
tij = np.diag([0.0, 0.05, 0.6, 0.05, 0.6])           # crystal field, eV
fc = atom.generate_atom(orbs=orbs, tij=tij, Ne=2, soc=0.03, U=4., J=0.5)
es = np.linspace(0., 0.1, 301)
x, y = atom.get_spinflip(fc, es=es, iorb=2, delta=1e-3)
x, y = atom.get_orbital_cotunneling(fc, es=es, iorb=2, delta=1e-3)
```

- `get_spinflip`: the spin-flip signal, $\sum_aS_{aa}(\omega)$ built from
  $S^a-\langle S^a\rangle$ on orbital `iorb`.
- `get_orbital_cotunneling`: the orbital cotunneling signal, from
  $c^\dagger_{\texttt{iorb}\,\sigma}c_{j\sigma'}$ summed over the other
  orbitals $j$ and both spins.

`iorb` is the orbital the tip couples to, for example $d_{z^2}$ for a tip
on top of the atom. With a crystal field, different orbitals give
different weights and different peak positions. Both functions use ED.
The low multiplet of an atom is often nearly degenerate, so the remarks
of [Degenerate ground states](correlator-methods.md#degenerate-ground-states) on `dex` and `T` apply here. See
`examples/kondo/atom_iets_orbital_resolved`.
