# Excitations and dynamics of infinite chains

We will now see what moves on an [infinite chain](infinite-chains.md): the
bands of its excitations, the spectra that neutrons and ARPES measure, and the
evolution after a sudden change of the Hamiltonian. The last section acts with
operators on the state itself.

## Excitations

In an infinite chain the excitations form bands $E(k)$.
We use the quasiparticle ansatz: one tensor $B$ inserted on top of the
ground state, in a plane wave of momentum $k$. This gives the dispersion
of the lowest modes, as measured by inelastic neutron scattering. On this
page we use a gapped chain, the transverse-field Ising chain
$H=-\sum\sigma^x\sigma^x-g\sum\sigma^z$ at $g=2.5$, in its
paramagnetic phase ($\sigma=2S$). As in
[Building the Hamiltonian](infinite-chains.md#building-the-hamiltonian),
`SxC` acts in the central cell and `SxR` in the next one, and `maxm` is the
bond dimension:

```python
import numpy as np
from dmrgpy import infinitechain
g = 2.5
ict = infinitechain.Infinite_Spin_Chain(["1/2"])
ict.set_hamiltonian(-4.0*ict.SxC[0]*ict.SxR[0] - 2.0*g*ict.SzC[0])
ict.maxm = 4
k = np.pi
ek = ict.excitation_energies(k, n=1)   # n lowest energies at momentum k
gap = ict.excitation_gap()             # minimum over k
```

$k$ is in radians per unit cell. On a fermionic chain the levels of both
fermion parities are returned. A level with one more fermion is at the
momentum $k$ of $\sum_ne^{ikn}c^\dagger_n|\mathrm{GS}\rangle$, and one with
one fermion less at that of $\sum_ne^{ikn}c_n|\mathrm{GS}\rangle$. So the
lowest level of a band insulator follows its band, and that of a
superconductor its quasiparticle energy $E_k$. The calculation takes the
state of VUMPS, the default [solver](infinite-chains.md#two-solvers), and the couplings can have any finite range. The cell
is treated as one site
here, so the cost grows as the product of its local dimensions. A cheaper and rougher
estimate, `local_excitation_gap()`, comes
out about 5 per cent too high. With `window=2` two more free sites on each
side are kept, and it is closer.

## Dynamical structure factor

Each quasiparticle branch $a$ contributes
a delta peak to $S(k,\omega)$ with weight
$w_a=|\langle k,a|O_k|\mathrm{GS}\rangle|^2$, with
$O_k=N^{-1/2}\sum_me^{ikm}O_m$ over the $N$ cells:

$$S(k,\omega)=\sum_aw_a\,\delta(\omega-E_a(k)).$$

```python
ek2, w, total = ict.spectral_weights("Sx", k, n=2, return_total=True)
ks, omegas, S = ict.dynamical_structure_factor("Sx", delta=0.05)  # map in (k, omega)
```

The peaks are exact in momentum and energy. They do not contain the
continuum of two or more particles. `total` is the static structure
factor $\sum_re^{ikr}(\langle O_0O_r\rangle-\langle O\rangle^2)$, so
`w.sum()/total` is the fraction of the weight in the computed branches.
When it is close to 1, a single-mode picture is valid at that $k$. In
`dynamical_structure_factor`, `delta` is a Lorentzian broadening for
plotting. On a fermionic chain a density or
a spin operator gives the branches of even fermion parity. A fermionic
operator (`"C"`, `"Cdag"`) gives the single-particle branches, the peaks
of the spectral function $A(k,\omega)$ measured by ARPES. For `"Cdag"`,
`total` is then $1-n(k)$, with $n(k)$ the occupation of momentum $k$.

![Excitation bands and structure factors of infinite chains](img/infinite-chains_excitations.png#only-light)
![Excitation bands and structure factors of infinite chains](img/infinite-chains_excitations-dark.png#only-dark)

The left panel is the Ising chain above, with `maxm=4`, and the map is
$S^{xx}(k,\omega)$. The VUMPS band (dashed) lies on the exact free-fermion
band $2\sqrt{1+g^2-2g\cos k}$ (dotted) within $10^{-8}$. The right panel is
the spin-1 Heisenberg chain with `maxm=16`, and the map is
$S^{zz}(k,\omega)$ on a log color scale. The magnon branch has its
minimum at $k=\pi$. There it gives the
[Haldane gap](excited-states.md) $0.4098$, against the
reference $0.4105$ (dotted line). Near $k=0$ the weight goes to zero,
because $\sum_jS^z_j$ is conserved. The weak features above the branch
come from higher states of the ansatz. The ansatz does not describe the
two-magnon continuum, which starts at twice the Haldane gap.

??? example "Code of this figure (docs/figures/infinite-chains_excitations/)"

    ```python title="compute.py"
    --8<-- "infinite-chains_excitations/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "infinite-chains_excitations/plot.py"
    ```

See `examples/idmrg/dynamical_structure_factor_tfim`.

## Dynamical correlators

Two methods compute
$\langle O_i(t)O_j\rangle$ and its spectrum in an infinite chain:

```python
es, ys = ict.kpm_finite("Sx", 0, "Sx", 0, n_window=16,
             window_chain_kwargs=dict(maxm=30, nsweeps=15),
             delta=0.3, es=np.linspace(0, 10, 200))
ks, omegas, Skw = ict.td_dynamical_correlator("Sx", 0, "Sx", n_window=32,
             dt=0.1, maxdim=30, x_values=range(-14, 15),
             ks=np.linspace(-np.pi, np.pi, 41), delta=0.5)
```

- `kpm_finite`: the KPM [dynamical correlator](dynamical-correlators.md)
  on an open window of `n_window` cells. Converge it in `n_window`; a small
  `delta` makes the edges matter even for a long window.
- `td_dynamical_correlator`: real-time evolution of a window attached at
  both ends to the infinite environment (Binder and Barthel,
  [arXiv:1804.09163](https://arxiv.org/abs/1804.09163)), with no edges,
  every distance `x` and every momentum `k` from one run. The total time
  `nt*dt`, `nt` steps of length `dt`, sets the resolution: the lines have the width `delta` when
  `delta*nt*dt` is about 5 or more, and a shorter time gives a warning. A
  smaller `delta` then needs a larger `nt`, and a window that holds the
  excitation for that time. The default `delta` is 0.2, and without `nt` the
  time is $6/\delta$. Without `dt` the step follows the energies of the excitations. A warning
  comes when the signal reaches the edge of the window (raise `n_window`) or
  leaves the distances `x_values`.
  `connected=True` (default) subtracts $\langle O_i\rangle\langle O_j\rangle$.
  It returns the one-sided Fourier transform, unlike a finite chain, so
  take the real part of `Skw` for the spectral function. With `T=0.5` the
  average is that of the thermal state at this temperature
  ([Thermal averages](infinite-chains.md#thermal-averages)), and `ict.maxm` is the bond
  dimension of that state. The spectrum then has weight at negative
  $\omega$ too, smaller by $e^{-|\omega|/T}$.
- `ks, es, A = fc.get_spectral_function(delta=0.5)`: the spectral function
  $A(k,\omega)$ of a fermionic chain `fc`, per site that has the operator, the added particle at $\omega>0$ and the
  removed one, which ARPES measures, at $\omega<0$. It is the sum of two such
  window runs per site of the cell, on the momentum per site. The time and the
  window grow as $1/\delta$.

See `examples/idmrg/td_dynamical_correlator` for both.

## Global quench

We will now see how the whole infinite chain evolves after a sudden change
of its Hamiltonian. The chain starts in the ground state of its own $H_0$,
and evolves with another $H_1$,

$$\langle O\rangle(t)=\langle\mathrm{GS}_0|e^{iH_1t}Oe^{-iH_1t}|\mathrm{GS}_0\rangle.$$

Here we quench the field of the Ising chain from the paramagnet, $g=2.5$,
to the ordered phase, $g=0.5$:

```python
h1 = -4.0*ict.SxC[0]*ict.SxR[0] - 2.0*0.5*ict.SzC[0]
ts, mz, info = ict.evolve_and_measure(2*ict.SzC[0], h=h1, nt=20, dt=0.1,
                                      maxdim=60, info=True)
rate = info["loschmidt"]
```

`rate` is the return rate
$-\frac1L\log|\langle\psi(0)|\psi(t)\rangle|^2$, with $L$ the number of
sites. It has a kink at $t\approx1.1$, which is a dynamical quantum phase
transition. For a finite chain the kink is rounded. In the infinite chain
there is also no reflection from an edge. The keywords are:

- `operator`: the operator to measure, or a list of them.
- `h`: the Hamiltonian after the quench, written as in `set_hamiltonian`.
- `nt`, `dt`: the number of times and the time between them. The step of the
  integration is chosen inside.
- `T`: start from the thermal state of $H_0$ at temperature `T`.
- `maxdim`: the bond dimension of the evolution (default `maxm`).
- `info=True`: also return the return rate (at $T=0$), the entanglement
  entropy of a bond, the energy per site, and the weight dropped by the
  truncation.

The entropy grows linearly in time after a quench, so the bond dimension
grows exponentially, and `maxdim` sets the longest time. A warning gives the
time from which the values are not converged. The method is iTEBD (Vidal,
[cond-mat/0605597](https://arxiv.org/abs/cond-mat/0605597)). To start from a
product state, such as the Néel state, we take the ground state of a
staggered field on a cell of two sites.

## Operators on the state, overlaps and sums

Three methods act on the converged state itself. `apply_operator` returns
the result as a new chain, so that `vev` and `correlator` measure it:

```python
flipped = ict.apply_operator(2*ict.SxC[0])   # Pauli X on every site
mzf = flipped.vev("Sz", 0)                   # -<Sz> of ict
f = ict.overlap(flipped)                     # fidelity per site, 0 to 1
```

- `apply_operator(op)`: `op` on the central cell, applied in every cell,
  with `flipped.eta` the change of the norm per cell; give `maxdim=` for
  a gate that entangles neighboring sites.
- `overlap(other)`: the fidelity per site, 1 for the same state, the
  infinite-chain version of [Fidelity susceptibility](fidelity.md). On a
  fermionic chain two states that differ by the total fermion parity count
  as the same state. The two chains may use different solvers and backends.
- `summps(other, weights=(w1, w2))`: the superposition of the two states, for
  example of the up and the down state of a magnet. No local operator joins
  two different states of an infinite chain, so every average is the mean over
  the two with these weights.

The chain that `apply_operator` returns is not a ground state;
`set_hamiltonian()` makes it an ordinary chain again. See
`examples/idmrg/apply_mpo_to_infinite_chain` and
`examples/idmrg/imps_overlap`.
