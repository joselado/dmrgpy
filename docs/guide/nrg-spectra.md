# Spin and charge spectra by NRG

On this page we compute how the spin and the charge of an impurity on a
normal metal fluctuate in time: the spectrum of the spin, and the
spectra of the charge and of the pairs. We use the NRG of
[The Kondo resonance by NRG](nrg.md), with its full density matrix, on
a spin, an Anderson level or a cluster of orbitals. The Kondo coupling
$J$ of a spin is passed on the default mesh as $JA_\Lambda$:

```python
import numpy as np
from dmrgpy import nrgspectral, ysr
A = ysr.lambda_factor(4.0) # A_Lambda of the default mesh
```

Here $\rho=1/(2D)$ is the density of states per spin of the flat band of
half width $D=1$, and $A_\Lambda$ (`lambda_factor`) the factor by which
the mesh lowers it, as in
[The Kondo temperature](nrg.md#the-kondo-temperature).

## The spin spectral function

The screened spin still fluctuates, on the time scale $1/T_K$. Its
spectrum is the imaginary part of the dynamical susceptibility,

$$
\frac{\chi''(\omega)}{\pi}=\sum_{ab}(p_b-p_a)\,\lvert\langle a|S^z|b\rangle\rvert^2\,\delta(\omega-E_a+E_b),
$$

with $|a\rangle$ the eigenstates of the spin and the metal, $E_a$ their
energies, $p_a$ their Boltzmann weights and $S^z$ the spin on the metal.
It is odd in $\omega$, with a peak near $T_K$. For a screened spin, whose
ground state is a singlet, its weights give the local susceptibility,
$\chi_{\text{loc}}=\int d\omega\,\chi''(\omega)/(\pi\omega)$, so the $T_K$
of the local susceptibility comes out of the spectrum with no field. The
NRG computes it with the full density matrix of
[The Kondo resonance](nrg.md#the-kondo-resonance), with the weights
$p_b-p_a$ in place of the $p_a+p_b$ of a tip, since $S^z$ keeps the
number of electrons and the tunneling vertex of the tip does not. This
route is experimental.

```python
from dmrgpy import nrgspectral
es = np.logspace(-8, 0, 33)
(es, chi, info) = nrgspectral.spin_spectrum(es, ns=1, n=40, JK=0.2*A, Lambda=4.0)
print(es[np.argmax(chi["zz"])]) # 1.8e-5, the peak of chi'', near T_K
print(0.4128/(4*info["static"]["zz"])) # 1.26e-5, T_K = w/(4 chi_loc)
```

The block averages `nz=8` meshes; with `nz=1` the sum gives
$T_K=1.199\times10^{-5}$, the field derivative of
[The Kondo temperature](nrg.md#the-kondo-temperature) on that mesh. Below $T_K$
the spin and the metal form a Fermi liquid, so $\chi''$ is linear at low
energy, with $\chi''(\omega)/(\pi\omega)\to2\chi_{\text{loc}}^2$, the
Korringa-Shiba relation, exact for a wide band. With the lift of the
kernel (`b` below) removed, the ratio of the two sides is 0.95 for an
Anderson level of half width $\Gamma=0.05D$ and 0.99 at $0.01D$. A Kondo
spin obeys it only as $\rho J\to0$: the ratio is 0.90 at $\rho J=0.1$.

- `ns`, `Js`, `JK`, `B`: the spins, their exchange, their coupling to
  the metal and a field $B\sum_iS^z_i$, as in
  [A chain of spins](nrg.md#a-chain-of-spins).
- `n`, `Lambda`, `nz`, `keep`: the Wilson chain, the meshes and the states
  kept per site, 400 by default, enough for one spin.
- `T`: the temperature. The curve is $\chi''/\pi$ itself, with no tip;
  below about $2T$ its shape is that of the kernel, and `info["static"]`
  is the isothermal susceptibility. At $T=0$ the curve is linear below 30
  times the last hopping, as for a screened spin; read a free spin above.
- `b`: the width of the kernel, 0.3 by default. A kernel of width $b$
  puts a linear curve $e^{b^2/2}$ too high, 4.6% at 0.3.
- `kind`: `"chi"` (default), or `"S"`, the structure factor that neutrons
  measure: at $T=0$ it is $\chi''/\pi$ at $\omega>0$ and zero at
  $\omega<0$; its line at $\omega=0$ is `info["elastic"]`.
- `chi` holds `"zz"` ($S^z$), `"pm"` and `"mp"` ($S^+$ and $S^-$) and
  `"total"` = zz + (pm + mp)/2, the $S^{xx}+S^{yy}+S^{zz}$ of
  [Dynamical spin structure factor](dynamical-correlators.md#dynamical-spin-structure-factor).

See `examples/kondo/spin_spectral_function_nrg`.

## The charge and pair spectra

The charge of a level fluctuates too. We describe it, and the pairs, by
the pseudospin of the charge,

$$
\eta^z=\frac{n-1}{2},\qquad \eta^+=d^\dagger_\uparrow d^\dagger_\downarrow,
$$

with $n$ the number of electrons on the level and $\eta^+$ the operator
that adds a pair. Both change the number of electrons by an even
number, as $S^z$ does, so the NRG gives their spectra as in
[The spin spectral function](#the-spin-spectral-function). The spectrum
of $\eta^z$ is a quarter of that of the charge, and its weights give
the charge susceptibility, $\partial\langle n\rangle/\partial\mu=
4\int d\omega\,\chi''_{\eta}(\omega)/(\pi\omega)$, which gate
reflectometry measures on a quantum dot as a quantum capacitance. The
spectrum of $\eta^+$ is that of the pairs, which pair tunneling probes
on a dot with an attractive interaction.

The pseudospin is a spin of its own. If we turn the down spin into a
hole, $d_\downarrow\to d^\dagger_\downarrow$ on the level and on the
metal, $\eta^z$ becomes $S^z$, $\eta^+$ becomes $S^+$, and the level
$\epsilon_d n+Un_\uparrow n_\downarrow$ becomes the symmetric level at
$-U$ in a field $(2\epsilon_d+U)S^z$. So a level with an attractive
$U<0$ at $\epsilon_d=-U/2$ shows a charge Kondo effect: the empty and
the doubly occupied level play the role of spin up and spin down, the
metal screens this pseudospin, and the charge spectrum has its peak at
the Kondo temperature of the level at $-U$. Away from
$\epsilon_d=-U/2$, the term $2\epsilon_d+U$ splits the pseudospin as a
field splits a spin.

```python
cu = np.kron([[0.0, 1.0], [0.0, 0.0]], np.eye(2)) # d_up on |n_up n_dn>
cd = np.kron(np.diag([1.0, -1.0]), [[0.0, 1.0], [0.0, 0.0]]) # d_dn
nu, nd = cu.T @ cu, cd.T @ cd
U, ed, Gamma = -0.5, 0.25, 0.05 # attractive, at ed = -U/2
E, F, ops = nrgspectral.dense_cluster_blocks(ed*(nu + nd) + U*nu @ nd,
                                             [cu], [cd], v=0, charges={"d": 0})
st = nrgspectral.fermion_impurity_shell(E, F, charges=ops)
(es, eta, info) = nrgspectral.impurity_charge_spectrum(
    np.logspace(-8, 0, 33), st, Gamma, 0.0, D=1.0, Lambda=4.0, nz=4, b=0.3,
    keep=400)
print(es[np.argmax(eta["d"]["zz"])]) # 1.8e-3, the peak of the charge spectrum
print(4*info["static"]["d"]["zz"]) # 444, d<n>/dmu
```

The charge susceptibility is $w/T_K$, with $w=0.4128$, so the charge
Kondo temperature is $T_K=9.3\times10^{-4}$. It is the $T_K$ of the
spin of the level at $U=0.5$, $\epsilon_d=-0.25$, whose spin spectrum
is this charge spectrum pole for pole. At $U>0$ the roles change: the
spin carries the Kondo peak and the charge fluctuations are
suppressed.

- `charges`: `{name: orbitals}` of `dense_cluster_blocks`, the
  pseudospin of the sum of those orbitals, $\eta^z=\sum_i(n_i-1)/2$ and
  $\eta^+=\sum_i d^\dagger_{i\uparrow}d^\dagger_{i\downarrow}$; spins
  of the same cluster come with `spins=`, in one call each.
- `Gamma`, `D`: the half width $\Gamma=\pi t_D^2/(2D)$ of the level on
  the metal, with $t_D$ its hopping to the first Wilson site, and the
  half bandwidth.
- `n`, `Lambda`, `nz`, `b`, `keep`: as for the spin; `keep` is 2000 by
  default, which a cluster needs and a single level does not.
- `T`, `kind`: as for the spin. `info["static"]["d"]["zz"]` is a quarter
  of $\partial\langle n\rangle/\partial\mu$.
- `eta["d"]` holds `"zz"` ($\eta^z$), `"pm"` (the pairs added at
  $\omega>0$ and removed at $\omega<0$ by $\eta^+$), `"mp"` and
  `"total"`, the components of a spin.

## Two spins and the structure factor

Several spins on a metal fluctuate together. The cross spectrum of two
spins $i$ and $j$,

$$
\frac{\chi''_{ij}(\omega)}{\pi}=\sum_{ab}(p_b-p_a)\,\langle a|S^z_i|b\rangle\langle a|S^z_j|b\rangle\,\delta(\omega-E_a+E_b),
$$

says how a fluctuation of one spin moves the other, and its weights have
both signs. Summed with phases it gives the dynamical structure factor
of $N$ spins at the positions $0,\dots,N-1$,

$$
S(q,\omega)=\frac1N\sum_{ij}\cos\big(q(i-j)\big)\,\frac{\chi''_{ij}(\omega)}{\pi},
$$

which spin-resolved STM measures on a chain of atoms and neutrons on a
bulk magnet. For two spins with an antiferromagnetic exchange $J_s$, the
end spin on the metal, $q=\pi$ holds the singlet-triplet excitation near
$J_s$, while at $q=0$ the total spin of the pair fluctuates only through
the metal.

```python
(es, cur, info) = nrgspectral.spin_correlations(
    np.logspace(-6, 0, 25), ns=2, n=40, Js=0.05, JK=0.4*A, Lambda=4.0)
S = nrgspectral.structure_factor(cur, [0.0, np.pi])
print(es[np.argmax(S["zz"][1])]) # 0.032, the triplet near Js
print(np.max(S["zz"][0])/np.max(S["zz"][1])) # 0.021, q = 0 is weak
print(info["static"][(0, 1)]["zz"]) # -10.8, the two spins anticorrelated
```

- `ns`, `Js`, `JK`, `site`, `B`: the spins and their couplings, as in
  [The spin spectral function](#the-spin-spectral-function).
- `cur[(i, j)]`, for $i\le j$: the components of a spin for the pair,
  with $\chi''_{ji}=\chi''_{ij}$; `cur[(i, i)]` is the spectrum of spin
  $i$ alone.
- `info["static"][(i, j)]`: $\chi_{ij}$, the response of spin $i$ to a
  field on spin $j$.
- `structure_factor(cur, qs)`: $S(q,\omega)$ at the wave vectors `qs`,
  for each component.

The first shell holds all the spins exactly, so this route reaches
about six spins. `impurity_spin_spectrum(cross=True)` gives the same
pairs for the spins of a cluster of orbitals, in `info["cross"]`.

## Spins and charges of a cluster

The same calls take any cluster of
[A cluster of orbitals by NRG](nrg.md#a-cluster-of-orbitals-by-nrg):
`dense_cluster_blocks(spins={name: orbitals})` and
`fermion_impurity_shell(spins=)` give the spin of a set of orbitals, and
`nrgspectral.impurity_spin_spectrum` its curves; `charges=` and
`impurity_charge_spectrum` do the same for the charge.
