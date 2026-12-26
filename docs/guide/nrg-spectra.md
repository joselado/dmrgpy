# Spin and charge spectra by NRG

On this page we compute how the spin and the charge of an impurity on a
normal metal fluctuate in time: the spectrum of the spin, the spectra
of the charge and of the pairs, and that of the occupation of two
orbitals. We use the NRG of
[The Kondo resonance by NRG](nrg.md), with its full density matrix, on
a spin, an Anderson level or a cluster of orbitals. The metal is a flat
band of half width $D=1$, with the density of states $\rho=1/(2D)$ per
spin. The Kondo coupling $J$ of a spin is passed on the default mesh as
$JA_\Lambda$, with $A_\Lambda$ (`lambda_factor`) the factor by which
the mesh lowers $\rho$, as in
[The Kondo temperature](nrg.md#the-kondo-temperature):

```python
import numpy as np
from dmrgpy import nrgspectral, ysr
A = ysr.lambda_factor(4.0) # A_Lambda of the default mesh
```

## The spin spectral function

Below the Kondo temperature $T_K$, the scale below which the metal
screens the spin, the spin still fluctuates, on the time scale $1/T_K$.
Its spectrum is the imaginary part of the dynamical susceptibility,

$$
\frac{\chi''(\omega)}{\pi}=\sum_{ab}(p_b-p_a)\,\lvert\langle a|S^z|b\rangle\rvert^2\,\delta(\omega-E_a+E_b),
$$

with $|a\rangle$ the eigenstates of the spin and the metal, $E_a$ their
energies, $p_a$ their Boltzmann weights and $S^z$ the spin on the metal.
It is odd in $\omega$, with a peak near $T_K$. For a screened spin, whose
ground state is a singlet, its weights give the local susceptibility,
$\chi_{\text{loc}}=\int d\omega\,\chi''(\omega)/(\pi\omega)$, so the $T_K$
of the local susceptibility, $T_K=w/(4\chi_{\text{loc}})$ with Wilson's
number $w=0.4128$, comes out of the spectrum with no field. The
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
- `S`, `Dz`: spins larger than 1/2 and their anisotropy $D_z(S^z)^2$, one
  value or one per spin.
- `Delta`: the gap of a superconductor in place of the metal, at $T=0$. The
  spin keeps the fermion parity, so its spectrum begins at
  $E_{\text{sub}}+\Delta$, with $E_{\text{sub}}$ the subgap level of the tip
  (`info["E_sub"]`), and not at $\Delta$. When the metal screens the spin,
  `info["static"]` is finite, and a free spin keeps its moment in
  `info["curie"]`. In a field each component has its own threshold,
  `info["edges"]`, since the total $S^z$ is conserved. With a gap we
  recommend `mesh="zp"`, with $J$ itself and no $A_\Lambda$: there
  $E_{\text{sub}}/\Delta$ depends little on `Lambda`.
- `n`, `Lambda`, `nz`, `keep`: the Wilson chain, the meshes and the states
  kept per site, 400 by default, enough for one spin. Without `n` the
  chain is long enough for the temperature; a chain whose last hopping is
  above $T$ warns, since the metal is then a few discrete levels.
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

The charge of a level fluctuates too. Take an Anderson level
$\epsilon_dn+Un_\uparrow n_\downarrow$, with $d_\sigma$ its annihilation
operators, $n_\sigma=d^\dagger_\sigma d_\sigma$, $n=n_\uparrow+n_\downarrow$
its charge, $\epsilon_d$ its energy and $U$ its interaction, on the
metal with the half width $\Gamma$. We describe the charge, and the
pairs, by the pseudospin of the charge,

$$
\eta^z=\frac{n-1}{2},\qquad \eta^+=d^\dagger_\uparrow d^\dagger_\downarrow,
$$

with $\eta^+$ the operator that adds a pair. Both change the number of
electrons by an even number, as $S^z$ does, so the NRG gives their
spectra as in [The spin spectral function](#the-spin-spectral-function),
$\chi''_\eta$ that of $\eta^z$. It is a quarter of the spectrum of the
charge, and its weights give the charge susceptibility, the response of
the charge to a gate that moves the level,
$-\partial\langle n\rangle/\partial\epsilon_d=4\int d\omega\,\chi''_{\eta}(\omega)/(\pi\omega)$,
which gate reflectometry measures on a quantum dot as a quantum
capacitance. The spectrum of $\eta^+$ is that of the pairs, which pair
tunneling probes on a dot with an attractive interaction.

The pseudospin is a spin of its own. On a band symmetric about the Fermi
level, turning the down spin into a hole, $d_\downarrow\to
d^\dagger_\downarrow$ on the level and on the metal, takes $\eta^z$ to
$S^z$, $\eta^+$ to $S^+$, and the level to the symmetric level at $-U$
with a local field $(2\epsilon_d+U)S^z$ on the level. So a level with an
attractive $U<0$ at $\epsilon_d=-U/2$ shows a charge Kondo effect: the
empty and the doubly occupied level play the role of spin up and spin
down, the metal screens this pseudospin, and the charge spectrum has its
peak near the Kondo temperature of the level at $-U$. Away from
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
    np.logspace(-8, 0, 161), st, Gamma, 0.0, D=1.0, Lambda=4.0, nz=8, b=0.3,
    keep=400)
print(es[np.argmax(eta["d"]["zz"])]) # 1.6e-3, the peak of the charge spectrum
print(4*info["static"]["d"]["zz"]) # 444.5, -d<n>/d(ed)
```

The charge susceptibility is $w/T_K$, so the charge Kondo temperature is
$T_K=9.3\times10^{-4}$. It is the $T_K$ of the spin of the level at $U=0.5$,
$\epsilon_d=-0.25$, whose spin spectrum is this charge spectrum pole for
pole. At $U>0$ the roles change: the spin carries the Kondo peak and the
charge fluctuations are suppressed.

- `charges`: `{name: orbitals}` of `dense_cluster_blocks`, the
  pseudospin of the sum of those orbitals, $\eta^z=\sum_i(n_i-1)/2$ and
  $\eta^+=\sum_i d^\dagger_{i\uparrow}d^\dagger_{i\downarrow}$.
- `Gamma`, `D`: the half width $\Gamma=\pi t_D^2/(2D)$ of the level,
  $t_D$ its hopping to the metal, and the half bandwidth.
- `n`, `Lambda`, `nz`, `b`, `keep`: 40 (more when a low $T$ needs it), 2,
  16, 0.15 and 2000 by default, with `D` = 0.5; a single level needs far
  less `keep`.
- `T`, `kind`: as for the spin.
- `eta["d"]` holds `"zz"` ($\eta^z$), `"pm"` (a pair added by $\eta^+$
  at $\omega>0$ and removed by $\eta^-$ at $\omega<0$), `"mp"` and
  `"total"`, the components of a spin.

The same calls take any cluster of
[A cluster of orbitals by NRG](nrg.md#a-cluster-of-orbitals-by-nrg), and
`impurity_spin_spectrum` gives the curves of the spins of `spins=`. See
`examples/kondo/charge_kondo_nrg`.

## The orbital pseudospin

Two orbitals $a$ and $b$ of a cluster carry a third pseudospin, the
orbital one,

$$
\tau^z=\frac{n_a-n_b}{2},\qquad \tau^+=\sum_\sigma d^\dagger_{a\sigma}d_{b\sigma},
$$

with $d_{a\sigma}$ the annihilation operator of orbital $a$ with spin
$\sigma$, $n_a$ its charge and $\tau^+$ the hop of an electron from $b$
to $a$ with its spin. A splitting $\Delta$ of the two orbitals,
$\Delta\tau^z$, acts on it as a field acts on a spin, and the static
$\chi_\tau$ gives the response of the orbitals to it,
$-\partial\langle n_a-n_b\rangle/\partial\Delta=2\chi_\tau$. When the
two orbitals are degenerate, each on a metal of its own with the same
coupling, and the interaction depends on the total charge only, the
metals screen the spin and the orbital pseudospin together. This is the
SU(4) Kondo effect, which transport through carbon nanotube dots shows,
the two valleys being the two orbitals; a field along the tube splits
them, on top of the Zeeman splitting of the spin. The spectra of $\tau$
are then those of the spin of the two orbitals, pole for pole, since the
NRG adds the sites of the two metals in turn, alike.

```python
from functools import reduce
a, z = np.array([[0.0, 1.0], [0.0, 0.0]]), np.diag([1.0, -1.0])
mode = lambda j: reduce(np.kron, [z]*j + [a] + [np.eye(2)]*(3 - j)) # of 4
cu2, cd2 = [mode(0), mode(2)], [mode(1), mode(3)] # orbitals a and b
N = sum(c.T @ c for c in cu2 + cd2) # U = 1, one electron in the two:
E, F, ops = nrgspectral.dense_cluster_blocks(0.5*N @ (N - 2*np.eye(16)),
    cu2, cd2, v=0, v2=1, spins={"S": [0, 1]}, orbitals={"t": (0, 1)})
st2 = nrgspectral.fermion_impurity_shell(E, F, orbitals=ops)
r = nrgspectral.impurity_poles(st2, (0.05, 0.05), D=1.0, Lambda=4.0, n=20,
                               keep=400)
print(nrgspectral.static_susceptibility(r, "t_tauz")
      - nrgspectral.static_susceptibility(r, "S_Sz")) # about 1e-12, SU(4)
```

The difference is zero at any `keep`, but $\chi_\tau$ is not converged
at 400: two metals multiply the states by 16 per pair of sites, and it
is 51, 48, 67, 65, 65 and 66 at `keep` 200 to 4000. Check the curves of
`nrgspectral.impurity_orbital_spectrum(es, st2, (0.05, 0.05), T, D=1.0,
Lambda=4.0, nz=8, b=0.3, keep=keep)` against `keep`.

- `orbitals`: `{name: (a, b)}` of `dense_cluster_blocks`, the pairs of
  orbitals; `v` and `v2` name the orbitals on the two metals, and
  `Gamma` is a pair, the half width of each orbital on its own metal.

## Two spins and the structure factor

Several spins on a metal fluctuate together. The cross spectrum of two
spins $i$ and $j$,

$$
\frac{\chi''_{ij}(\omega)}{\pi}=\sum_{ab}(p_b-p_a)\,\langle a|S^z_i|b\rangle\langle a|S^z_j|b\rangle\,\delta(\omega-E_a+E_b),
$$

says how a fluctuation of one spin moves the other. Summed with phases
it gives the dynamical structure factor
of $N$ spins at the positions $0,\dots,N-1$, at the wave vector $q$,

$$
S(q,\omega)=\frac1N\sum_{ij}\cos\big(q(i-j)\big)\,\frac{\chi''_{ij}(\omega)}{\pi},
$$

and with `kind="S"` the same sum of the correlation functions, which
neutrons measure on a bulk magnet; at $T=0$ the two agree at
$\omega>0$. On a chain of atoms an STM tip measures the diagonal
$\chi''_{ii}$ of the atom under it. For two spins with an
antiferromagnetic exchange $J_s$, the end spin on the metal, $q=\pi$
holds the singlet-triplet excitation near $J_s$, while at $q=0$ the
total spin of the pair fluctuates only through the metal.

```python
(es, cur, info) = nrgspectral.spin_correlations(
    np.logspace(-6, 0, 121), ns=2, n=40, Js=0.05, JK=0.4*A, Lambda=4.0)
S = nrgspectral.structure_factor(cur, [0.0, np.pi])
print(es[np.argmax(S["zz"][1])]) # 0.040, the triplet near Js
print(np.max(S["zz"][0])/np.max(S["zz"][1])) # 0.017, q = 0 is weak
print(info["static"][(0, 1)]["zz"]) # -10.8, the two spins anticorrelated
```

- `ns`, `Js`, `JK`, `B`, `S`, `Dz`, `Delta`: the spins and their couplings,
  as in [The spin spectral function](#the-spin-spectral-function); `site`
  is the spin on the metal, the last one by default.
- `cur[(i, j)]`, $i\le j$: the components of a spin for the pair, with
  $\chi''_{ji}=\chi''_{ij}$; `cur[(i, i)]` is the spectrum of spin $i$.
- `info["static"][(i, j)]`: $\chi_{ij}$, the response of spin $i$ to a
  field on spin $j$.

The first shell holds all the spins exactly, so this route reaches
about six spins. `impurity_spin_spectrum(cross=True)` gives the pairs of
the spins of a cluster of orbitals, which `structure_factor` reads with
`positions={name: x}`. See `examples/kondo/spin_structure_factor_nrg`.
