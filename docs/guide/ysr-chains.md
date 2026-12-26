# Chains and islands on a superconductor

On this page several magnetic atoms sit on a superconductor with gap
$\Delta$, and a spin chain ends on a small superconducting island or
between two leads. Each atom binds a Yu-Shiba-Rusinov (YSR) state, as on
[A magnetic atom on a superconductor](superconductors.md). We ask how
these states hybridize and how the end of a chain is screened. The first
section uses two atoms:

```python
import numpy as np
from dmrgpy import ysr
from dmrgpy.ysrtk import surrogate, paritystate
Delta = 0.1
hc = surrogate.surrogate_kondo_chain(2, J=0.9, Delta=Delta, L=3,
                                     J12=0.2) # two atoms
```

## Several magnetic atoms: the surrogate bath

We now put two or more spins on the superconductor. A Wilson chain per
spin is too long for a chain of atoms, so each spin gets a small bath
instead, the surrogate model of Baran, Frost and Paaske
(arXiv:2307.11646). Seen from the atom, a flat BCS band of half-width $D$
enters only through the function

$$
g(\omega) = \frac{1}{\pi}\int_{-D}^{D} \frac{d\xi}{\xi^2 + \Delta^2 + \omega^2},
$$

on the Matsubara axis. A few BCS levels with the same gap reproduce it,

$$
\tilde g(\omega) = \sum_{l=1}^{L} \frac{\gamma_l}{\xi_l^2 + \Delta^2 + \omega^2},
$$

with levels in pairs $\pm\xi_l$ and one level at $\xi = 0$ when $L$ is
odd. $\gamma_l$ and $\xi_l$ are fitted on $\omega$ from $10^{-3}\Delta$
to $D$. The levels share one $\Delta$, so they form a short chain of $L$
sites with the pairing $\Delta$ on every site, and the spin couples to
its first site. The spin sees the same low-energy Green function as in
the continuum, so the classical YSR energy is right to a few percent of
$\Delta$ for any $D/\Delta$.

The atoms talk to each other in two ways: a hopping $t_b$ between the
first sites of neighbouring baths, which stands for the substrate
between them, and a direct exchange $J_{12}\,\mathbf S_i\cdot\mathbf
S_{i+1}$. In a real metal the first decays as
$\sin(k_F r)/(k_F r)\,e^{-r/\xi_{\text{coh}}}$, with $r$ the distance
between the atoms, $k_F$ the Fermi wave vector and $\xi_{\text{coh}}$ the
coherence length of the superconductor; here it is a parameter.

```python
# the four lowest states of each sector of 2S^z
r = surrogate.sector_energies(hc, mode="ED", sectors=(0, 1, 2), nstates=4)
print({s: (e - r["E0"])/Delta for s, e in r["sectors"].items()})
```

Each spin carries one electron, so the sectors of total $S^z$ are sectors
of the bath parity: with $N$ spins, $2S^z = N + N_{\text{bath}}$ mod 2.
For the dimer, $2S^z = 0$ holds the singlets (and one member of each
triplet), $2S^z = 1$ the odd states, the YSR excitations, and
$2S^z = 2$ the triplets. Here both spins are screened, the two odd states
sit at $0.37\,\Delta$, and a second singlet, the singlet of the two
atomic spins, is at $0.11\,\Delta$. As $J_{12}$ grows this singlet
becomes the ground state, between $J_{12} = 2\,\Delta$ and $3\,\Delta$,
and the odd states move to the gap edge: two spins bound in a singlet
leave no state inside the gap, which is what STM sees on close
antiferromagnetic dimers.

### Hybridized YSR states

The hopping $t_b$ splits the two odd states into a bonding and an
antibonding YSR state, and the subgap peak of $dI/dV$ splits in two. The
splitting is linear in $t_b$. It vanishes at particle-hole symmetry, that is
without a potential scattering $V$ at the atom (in the
zero-bandwidth model the splitting is $t_b\,\lvert u^2 - v^2\rvert$, with
$u$ and $v$ the electron and hole amplitudes of the YSR state on the
coupled site). So it needs `V`.

```python
hc1 = surrogate.surrogate_kondo_chain(2, J=2.0, V=1.0, Delta=Delta, L=2,
                                      t_b=0.1)
hc1.maxm, hc1.nsweeps = 64, 20
es = np.linspace(-1.2*Delta, 1.2*Delta, 241)
es, dIdV = surrogate.get_stm_spectrum(hc1, es, spin=0, delta=0.01*Delta,
                                      U=0.3)
```

This gives the YSR peaks at $\pm 0.57\,\Delta$ and $\pm 0.75\,\Delta$,
against $\pm 0.67\,\Delta$ at $t_b = 0$. On a chain of $N$ atoms the $N$
YSR states form a band, like the modes of an open chain of $N$ sites.
Every state shows at every atom, with the weight of that mode on the
atom: on four atoms the lowest state is about 2.6 times weaker over an
end atom than over a middle one, and the second state is 2.6 times
stronger.

Near a crossing of the two parities a plain solve can mix them, as for
one atom. By default `surrogate.get_stm_spectrum` then takes the ground
state of definite parity, and with `parity=True` it always does
([A ground state of definite parity](superconductors.md#a-ground-state-of-definite-parity)).

- `N`: the number of spins, each $1/2$.
- `J`, `V`: the exchange and the potential scattering in the continuum,
  with $\rho = 1/(2D)$. The bath gets $J W$ and $V W$, where $W$ is the
  weight of the fitted levels.
- `Delta`: the gap of the superconductor.
- `L`: levels per bath (2 by default). Odd $L$ has a level at zero energy
  and the gap edge exactly at $\Delta$; even $L$ puts the gap edge above
  $\Delta$.
- `D`: the half-width of the band.
- `t_b`, `J12`: the coupling of neighbouring atoms through the substrate
  and directly.
- `B`: a field on the spins. With a field, `sector_energies` solves every
  $2S^z$ from $-(N+1)$ to $N+1$.
- `spin`: in `get_stm_spectrum`, the atom under the tip.
- `nkry`: in `get_stm_spectrum`, the size of the Krylov space. By default
  it grows until the spectrum is converged at `delta`. With a value that you
  give, a peak at a different $|eV|$ on the two bias sides means that it is
  too small.

A few levels have no room for the Kondo logarithm between $\Delta$ and
$D$. With $D \gg \Delta$ the surrogate misses the screening: at
$\rho J = 0.15$ it gives a free spin at every $\Delta$, where the Wilson
chain of
[The Yu-Shiba-Rusinov state](superconductors.md#the-yu-shiba-rusinov-state)
has the transition at $\Delta_c = 2\times 10^{-3} D$. With
$\Delta \geq 0.1\,D$ the YSR energy at $L = 4$ agrees with the Wilson
chain to $0.06\,\Delta$, and to $0.01\,\Delta$ when $\Delta$ is above
$D/2$. So use the surrogate for $\Delta$ not much smaller than $D$, or
when the exchange is a parameter to be fitted to the measured YSR energy
rather than derived from the band.

The example is `examples/kondo/ysr_dimer_surrogate`.

## A spin chain on a superconducting island

We now take a chain of $N_s$ spins 1/2 whose last spin sits on a small
superconducting island, and the island leaks into a normal metal.
Everything is one linear chain: first the spins, then the island, then
the Wilson chain of the metal. The Hamiltonian is

$$
\begin{aligned}
H ={}& J_s \sum_{i} \mathbf{S}_i\cdot\mathbf{S}_{i+1} + J_K\, \mathbf{S}_{N_s-1}\cdot\mathbf{s}_{a_0} + B \sum_i S^z_i \\
&+ \sum_{k\in I} \left[\epsilon_I n_k + \Delta\left(c^\dagger_{k\uparrow}c^\dagger_{k\downarrow} + \mathrm{h.c.}\right)\right] + t_I \sum_{k\in I} \left(c^\dagger_{k} c_{k+1} + \mathrm{h.c.}\right) \\
&+ t_c \left(c^\dagger_{a_1} f_0 + \mathrm{h.c.}\right) + \sum_m \epsilon_m f^\dagger_m f_m + \sum_m t_m \left(f^\dagger_m f_{m+1} + \mathrm{h.c.}\right),
\end{aligned}
$$

with $\mathbf{s}_{a_0}$ the spin of the electrons on the first island
site $a_0$, $a_1$ the last island site, and $f_m$ the Wilson chain of a
flat band of half-width $D$. The pairing $\Delta$ is put by hand on the
island and is not self-consistent. The metal has no gap, so there is no
true subgap state: a peak inside the island gap is a resonance, and its
width is the leak into the metal.

Each spin is one electron on its own site, so the total $S^z$ fixes the
fermion parity. The two parities differ by the energy of one
quasiparticle, the lowest Bogoliubov level of island plus metal, and not
by $\Delta$. This level goes to zero with the length of the Wilson
chain. At $\epsilon_I=0$ it alternates with the parity of the number of
island and Wilson sites, and it is much smaller when that number is odd.
On an island chain `ysr.island_energies` gives the sector energies, the
splitting `E_parity`, and its value at $J_K=0$ (`qp_gap`) as a
reference. The STM spectrum on a spin uses the composite tunneling
vertex of
[One spin on a metal](spin-chains-metal.md#one-spin-on-a-metal), and the
electron enters at the first island site.

```python
hc2 = ysr.island_chain(4, 2, 8, Js=0.3, JK=0.6, Delta=0.25, t_island=0.5,
                       t_c=0.1) # 4 spins, 2 island sites, 8 Wilson sites
hc2.maxm, hc2.nsweeps = 60, 12
# hcp: a copy of hc2 in its ground state of definite parity
hcp, info = paritystate.parity_ground_state(hc2)
es = np.linspace(-1.0, 1.0, 201)
(e, didv) = ysr.get_stm_spectrum(hcp, es, delta=0.03) # tip on the end spin
print(hc2.island_gap, info["E_parity"]) # 0.559 and about 0.06
```

The spectrum has peaks from the island levels above `hc2.island_gap`,
and resonances of the end spin inside it. The resonances move to lower
bias as $t_c$ grows: from $\pm 0.38$ at $t_c=0.1$ to $\pm 0.25$ at
$t_c=0.4$. `ysr.island_spin_correlations(hc2)` gives
$\langle \mathbf{S}_a\cdot\mathbf{S}_b\rangle$ over the spins and the
first island site, which says how much of the end spin the island
screens.

At small $\Delta$ the pairing is the only term that changes the number
of electrons, and a sector solve can stop at the wrong parity. Compare
with `mode="ED"` on a short chain, and raise `nsweeps`.

- `ns`, `ni`, `n`: the number of spins, island sites and Wilson sites.
- `Js`, `JK`: the Heisenberg and the Kondo exchange, antiferromagnetic
  when positive.
- `Delta`, `t_island`, `eps_island`: the pairing, hopping and onsite
  energy of the island.
- `t_c`: the hopping from the island into the metal. On the default
  mesh, `t_c*np.sqrt(ysr.lambda_factor(Lambda))` stands for the
  continuum $t_c$, with $\Gamma = \pi\rho t_c^2$.
- `B`: a field on the spins only.
- `Lambda`, `D`, `mesh`, `z`: the Wilson chain, as in `kondo_chain`.
- `nkry` (in `get_stm_spectrum`): the Krylov space of TASK. By default it
  grows until the spectrum is converged at `delta`.

The example is `examples/kondo/spin_chain_on_superconducting_island`.

## A spin chain between two leads

We now take the chain of `ysr.spin_chain_on_metal` of
[Several spins on the metal](spin-chains-metal.md#several-spins-on-the-metal)
with the metal under the two end spins, `site=[0, ns-1]`. The chain sits
between two semi-infinite leads, the geometry of a junction. Each lead
can be a different metal, and each one can be a superconductor with the
onsite pairing of `kondo_chain`,

$$
H_{\text{lead}}^{(j)} = \sum_m \epsilon_m N_m + \sum_m t_m \left(f^\dagger_m f_{m+1} + \text{h.c.}\right) + \Delta_j \sum_m \left(f^\dagger_{m\uparrow} f^\dagger_{m\downarrow} + \text{h.c.}\right).
$$

The leads couple to the spins by exchange only, which moves no charge in
or out of a lead. As a result the phase of one pairing can be gauged
away: the energy does not depend on the phase difference of the two
leads, and there is no Josephson coupling through the spins. What the
model gives is how each end spin is screened by its own lead, how a gap
suppresses that screening, and the spin correlations across the
junction.

```python
hc3 = ysr.spin_chain_on_metal(4, 8, site=[0, 3], Js=0.3, JK=0.5,
                              Delta=[0.0, 0.5], Lambda=4.0)
# normal lead | chain | superconducting lead
hc3.maxm, hc3.nsweeps = 64, 16
p, w = hc3.impurities[1], hc3.bath_sites[1][0] # the right spin and its lead
print(hc3.vev(hc3.Sx[p]*hc3.Sx[w] + hc3.Sy[p]*hc3.Sy[w]
              + hc3.Sz[p]*hc3.Sz[w]).real)
```

The binding $\langle \mathbf{S}_{\text{end}}\cdot\mathbf{s}_0\rangle$ of
the right spin to its lead, with $\mathbf{s}_0$ the spin of the first
site of that lead, is -0.123 at $\Delta=0$ and -0.034 at $\Delta=0.5$,
while that of the left spin stays at -0.122: the gap removes the states
that screen the spin on one end only.

- `ns`, `n`: the number of spins and of Wilson sites per lead. The
  Wilson chain resolves energies down to about $D\Lambda^{-n/2}$, so it
  must reach well below the gap and below the Kondo scale of each end.
- `site`: the spins that carry a lead, `[0, ns-1]` for a junction.
- `Js`: the Heisenberg exchange between the spins.
- `Delta`, `D`, `Lambda`: a number, or one value per spin of `site`, so
  each lead has its own gap, bandwidth and Wilson mesh. They need `site`
  as a list.
- `JK`: as above. On the default mesh pass `JK*ysr.lambda_factor(Lambda)`
  of each lead to stand for the continuum coupling.
- `ground_level` (in `get_stm_spectrum` on ED): a degenerate ground level
  is averaged with equal weights, the limit $T\to 0$
  ([Degenerate ground states](correlator-methods.md#degenerate-ground-states)).

The STM spectrum under one of the end spins is that of
[Several spins on the metal](spin-chains-metal.md#several-spins-on-the-metal).
With a superconducting lead the exact NRG gives it
([The spectrum by NRG](superconductors.md#the-spectrum-by-nrg)), for up to
two leads and down to energies far below the gap:

```python
es = np.linspace(-1.5, 1.5, 201)
es, A = ysr.get_stm_spectrum(hc3, es, submode="NRG", imp=p)
```

The call warns while the curve still moves with `keep`, the states kept per
site. Here half of the default moves it by 8% of its peak.

DMRG gives the spectrum of the finite chain with
`expand_bonds=8, expand_rounds="auto"`, which enlarge the tangent space until
the spectrum stops changing. This is slow, many minutes on this chain. On a
short chain `mode="ED", submode="CVM"` is the reference.

The example is `examples/kondo/spin_chain_between_metal_and_superconductor`.
