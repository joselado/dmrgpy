# A magnetic atom on a superconductor

On this page a magnetic atom is Kondo coupled to a superconductor with
gap $\Delta$, and it binds a Yu-Shiba-Rusinov (YSR) state inside the
gap. A spin that is only weakly coupled to the substrate is on
[Spin excitations on a superconductor](spin-excitations-sc.md). The atom
is a spin 1/2 on a Wilson chain with a pairing on every site:

```python
import numpy as np
from dmrgpy import ysr
J, Lambda, Delta = 0.4, 4.0, 0.003        # a spin 1/2 on a superconductor
hc = ysr.kondo_chain(14, J=J*ysr.lambda_factor(Lambda), Delta=Delta,
                     Lambda=Lambda)       # with 14 sites of the Wilson chain
hc.maxm, hc.nsweeps = 64, 20
```

## The Yu-Shiba-Rusinov state

The substrate is a BCS band with gap $\Delta$,

$$
H_{\text{band}} = \sum_{k\sigma} \epsilon_k c^\dagger_{k\sigma} c_{k\sigma}
  + \Delta \sum_k \left(c^\dagger_{k\uparrow} c^\dagger_{-k\downarrow} + \text{h.c.}\right),
$$

and the spin couples to it by $J\,\mathbf{S}\cdot\mathbf{s}_0$, with
$\mathbf{s}_0$ the spin of the band electrons at the atom. The pairing
has the same $\Delta$ at every energy, so it is the identity in the
space of the levels and stays onsite under the Wilson map: the BCS band
is the Wilson chain of
[One spin on a metal](spin-chains-metal.md#one-spin-on-a-metal) with the
pairing $\Delta (f^\dagger_{n\uparrow} f^\dagger_{n\downarrow} + \text{h.c.})$
on every site. The Kondo effect screens the spin below the Kondo
temperature $T_K$, while the gap removes the electrons that screen it. So
the spin binds a YSR state inside the gap, and at a gap $\Delta_c$ of a
few $T_K$ the ground state changes from a screened singlet to a free
doublet. The two states have opposite
[fermion parity](topology.md#fermion-parity), so the YSR energy is
$E_{\text{odd}} - E_{\text{even}}$, the difference of the lowest energies
of the two parity sectors. It is the position of the subgap peaks in
$dI/dV$, which STM resolves on single adatoms and molecules.

```python
r = ysr.subgap_energies(hc)
print(r["E_ysr"]/Delta, r["ground_state"])
```

This gives $E_{\text{odd}} - E_{\text{even}} = 0.56\,\Delta$ and a singlet.
At $\Delta = 0.03$ it is $-0.23\,\Delta$, a doublet, so the transition is
in between. Averaged over the twist $z$ of the mesh, the chain gives
$\Delta_c/T_K = 3.94$ for every $\rho J$ from 0.09 to 0.2 with Wilson's
$T_K$, and 3.83 with $T_K$ read from a crossing at $\Lambda = 2$, where the
numerical renormalization group gives 3.7
([The Kondo temperature](nrg.md#the-kondo-temperature)). The absolute
$\Delta_c$ at $\Lambda = 4$ depends on the mesh, so we compare ratios.

- `Delta`: the gap. The chain must reach below it, the last hopping below
  $\Delta/10$ (`hc.reaches_gap`), or the continuum starts above $\Delta$.
- `J`, `mesh`: as in
  [One spin on a metal](spin-chains-metal.md#one-spin-on-a-metal); on the
  default mesh `J*ysr.lambda_factor(Lambda)` stands for the continuum
  $J$, with $\rho = 1/(2D)$ and $D$ the half-width of the band.
- `Lambda`, `n`: the [Wilson chain](wilson-chains.md#the-wilson-chain).
  $\Lambda = 4$ resolves small energy differences better than
  $\Lambda = 2$ at the same `maxm`, because the chain is shorter.
- `nrestart`: in `subgap_energies`, the number of DMRG solves per sector,
  of which the lowest is kept. On a chain that reaches below $\Delta$ the
  two parities differ by at most one quasiparticle, so a warning says
  when $|E_{\text{odd}} - E_{\text{even}}|$ is above the quasiparticle
  gap: one solve stopped in a metastable state, and `nrestart` is the
  keyword to raise.

The energies are differences of two sector ground states of order
$\Delta$, so they need a converged `maxm`.
`examples/kondo/ysr_state_on_superconductor` scans the transition.

## The STM spectrum

The tip couples to the substrate through the composite tunneling vertex
$X$ of [One spin on a metal](spin-chains-metal.md#one-spin-on-a-metal),
and $dI/dV$ is the spectral function of $X$. With a gap it shows the YSR
peaks at $\pm|E_{\text{odd}} - E_{\text{even}}|$, with different heights at
the two signs of the bias, and the coherence peaks above the gap.

```python
es = np.linspace(-0.6, 0.6, 241)
Delta1 = 0.1
hc1 = ysr.kondo_chain(4, J=0.6, Delta=Delta1)
hc1.maxm, hc1.nsweeps = 60, 15
es, dIdV = ysr.get_stm_spectrum(hc1, es, delta=0.01, U=0.3)
Vs, dIdV_sc = ysr.tip_convolution(es, dIdV, 0.1)   # a tip with gap 0.1
```

The chain of 4 sites is a small model that ED can check, not a converged
substrate. Its YSR peak is at $\pm 0.095$, and its strongest one is at
negative bias. `tip_convolution` gives the spectrum with a
superconducting tip of gap $\Delta_t$, where the YSR peaks move to
$\pm(\Delta_t + |E_{\text{odd}} - E_{\text{even}}|)$, here $\pm 0.195$.

- `U`: the ratio of direct to spin-flip tunneling, which sets the
  asymmetry of the YSR peaks.
- `delta`: the broadening of each peak. Above the gap it must be larger
  than the spacing of the discrete levels of the Wilson chain near
  $\Delta$ ([The continuum above the gap](#the-continuum-above-the-gap)).

The many-body spectrum gives each YSR state as a sharp line. See
`examples/kondo/ysr_stm_spectrum`. The width of the peak is on
[The width and height of a YSR peak](ysr-width.md).

## Higher spin and magnetic anisotropy

Many magnetic atoms carry a spin $S > 1/2$ and a uniaxial anisotropy,

$$
H_{\text{imp}} = J\,\mathbf{S}\cdot\mathbf{s}_0 + D_z (S^z)^2 + B S^z .
$$

One channel of electrons screens half a unit of spin. So the screened
state has spin $S - 1/2$, and the free state over the BCS vacuum has spin
$S$. The two states have opposite parity of the bath, so the energy of
the YSR state is again a difference of the lowest energies of two parity
sectors. The anisotropy splits each multiplet according to $|S^z|$. For
$D_z < 0$ the free spin prefers $S^z = \pm S$, and for $D_z > 0$ it
prefers the smallest $|S^z|$. As a result the lowest state of a parity
can sit at any $|S^z|$ up to $S + 1/2$, and one YSR peak splits into
several. Only states that differ from the ground state by
$S^z = \pm 1/2$ give a peak in $dI/dV$.

```python
Delta2 = 0.025
hc2 = ysr.kondo_chain(10, J=J*ysr.lambda_factor(Lambda), Delta=Delta2,
                      Lambda=Lambda, S="1", Dz=0.5*Delta2)
hc2.maxm, hc2.nsweeps = 32, 10
r = ysr.subgap_energies(hc2)
print(r["ground_state"], r["Sz_ground"])
print({s: (e - r["sectors"][0])/Delta2 for s, e in r["sectors"].items()})
```

`r["sectors"]` holds the lowest energy of each sector of $2S^z$, and
`r["Sz_ground"]` the $2S^z$ of the lowest. This gives a free ground state
with $S^z = 0$. The screened doublet ($2S^z = 1$) is $0.17\,\Delta$ above
it, and the free $S^z = \pm 1$ states are $0.33\,\Delta$ above it. So
$dI/dV$ has one pair of YSR peaks, at $\pm 0.17\,\Delta$.
`examples/kondo/ysr_high_spin_anisotropy` scans $D_z$ for $S = 1$. The
screened doublet is the ground state only near $D_z = 0$. For $D_z < 0$
the ground state is the free $S^z = \pm 1$ pair, and for $D_z > 0$ it is
the free $S^z = 0$ state.

At the same $J$, and so the same $T_K$, the transition moves to a larger
gap as $S$ grows. We take 26 sites at $\Lambda = 4$ and $\rho J = 0.1$,
and average $\Delta_c$ over two meshes, $z = 0$ and $z = 1/2$. This gives
$\Delta_c(S)/\Delta_c(1/2) = 1.57$, 2.72 and 5.25 for $S = 1$, 3/2 and 2.
The numerical renormalization group gives 1.59, 2.78 and 5.35, so the
two agree within about 2%.

The bath also renormalizes the anisotropy. Near the transition, on the
free side, the $S^z = \pm 1$ and $S^z = 0$ levels of $S = 1$ move with
$D_z$ at slopes $\langle (S^z)^2 \rangle = 0.86$ and 0.28. So they split
by $0.58\,D_z$ and not by $D_z$. This means that a splitting read off STM
gives a renormalized anisotropy, not the bare one.

- `S`: the impurity spin, `"1/2"` (default), `"1"`, `"3/2"`, `"2"`, or a
  number.
- `Dz`: the uniaxial anisotropy $D_z (S^z)^2$, in energy units.
- `B`: the field on the impurity, $B S^z$. With `B` set, the sectors of
  both signs of $S^z$ are solved.
- `z`: the shift of the logarithmic mesh, in $[0, 1)$. Averaging over $z$
  removes most of the oscillation of $\Delta_c$ with the mesh.

For $S > 1/2$ the sector energies need a larger `maxm`. At $D_z = 0$ the
members of one multiplet have equal energies, so their difference
measures the error.

## The continuum above the gap

For the continuum near the gap edge the chain must reach below $\Delta$
(`hc.reaches_gap`). On a shorter chain the lowest levels are strongly
coupled to the spin, and the YSR state can sit above $\Delta$. The YSR
state takes weight from the gap edge. There the density at the atom goes
to zero as $\sqrt{\omega - \Delta}$, with $\omega$ the energy, and the
coherence peak becomes a broad maximum at about $2\Delta$. A smooth
continuum comes from an average over `nz` twisted meshes,
`zaverage.zaverage_stm_spectrum`, the method of
[A smooth continuum](wilson-chains.md#a-smooth-continuum). The energy of
the YSR state changes from one mesh to the other, so average it over $z$
as well.

## The spectrum by NRG

The numerical renormalization group (NRG) of
[The Kondo resonance](nrg.md#the-kondo-resonance) resolves every scale of
the chain down to below the gap. So it gives the YSR peaks and the
continuum together. For a band symmetric about the Fermi level, we write
the electron $f_{n\sigma}$ of Wilson site $n$, with $n=0$ at the atom,
with new fermions $\tilde c_{n\sigma}$ and $s_n=(-1)^n$:

$$
f^\dagger_{n\uparrow}=\frac{\tilde c^\dagger_{n\uparrow}+s_n\tilde c_{n\downarrow}}{\sqrt2},\qquad
f^\dagger_{n\downarrow}=\frac{\tilde c^\dagger_{n\downarrow}-s_n\tilde c_{n\uparrow}}{\sqrt2}.
$$

This is the transformation of Hecht, Weichselbaum, von Delft and Bulla
([arXiv:0803.1251](https://arxiv.org/abs/0803.1251)). It keeps the
hopping between neighbouring sites and the spin of every site. The
pairing becomes the staggered onsite energy $-s_n\Delta(\tilde N_n-1)$,
with $\tilde N_n$ the number of $\tilde c$ electrons on site $n$. So the
$\tilde c$ chain conserves its charge, and the NRG of a metal runs on it.
The vertex $X^\dagger$ is a creation plus an annihilation operator of the
$\tilde c$ fermions. They change the charge by $+1$ and $-1$, so they do
not interfere. $dI/dV$ is then the half sum of two spectra: the creation
part at the energy $\omega$, and the adjoint of the annihilation part at
$-\omega$. The YSR peaks come out as lines, and the continuum is
broadened in $\xi=\sqrt{\omega^2-\Delta^2}$.

```python
es = np.linspace(-4*Delta, 4*Delta, 161)
es, dIdV, nrg = ysr.get_stm_spectrum(hc, es, submode="NRG", U=0.3,
                                     delta_sub=0.01*Delta, return_poles=True)
print(nrg["E_sub"][0]/Delta, nrg["E_sub_mean"]/Delta)  # 0.5606, 0.571
print(nrg["subgap"][0])  # the YSR lines of the first mesh
```

On the mesh of `hc` the YSR energy is $0.5606\,\Delta$, that of the
sector solves above, and the average over four meshes is $0.571\,\Delta$.
The line at $+0.56\,\Delta$ is the stronger one, with a weight of 0.0116
against 0.0095, in the units of `dIdV` times energy. `dIdV` draws the
lines as Lorentzians of half width `delta_sub`, on top of the continuum.

- `stop_gap`: the chain ends at the scale `stop_gap*Delta`, 1/50 by
  default; a warning says when a YSR level still moves at the end.
- `keep`: the states kept at each NRG step, 1000 by default.
- `nz`, `b`: the number of twisted meshes and the broadening in $\xi$, 4
  and 0.4.
- `T`: the temperature. At $T>0$ the result is $dI/dV$ with the Fermi
  function of a normal tip.

This needs the symmetric band and spins 1/2 coupled by exchange, with one
spin on the superconductor. For other models, ED of a short chain is the
reference.

## A ground state of definite parity

Every tunneling vertex adds or removes one electron, so it changes the
fermion parity. On a ground state of definite parity there is no elastic
weight, $\langle X\rangle = 0$. Near the singlet-doublet transition the
two parities are almost degenerate, and a DMRG solve from a random start
can stop at a mixture $a|\text{even}\rangle + b|\text{odd}\rangle$. Then
$dI/dV$ has a false peak at zero bias, and the YSR pole splits and moves.
With `parity=True` the ground state is solved inside its parity sector
instead, the lowest of the $2S^z$ sectors of `ysr.subgap_energies`, and
the correlator starts from it.

```python
from dmrgpy.ysrtk import zaverage, ysrcurrent, paritystate
Delta3 = 0.1
hc3 = ysr.kondo_chain(8, J=0.6*ysr.lambda_factor(Lambda), Delta=Delta3,
                      Lambda=Lambda)
hc3.maxm, hc3.nsweeps = 60, 15
poles = zaverage.stm_poles(hc3, U=0.3, nkry=100, parity=True)
p = ysrcurrent.rate_parameters(poles, Delta3, Lambda=Lambda)
print(p["eps"]/Delta3, p["u2"], p["v2"])
# hcp: a copy of hc3 in its ground state of definite parity
hcp, info = paritystate.parity_ground_state(hc3)
es = np.linspace(-0.004, 0.004, 401)
es, dIdV = ysr.get_stm_spectrum(hcp, es, delta=1e-4, U=0.3)
```

This chain is close to the transition, with $\epsilon = 0.0190\,\Delta$.
`zaverage.stm_poles` gives the poles of $dI/dV$, and `rate_parameters`
reads off them the energy $\epsilon$ of the YSR pole and its weights
$u^2$ at positive and $v^2$ at negative bias. In the parity sector the
elastic weight is zero, there is one YSR pole on each bias side, and
$u^2 = 0.334$, $v^2 = 0.196$.
`ysr.get_stm_spectrum` has no `parity=`, so we give it the copy of the
chain that `paritystate.parity_ground_state` returns.
