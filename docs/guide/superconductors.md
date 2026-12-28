# A magnetic atom on a superconductor

On this page a magnetic atom is Kondo coupled to a superconductor with
gap $\Delta$, and it binds a Yu-Shiba-Rusinov (YSR) state inside the
gap; the last section puts a level between two superconductors. A spin
weakly coupled to the substrate is on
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
on every site, with $f_{n\sigma}$ the electron on site $n$ of the chain. The Kondo effect screens the spin below the Kondo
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
in between.

- `Delta`: the gap. The chain must reach below it, the last hopping below
  $\Delta/10$ (`hc.reaches_gap`), or the continuum starts above $\Delta$.
- `J`, `mesh`: as in
  [One spin on a metal](spin-chains-metal.md#one-spin-on-a-metal); on the
  default mesh `J*ysr.lambda_factor(Lambda)` stands for the continuum
  $J$, with $\rho = 1/(2D)$ and $D$ the half-width of the band.
- `Lambda`, `n`: the [Wilson chain](wilson-chains.md#the-wilson-chain);
  $\Lambda = 4$ needs a shorter chain than $\Lambda = 2$ at the same `maxm`.
- `ysr.anderson_spin_chain(1, n, ed=..., U=..., tD=..., Delta=...)` in the
  place of `kondo_chain` is an Anderson level on the superconductor.
- `ysr.spin_chain_on_metal(ns, n, site=[k], Delta=...)` is a chain of spins
  with one of them on a superconductor, and
  `ysr.anderson_spin_chain(ns, n, site=k, Delta=...)` has an Anderson level
  there. `r["E_ysr"]` is then the difference between the lowest energies with
  an even and an odd number of electrons in the superconductor.
- `nrestart`: in `subgap_energies`, the number of DMRG solves per sector,
  of which the lowest is kept; a warning names it when
  $|E_{\text{odd}} - E_{\text{even}}|$ is above the quasiparticle gap.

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

See `examples/kondo/ysr_stm_spectrum`, and for the width of the peak
[The width and height of a YSR peak](ysr-width.md).

## Higher spin and magnetic anisotropy

Many magnetic atoms carry a spin $S > 1/2$ and a uniaxial anisotropy,

$$
H_{\text{imp}} = J\,\mathbf{S}\cdot\mathbf{s}_0 + D_z (S^z)^2 + B S^z .
$$

One channel of electrons screens half a unit of spin. So the screened state
has spin $S - 1/2$, and the free state over the BCS vacuum has spin $S$. The
two states have opposite parity of the bath, so the energy of the YSR state
is again a difference of the lowest energies of two parity sectors. The
anisotropy splits each multiplet according to $|S^z|$. For $D_z < 0$ the
free spin prefers $S^z = \pm S$, and for $D_z > 0$ it prefers the smallest
$|S^z|$. As a result the lowest state of a parity can sit at any $|S^z|$ up
to $S + 1/2$, and one YSR peak splits into several. Only states that differ
from the ground state by $S^z = \pm 1/2$ give a peak in $dI/dV$.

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
- `Dz`, `E`: the uniaxial anisotropy $D_z (S^z)^2$ and the transverse one
  $E[(S^x)^2-(S^y)^2]$, in energy units. With `E` the sectors are the two
  fermion parities.
- `B`: the field on the impurity, $B S^z$. With `B` set, the sectors of
  both signs of $S^z$ are solved.
- `z`: the shift of the logarithmic mesh, in $[0, 1)$. Averaging over $z$
  removes most of the oscillation of $\Delta_c$ with the mesh.

For $S > 1/2$ the sector energies need a larger `maxm`; at $D_z = 0$ the
spread of the members of one multiplet measures the error.

## The continuum above the gap

The YSR state takes weight from the gap edge. There the density at the
atom goes to zero as $\sqrt{\omega - \Delta}$, with $\omega$ the energy,
and the coherence peak becomes a broad maximum at about $2\Delta$. The
chain must reach below $\Delta$ (`hc.reaches_gap`), or its lowest levels
are strongly coupled to the spin and the YSR state can sit above $\Delta$.
A smooth continuum is an average over `nz` twisted meshes,
`ysrtk.zaverage.zaverage_stm_spectrum`, the method of
[A smooth continuum](wilson-chains.md#a-smooth-continuum); the YSR energy
changes from mesh to mesh, so average it over $z$ as well.

## The spectrum by NRG

The numerical renormalization group (NRG) of
[The Kondo resonance](nrg.md#the-kondo-resonance) resolves every energy
scale down to below the gap, so it gives the YSR lines and the continuum
together. A rotation that mixes the electron and the hole of each site,
with a sign that alternates from site to site (Hecht, Weichselbaum, von
Delft and Bulla, [arXiv:0803.1251](https://arxiv.org/abs/0803.1251)),
turns the pairing into an onsite energy $\mp\Delta$ that alternates
along the chain, and leaves the hopping and the exchange unchanged. The
rotated chain conserves its charge, so the NRG of a metal runs on it. An
onsite energy of the band would become a pairing, so the band must be
symmetric. The YSR states come out as lines, and the continuum is
broadened in $\xi=\sqrt{\omega^2-\Delta^2}$. This route is experimental.

```python
es = np.linspace(-4*Delta, 4*Delta, 161)
es, dIdV, info = ysr.get_stm_spectrum(hc, es, submode="NRG", U=0.3,
                                      return_poles=True)
print(info["E_sub"][0]/Delta, info["E_sub_mean"]/Delta)  # 0.5606, 0.571
print(info["subgap"][0])  # the YSR lines of the first mesh
```

On the mesh of `hc`, $|E_{\text{odd}}-E_{\text{even}}|$ is
$0.5606\,\Delta$, that of the sector solves above, and the average over
four meshes is $0.571\,\Delta$. Here the line at positive bias is the
stronger one. `dIdV` draws each line as a Lorentzian on top of the
continuum, as the ED route of `get_stm_spectrum` does.

- `delta`: the half width of a YSR line at $T=0$, by default 2% of the
  range of `es`, the default of the ED route.
- `return_poles`: also returns `info`, with the YSR lines `subgap` (`omega`, `weight`) and
  `E_sub` $=|E_{\text{odd}}-E_{\text{even}}|$ of each mesh, and the mean `E_sub_mean`.
  A warning says when the meshes are on two sides of the parity transition.
- `stop_gap`: the NRG builds its own Wilson chain on the mesh of `hc`,
  down to the scale `stop_gap*Delta` (1/50 by default), so the length of
  `hc` does not enter; a warning says when a YSR level still moves at the end.
- `keep`: the states kept at each NRG step, 1000 by default; a warning
  says when the YSR energy still moves with it.
- `nz`, `b`: the number of twisted meshes (4) and the broadening in $\xi$ (0.4).
- `T`: the temperature; at $T>0$ the result is $dI/dV$ with a normal tip.

The same call takes a spin $S>1/2$ with its anisotropy
(`kondo_chain(S=1, Dz=...)`), an Anderson level on the superconductor
(`anderson_spin_chain(Delta=...)`), and a chain of spins with two of them on
the metal, each on a superconductor of its own (`Delta` is a number or one
value per lead) or both on one (`shared=`). With two spins on the metal `imp`
picks the one under the tip, 2000 states are kept by default, and the run is
slower. When only one of the two leads is a superconductor
(`Delta=[0.02, 0]`), the spectrum has no gap, and the keywords are those of a
normal metal. A lead given by hand (`wilson=(eps, t)`, its
onsite energies and hoppings) may have an asymmetric band and runs once, on
one mesh. A chain with larger spins on the superconductor is
`spin_chain_on_metal(2, 5, site=[0], S=["1", "1/2"], Dz=[0.1, 0], Delta=0.02)`.
`ysr.get_anomalous_spectrum(hc, es)` gives the anomalous part of the same
vertices, where a pair tunnels. It has a sign on each YSR line.
`ysr.get_spin_spectrum(hc, es, keep=500)` and
`ysr.get_impurity_thermodynamics(hc, T, keep=500)` of
[Several spins on the metal](spin-chains-metal.md#several-spins-on-the-metal)
take these chains too. A larger `keep` needs much more memory, and
`info["keep_change"]` of the spectrum says how far it still moves. The spin
spectrum starts at the lowest excitation that keeps the parity, not at the YSR
energy. For other models, ED of a short chain is the reference.

## A ground state of definite parity

Every tunneling vertex adds or removes one electron, so it changes the
fermion parity. On a ground state of definite parity there is no elastic
weight, $\langle X\rangle = 0$. Near the singlet-doublet transition the
two parities are almost degenerate, and a DMRG solve from a random start
can stop at a mixture $a|\text{even}\rangle + b|\text{odd}\rangle$. Then
$dI/dV$ has a false peak at zero bias, and the YSR pole splits and moves.
With `parity=True` the ground state is solved inside its parity sector
instead, the lowest of the $2S^z$ sectors of `ysr.subgap_energies`, and
the correlator starts from it. By default `zaverage.stm_poles` does this
only when the plain solve gives a mixture.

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
`zaverage.stm_poles` gives the poles of $dI/dV$, and `rate_parameters` reads
off them the energy $\epsilon$ of the YSR pole and its weights $u^2$ at
positive and $v^2$ at negative bias. In the parity sector the elastic weight
is zero, there is one YSR pole on each bias side, and $u^2 = 0.334$,
$v^2 = 0.196$. `ysr.get_stm_spectrum` has no `parity=`, so we give it the
copy of the chain that `paritystate.parity_ground_state` returns.

## A Josephson junction

We will now put a level between two superconductors, with the pairing
$\Delta_j f^\dagger_{n\uparrow} f^\dagger_{n\downarrow} + \text{h.c.}$ on
every site of lead $j$ and $\Delta_j = |\Delta_j| e^{i\phi_j}$. A phase
common to all leads is a gauge, so with two leads only
$\phi = \phi_1 - \phi_0$ enters. At zero bias a supercurrent flows, the dc
Josephson effect, and the current from lead 1 into the level is
$I = (2e/\hbar)\,\partial F/\partial \phi$, meaning that it is the slope
of the free energy $F$ against the phase. Its maximum over $\phi$, the
critical current, is what the switching current of the junction
measures. We take an
[Anderson level](spin-chains-metal.md#an-anderson-level-in-the-chain) at
its symmetric point, with the onsite repulsion $U_d$:

```python
from dmrgpy import nrgspectral, nrgpairing
cu = np.kron([[0.0, 1.0], [0.0, 0.0]], np.eye(2)) # d_up on |n_up n_dn>
cd = np.kron(np.diag([1.0, -1.0]), [[0.0, 1.0], [0.0, 0.0]]) # d_dn
nu, nd = cu.T @ cu, cd.T @ cd
Delta_j, Gamma_j = (0.1, 0.1), (0.03, 0.03) # gap and width of each lead
phases = np.pi*np.array([0.25, 0.5, 0.75])  # the phase of lead 1
for Ud in (0.0, 0.25):
    blocks = nrgspectral.dense_cluster_blocks(-Ud/2*(nu + nd) + Ud*nu @ nd,
                                [cu], [cd], v=0, v2=0, tips={"d": 0})
    # states labeled by fermion parity, as a lead with a pairing needs
    st = nrgspectral.fermion_impurity_shell(*blocks, parity=True)
    ph, I, info = nrgpairing.josephson_current(st, Delta_j, Gamma_j, phases,
                                               D=1.0, info=True)
    print(Ud, I, info["parity"][0])
```

`I` is $\partial F/\partial\phi$, the current in units of $2e/\hbar$. With
$U_d=0$ it is positive, $0.0107$ at $\phi=\pi/2$: a 0 junction, whose $F$
has its minimum at $\phi=0$. With $U_d=0.25$ the level carries a local
moment, the ground state is the odd doublet (`info["parity"]` is 1 at
every phase), and the current is negative, $-0.0016$ at $\phi=\pi/2$: a
$\pi$ junction. Close to the transition the meshes of the average can have
ground states of different parity. The mean is then the current of neither
phase, a warning says so, and `info["I_z"]` and `info["parity"]` give each
mesh. The spectral function of the level, with its Andreev
levels inside the gap, is
`nrgpairing.junction_spectrum(es, st, Delta_j, Gamma_j, D=1.0, delta_sub=0.002)`
on a grid `es` of a few gaps, summed over both spins, with `delta_sub` the half
width of the Andreev lines, which are not drawn without it.
This route is experimental.

- `v`, `v2`, `v3`: the orbitals of the cluster, or combinations of them,
  that touch lead 0, 1 and 2; `tips` names the orbital of the spectrum.
- `Delta`, `Gamma`, `D`: per lead, the gap $\Delta_j$, complex for a
  phase, and the half width $\Gamma_j = \pi t_j^2/(2D)$ of the level, with
  $t_j$ the hopping to lead $j$; and the half bandwidth $D$ of the leads
  (0.5 by default).
- `phases`, `T`: the phases of the last lead, the others keeping those of
  `Delta`, and the temperature.
- `keep` (1600): the states kept at each step; a warning says when the
  current or the parity of the ground state still moves with it. Three
  leads are not converged at the default.
- `nz`, `Lambda` (4): the twisted meshes, 2 for two leads and 3 for three
  (4 and 6 in `junction_spectrum`), and the mesh of the leads, see
  [Wilson chains](wilson-chains.md).

`examples/kondo/josephson_junction_nrg` draws $I(\phi)$ of both junctions.
