# Spin chains on a metal

We now take a chain of spins 1/2 on a normal metal, and we put the tip on
one of its spins. The spin under the tip is Kondo coupled to the metal, a
Wilson chain. The other spins see the metal only through the chain. The
Hamiltonian is

$$
H = J_s \sum_{i} \mathbf{S}_i\cdot\mathbf{S}_{i+1} + J_K\, \mathbf{S}_{j}\cdot\mathbf{s}_{0} + B \sum_i S^z_i + \sum_m \epsilon_m f^\dagger_m f_m + \sum_m t_m \left(f^\dagger_m f_{m+1} + \mathrm{h.c.}\right),
$$

with $j$ the spin under the tip, $\mathbf{s}_0$ the spin of the electrons
on the first Wilson site, and $f_m$ the Wilson chain of a flat band of
half-width $D$. The spin $j$ can be any spin of the chain, at the end or
in the middle. The STM spectrum uses the composite tunneling vertex of
[A magnetic atom on a superconductor](superconductors.md#a-magnetic-atom-on-a-superconductor),
with the tip on the spin $j$ and the electron entering at the first Wilson
site.

```python
import numpy as np
from dmrgpy import ysr
fc = ysr.spin_chain_on_metal(3, 5, site=1, Js=0.3, JK=0.4) # 3 spins, metal under the middle spin
fc.maxm, fc.nsweeps = 40, 12
es = np.linspace(-1.0, 1.0, 201)
(e, didv) = ysr.get_stm_spectrum(fc, es, delta=0.03) # tip on the middle spin
print(didv[100]) # 0.080 at zero bias, and 0.510 with site=2
```

The spectrum depends on the spin under the tip. In the ground state of
three spins the two end spins are parallel to the total spin, and the
middle spin is antiparallel to it. So the exchange with the metal is
antiferromagnetic for an end spin and ferromagnetic for the middle spin.
With the metal on an end spin the ground state is a singlet, meaning that
the metal screens the chain. With the metal on the middle spin it is a
triplet. The end spin has peaks close to zero bias, and the middle spin
does not.
On a finite Wilson chain the spectrum is a set of discrete lines, and the
last hopping of the chain, `fc.t_last`, is its energy resolution.

- `ns`, `n`: the number of spins and of Wilson sites. With `ns+n` odd
  the ground state is a doublet.
- `site`: the spin coupled to the metal, where the tip is. The default is
  the last spin.
- `Js`, `JK`: the Heisenberg and the Kondo exchange, antiferromagnetic when
  positive. On the default mesh, `JK*ysr.lambda_factor(Lambda)` stands for
  the continuum $J_K$.
- `B`: a field on the spins only.
- `Lambda`, `D`, `mesh`, `z`: the Wilson chain, as in `kondo_chain`.
- `nkry` (in `get_stm_spectrum`): raise it for sharp lines on a long chain.

The example is `examples/kondo/spin_chain_on_metal_site_resolved`.

## Several spins on the metal

When several spins of the chain touch the metal, each of them is Kondo
coupled to the first site of its own Wilson chain,

$$
H = J_s \sum_{i} \mathbf{S}_i\cdot\mathbf{S}_{i+1} + \sum_{j} J_K\, \mathbf{S}_{j}\cdot\mathbf{s}^{(j)}_{0} + \sum_j H_{\text{metal}}^{(j)},
$$

with $j$ running over the spins on the metal. The metals of different
spins are independent, which is the case of spins far apart on the scale
of the Fermi wavelength. The tip on spin $j$ puts its electron into the
metal of that spin. For a dimer with $J_s$ above the Kondo scale the
ground state is a singlet, and the tip excites the triplet: dI/dV has two
steps at $eV=\pm J_s$, which is how the exchange of a spin dimer is
measured with STM.

```python
fc = ysr.spin_chain_on_metal(2, 5, site=[0, 1], Js=0.4, JK=0.4) # each spin on its own metal
fc.maxm, fc.nsweeps = 64, 16
es = np.linspace(-1.0, 1.0, 201)
(e, didv) = ysr.get_stm_spectrum(fc, es, delta=0.03, imp=fc.impurities[0],
                                 expand_bonds=8, expand_rounds=3) # tip on spin 0
print(didv[100]) # 0.135 at zero bias, and 0.579 with Js=0
```

- `site`: the list of the spins on the metal.
- `JK`: a number, or one value per spin of `site`.
- `order`: where the Wilson chains go in the MPS. `"sides"` (default)
  puts them on the two ends of the chain and gives the best energies,
  `"comb"` each one after its spin, `"linear"` all after the spins, in
  the order of `site`. The order changes the bond dimension a result
  needs, not the result.
- `imp` (in `get_stm_spectrum`): the site of the spin under the tip, one
  of `fc.impurities`; `fc.spin_sites[i]` is the site of spin `i`.
- The STM spectrum by TASK needs the tip spin first in `site` and
  `order="linear"`: each metal keeps its own charge, and in any other
  layout the tangent space of TASK misses most of the spectrum, so
  `get_stm_spectrum` raises there. For another tip, build the chain
  again with that spin first.
- `expand_bonds`, `expand_rounds` (in `get_stm_spectrum`): the other
  route, in any order: `expand_bonds=8, expand_rounds=3` adds most of
  the missing directions, and the call raises when more than a tenth of
  the weight is still missing. Check the result against a larger value
  or against `submode="CVM"` with `fc.cvm_solver="variational"`.

The `submode="NRG"` route takes one metal only.
The example is `examples/kondo/spin_dimer_two_metals`.

## A spin chain between two leads

With the metal under the two end spins, `site=[0, ns-1]`, the chain sits
between two semi-infinite leads, the geometry of a junction. Each lead
can be a different metal, and each one can be a superconductor with the
onsite pairing of `kondo_chain`,

$$
H_{\text{lead}}^{(j)} = \sum_m \epsilon_m N_m + \sum_m t_m \left(f^\dagger_m f_{m+1} + \text{h.c.}\right) + \Delta_j \sum_m \left(f^\dagger_{m\uparrow} f^\dagger_{m\downarrow} + \text{h.c.}\right).
$$

The leads couple to the spins by exchange only, which moves no charge
in or out of a lead. As a result the phase of one pairing can be gauged
away: the energy does not depend on the phase difference of the two
leads, and there is no Josephson coupling through the spins. What the model gives is how
each end spin is screened by its own lead, how a gap suppresses that
screening, and the spin correlations across the junction.

```python
fc = ysr.spin_chain_on_metal(4, 8, site=[0, 3], Js=0.3, JK=0.5,
                             Delta=[0.0, 0.5], Lambda=4.0) # normal | chain | superconductor
fc.maxm, fc.nsweeps = 64, 16
p, w = fc.impurities[1], fc.bath_sites[1][0] # the right spin and its lead
print(fc.vev(fc.Sx[p]*fc.Sx[w] + fc.Sy[p]*fc.Sy[w] + fc.Sz[p]*fc.Sz[w]).real)
```

The binding $\langle \mathbf{S}_{\text{end}}\cdot\mathbf{s}_0\rangle$ of the
right spin to its lead is -0.123 at $\Delta=0$ and -0.034 at
$\Delta=0.5$, while that of the left spin stays at -0.122: the gap
removes the states that screen the spin on one end only.

- `Delta`, `D`, `Lambda`: a number, or one value per spin of `site`, so
  each lead has its own gap, bandwidth and Wilson mesh. They need `site`
  as a list.
- `JK`: as above. On the mean mesh pass `JK*ysr.lambda_factor(Lambda)` of
  each lead to stand for the continuum coupling.
- The Wilson chain resolves energies down to about
  $D\Lambda^{-n/2}$, so it must reach well below the gap and below
  the Kondo scale of each end.
- `subgap_energies` takes one impurity and raises on this chain.
- With a superconducting lead, the STM spectrum runs with
  `mode="ED", submode="CVM"` only, on short chains. The DMRG routes
  raise there, since they do not agree with ED yet. One spin on one
  lead, `spin_chain_on_metal(1, n, site=[0])`, is not concerned: it is
  the chain of `kondo_chain`.
- `ground_level` (in `get_stm_spectrum`, ED only): by default a
  degenerate ground level is averaged with equal weights, the limit
  $T\to 0$. On a symmetric junction the two members of a level can give
  different spectra under one tip.

The example is `examples/kondo/spin_chain_between_metal_and_superconductor`.

## An Anderson level in the chain

The spin under the tip can also be an orbital with a charge, an Anderson
level: an energy $\epsilon_d$, a repulsion $U$ and a hopping $t_D$ onto
the metal,

$$
H_d = \epsilon_d N_d + U n_{d\uparrow} n_{d\downarrow} + t_D \sum_s \left(d^\dagger_s f_{0s} + \mathrm{h.c.}\right),
$$

with the hybridization $\Gamma = \pi\rho t_D^2$. The exchange $J_s$ with
the neighbouring spins acts on the spin of the level. The tip puts its
electron on the level, so dI/dV is the spectral function of the level:
the two Hubbard peaks near $\epsilon_d$ and $\epsilon_d+U$, the Kondo
resonance, and the spin excitations of the chain. Away from
$\epsilon_d=-U/2$, adding and removing an electron cost different
energies, and the spectrum is not symmetric in the bias. At
$U\gg\Gamma$ the level is a Kondo spin with $J_K = 8t_D^2/U$ at
$\epsilon_d=-U/2$, and the chain becomes `spin_chain_on_metal`.

```python
fc = ysr.anderson_spin_chain(3, 3, Js=0.3, ed=-0.4, U=1.6, tD=0.3) # the last spin is a level
fc.maxm, fc.nsweeps = 64, 16
es = np.linspace(-1.5, 1.5, 151)
(e, didv) = ysr.get_stm_spectrum(fc, es, delta=0.04)
print(es[:75][np.argmax(didv[:75])], es[75:][np.argmax(didv[75:])]) # -0.56 and 0.10
```

The NRG route resolves the Kondo resonance of the level, at any
temperature. For one level at $\epsilon_d=-U/2$ the Friedel sum rule
fixes its height, $\pi\Gamma\rho_d(0)=1$ per spin:

```python
Gamma = 0.05 # the hybridization, in units of the half-bandwidth
tD = np.sqrt(2*Gamma/np.pi)*np.sqrt(ysr.lambda_factor(4.0)) # tD on the mesh
fc = ysr.anderson_spin_chain(1, 12, U=0.5, tD=tD, Lambda=4.0, itensor_version=3)
fc.maxm, fc.nsweeps, fc.cutoff = 160, 30, 1e-12
(e, didv) = ysr.get_stm_spectrum(fc, np.array([0.0]), submode="NRG", nz=2)
print(np.pi*Gamma*didv/2) # 1.000
```

- `ed`, `U`, `tD`: the level; `ed` defaults to `-U/2`. On the default
  mesh, `tD*np.sqrt(ysr.lambda_factor(Lambda))` stands for the
  continuum $t_D$.
- `site`: the spin that is a level; a list makes several levels, each on
  its own metal.
- `q` (in `get_stm_spectrum`): the direct tunneling into the metal
  relative to the level, `d^dag + q f^dag_0`, which gives Fano line
  shapes. 0 by default.
- With `submode="NRG"`, `head="dmrg"` only.

The example is `examples/kondo/anderson_level_on_spin_chain`.
