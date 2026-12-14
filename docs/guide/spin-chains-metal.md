# Spins on a metal

## One spin on a metal

The STM spectrum comes from the composite tunneling operator of the
Kondo section, now exact in $J$. The tip electron enters the substrate
under the spin directly or with a spin flip,
$X^\dagger_\sigma = \sum_{\sigma'} f^\dagger_{0\sigma'}\left[U\delta_{\sigma'\sigma} + (\boldsymbol\sigma\cdot\mathbf S)_{\sigma'\sigma}\right]/2$,
and with a normal tip at $T=0$

$$
\frac{dI}{dV}(V) \propto \sum_\sigma \sum_n
\left|\langle n|X^\dagger_\sigma|GS\rangle\right|^2 \delta(eV - E_n + E_0)
+ (\text{hole part at } -eV),
$$

meaning that $dI/dV$ is the spectral function of $X$. It shows the YSR
peaks at $\pm|E_{\text{odd}} - E_{\text{even}}|$ with different heights at
the two signs of the bias, and the coherence peaks above the gap.

- `J`: the exchange on the chain. On the default mesh the chain acts on
  the spin as a continuum with $\rho J$ smaller by $A_\Lambda$, so pass
  `J*ysr.lambda_factor(Lambda)` to stand for $J$ in the continuum. With
  `mesh="zp"` pass $J$ itself; `fc.dos_factor` is the factor that applies.
  Here $\rho = 1/(2D)$, so $\rho J = J/2$ for $D = 1$.
- `mesh`: where each interval of the band keeps its level, `"mean"`
  (default) or `"zp"` (the representative energy of Zitko and Pruschke,
  flat band only). See "The mesh of the band" below.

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
[A magnetic atom on a superconductor](#one-spin-on-a-metal),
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
