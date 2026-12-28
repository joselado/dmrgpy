# Spins on a metal

On this page we compute the STM spectrum of a spin, or of a chain of
spins, that is Kondo coupled to a normal metal, exactly in the exchange
and not in perturbation theory. The metal is a Wilson chain, as in
[Kondo screening on a Wilson chain](kondo-screening.md#kondo-screening-on-a-wilson-chain).
One spin 1/2 on the metal is built with:

```python
import numpy as np
from dmrgpy import ysr
J, Lambda = 0.4, 4.0 # rho J = 0.2 in the continuum
hc = ysr.kondo_chain(13, J=J*ysr.lambda_factor(Lambda), Lambda=Lambda)
hc.maxm, hc.nsweeps = 64, 20
```

## One spin on a metal

The chain above is the Kondo model on a Wilson chain,

$$
H = J\, \mathbf{S}\cdot\mathbf{s}_{0} + B S^z + \sum_n \epsilon_n f^\dagger_n f_n + \sum_n t_n \left(f^\dagger_n f_{n+1} + \mathrm{h.c.}\right),
$$

with $\mathbf{s}_0$ the spin of the electrons on the first Wilson site.
The tip electron enters the metal under the spin directly or with a spin
flip, as in the perturbation theory of
[STM spectra of spins](kondo.md), now exact in $J$. This is the
composite tunneling vertex
$X^\dagger_\sigma = \sum_{\sigma'} f^\dagger_{0\sigma'}\left[U\delta_{\sigma'\sigma} + (\boldsymbol\sigma\cdot\mathbf S)_{\sigma'\sigma}\right]/2$,
with $U$ the ratio of direct to spin-flip tunneling, the `U=` of
`get_stm_spectrum`, and with a normal tip at $T=0$

$$
\frac{dI}{dV}(V) \propto \sum_\sigma \sum_n
\left|\langle n|X^\dagger_\sigma|GS\rangle\right|^2 \delta(eV - E_n + E_0)
+ (\text{hole part at } -eV),
$$

meaning that $dI/dV$ is the spectral function of $X$. By default
`get_stm_spectrum` computes it with TASK, the tangent-space Krylov method
of [STM spectra of spins](kondo.md).

```python
es = np.linspace(-0.5, 0.5, 201)
(e, didv) = ysr.get_stm_spectrum(hc, es, delta=0.01)
didv = didv*hc.dos_factor # in units of the continuum density of states
print(didv[100]) # zero bias
```

Below the Kondo temperature $T_K$, the scale below which the spin is
screened, the spin gives a resonance at zero bias, the Kondo resonance,
of width $T_K$. Here $T_K = 3.5\times10^{-3}$, so `delta=0.01` hides the
structure of the resonance. On a finite Wilson chain the spectrum is a
set of discrete lines, and the last hopping of the chain, `hc.t_last`,
is its energy resolution.

- `n`: the number of Wilson sites, the first argument. The chain must
  reach below $T_K$. With `n` odd the ground state is a singlet, as here.
- `J`: the exchange on the chain. On the default mesh the chain acts on
  the spin as a continuum with $\rho J$ smaller by
  $A_\Lambda$ = `ysr.lambda_factor(Lambda)`, 1.155 at $\Lambda=4$, so
  pass `J*ysr.lambda_factor(Lambda)` to stand for $J$ in the continuum,
  and multiply the spectrum by `hc.dos_factor`, the factor of the mesh.
  Here $\rho = 1/(2D)$, so $\rho J = J/2$ for $D = 1$.
- `B`: a field on the spin only.
- `S`: the spin, `"1/2"` by default. For $S>1/2$ the impurity takes 2S
  sites, and `get_kondo_screening` and `get_kondo_cloud`
  ([Kondo screening](kondo-screening.md)) measure their total spin; on
  a Wilson chain the cloud runs over energy shells, not positions.
- `Lambda`, `D`, `mesh`, `z`: the Wilson chain. With `mesh="zp"` pass
  $J$ itself; the meshes are on
  [The mesh of the band](wilson-chains.md#the-mesh-of-the-band).
- `U` (in `get_stm_spectrum`): the ratio of direct to spin-flip
  tunneling in $X$, 0 by default.
- `delta` (in `get_stm_spectrum`): the broadening of each line. Take it
  larger than the spacing of the lines.

The resonance below $T_K$, and at any temperature, is on
[The Kondo resonance by NRG](nrg.md).

## A spin chain on the metal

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
in the middle. The STM spectrum uses the vertex of
[One spin on a metal](#one-spin-on-a-metal),
with the tip on the spin $j$ and the electron entering at the first Wilson
site.

```python
hc1 = ysr.spin_chain_on_metal(3, 5, site=1, Js=0.3, JK=0.4) # 3 spins, metal under the middle spin
hc1.maxm, hc1.nsweeps = 40, 12
es = np.linspace(-1.0, 1.0, 201)
(e, didv) = ysr.get_stm_spectrum(hc1, es, delta=0.03) # tip on the middle spin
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

- `ns`, `n`: the number of spins and of Wilson sites. With `ns+n` odd
  the ground state is a doublet.
- `site`: the spin coupled to the metal, where the tip is. The default is
  the last spin.
- `Js`, `JK`: the Heisenberg and the Kondo exchange, antiferromagnetic when
  positive. On the default mesh, `JK*ysr.lambda_factor(Lambda)` stands for
  the continuum $J_K$.
- `B`: a field on the spins only.
- `S`, `Dz`: the spin, 1/2 by default, and its anisotropy $D_z (S^z)^2$, one
  value or one per spin, for example `S=["1", "1/2"], Dz=[0.1, 0]`.
- `E`, `DM`: the spin-orbit coupling. `E` is the transverse anisotropy
  $E[(S^x)^2-(S^y)^2]$, one value or one per spin, zero for a spin 1/2. `DM` is
  the Dzyaloshinskii-Moriya coupling
  $\mathbf{D}_i\cdot(\mathbf{S}_i\times\mathbf{S}_{i+1})$: a number for a
  vector along $z$, one vector, or one vector per bond.
- `Lambda`, `D`, `mesh`, `z`: the Wilson chain, as in `kondo_chain`.
- `nkry` (in `get_stm_spectrum`): the Krylov space of TASK. By default it
  grows until the spectrum is converged at `delta`.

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
hc2 = ysr.spin_chain_on_metal(2, 5, site=[0, 1], Js=0.4, JK=0.4) # each spin on its own metal
hc2.maxm, hc2.nsweeps = 64, 16
es = np.linspace(-1.0, 1.0, 201)
(e, didv) = ysr.get_stm_spectrum(hc2, es, delta=0.03, imp=hc2.impurities[0],
                                 expand_bonds=8, expand_rounds=3) # tip on spin 0
print(didv[100]) # 0.135 at zero bias, and 0.579 with Js=0
```

- `site`: the list of the spins on the metal.
- `JK`: a number, or one value per spin of `site`.
- `order`: where the Wilson chains go in the MPS, `"sides"` (default),
  `"comb"` or `"linear"`. It changes the bond dimension a result needs,
  not the result.
- `imp` (in `get_stm_spectrum`): the site of the spin under the tip, one
  of `hc2.impurities`; `hc2.spin_sites[i]` is the site of spin `i`.
- `expand_bonds`, `expand_rounds` (in `get_stm_spectrum`): needed here.
  With one metal per spin, the tangent space of TASK misses most of the
  spectrum, and `expand_bonds=8, expand_rounds=3` adds most of the
  missing directions in any `order`; without them, put the tip spin first in
  `site` and take `order="linear"`. TASK is on
  [Choosing a correlator method](correlator-methods.md). Check the
  result against a larger value.

`ysr.get_spin_spectrum(hc2, es)` gives the spectral function of the spins,
$\chi''_{ij}(\omega)/\pi$ for every two of them, and
`ysr.get_impurity_thermodynamics(hc2, T)` the entropy, the moment
$T\chi$ and the specific heat that the spins add to the metal. Both run the
exact NRG on any chain of this page with at most two Wilson chains. The
chain can also be on a [superconductor](superconductors.md) (`Delta=`), and
`charge=True` gives the spectrum of the
[charge](nrg-spectra.md#the-charge-and-pair-spectra) of an Anderson level instead
of its spin. The thermodynamics is averaged over `nz=4` meshes. One mesh leaves an oscillation in
$\ln T$. `mesh_error` of the result estimates this error together with that of
the states cut by `keep`. The NRG takes a `DM` along $z$ only, and not for
two spins on one metal (`shared=`). With `E` the moment $T\chi$ is not computed.

The example is `examples/kondo/spin_dimer_two_metals`. The spectrum below
the Kondo temperature is on
[The Kondo resonance by NRG](nrg.md#a-higher-spin-and-two-spins-on-the-metal).

### Two spins on one metal

When two spins sit on the same metal, a distance $R$ apart, the metal
couples them, which is the RKKY interaction. For a homogeneous metal
with inversion or time-reversal symmetry the two spins see two
independent channels, even and odd, with densities of states
$\rho(1\pm F(\omega))$, where $F(\omega)$ is the average of
$e^{i\mathbf{k}\cdot\mathbf{R}}$ over the states of energy $\omega$
($\cos kR$ in 1D, $J_0(kR)$ in 2D, $\sin(kR)/kR$ in 3D, $k=k(\omega)$).
Each channel is a Wilson chain with first site $f_{\pm,0}$ and weight
$N_\pm = 1\pm\bar F$, $\bar F$ the band average of $F$. The orbital under
the spin at $r_1$ (the first of `site`) and at $r_2$ is
$\psi_{1,2} = (\sqrt{N_+}f_{+,0} \pm \sqrt{N_-}f_{-,0})/\sqrt2$, and the
Kondo term of spin $i$ is $J_K\,\mathbf{S}_i\cdot\mathbf{s}(\psi_i)$, with
$\mathbf{s}(\psi)$ the spin density of $\psi$. With $J_s=0$ the sign of
the correlation of the spins changes with the distance:

```python
from dmrgpy import sharedbath
for kFR in (1.0, 2.0):
    F = sharedbath.nonlocal_ratio(kFR, 1, "linear", 1.0) # a 1D metal, kF R apart
    hc3 = ysr.spin_chain_on_metal(2, 8, site=[0, 1], Js=0.0, JK=0.4,
                                  mesh="zp", shared=F)
    hc3.maxm, hc3.nsweeps = 64, 16
    p, q = hc3.impurities
    print(kFR, hc3.vev(hc3.Sx[p]*hc3.Sx[q] + hc3.Sy[p]*hc3.Sy[q]
                       + hc3.Sz[p]*hc3.Sz[q]).real) # 0.20 and -0.53
```

- `shared`: $F$, a number or a function of $\omega$
  (`sharedbath.nonlocal_ratio`), with `mesh="zp"` for a function.
- `imp` (in `get_stm_spectrum`): the tip electron goes into $\psi_i$.

## An Anderson level in the chain

The spin under the tip can also be an orbital with a charge, an Anderson
level, as in
[Kondo screening on a Wilson chain](kondo-screening.md#kondo-screening-on-a-wilson-chain):
an energy $\epsilon_d$, a repulsion $U$ and a hopping $t_D$ onto
the metal,

$$
H_d = \epsilon_d N_d + U n_{d\uparrow} n_{d\downarrow} + t_D \sum_s \left(d^\dagger_s f_{0s} + \mathrm{h.c.}\right),
$$

with the hybridization $\Gamma = \pi\rho t_D^2$. The exchange $J_s$ with
the neighboring spins acts on the spin of the level. The tip puts its
electron on the level, so dI/dV is the spectral function of the level:
the two Hubbard peaks near $\epsilon_d$ and $\epsilon_d+U$, the Kondo
resonance, and the spin excitations of the chain. Away from
$\epsilon_d=-U/2$, adding and removing an electron cost different
energies, and the spectrum is not symmetric in the bias. At
$U\gg\Gamma$ the level is a Kondo spin with $J_K = 8t_D^2/U$ at
$\epsilon_d=-U/2$, and the chain becomes `spin_chain_on_metal`.

```python
hc3 = ysr.anderson_spin_chain(3, 3, Js=0.3, ed=-0.4, U=1.6, tD=0.3) # the last spin is a level
hc3.maxm, hc3.nsweeps = 64, 16
es = np.linspace(-1.5, 1.5, 151)
(e, didv) = ysr.get_stm_spectrum(hc3, es, delta=0.04)
print(es[:75][np.argmax(didv[:75])], es[75:][np.argmax(didv[75:])]) # -0.56 and 0.10
```

- `ed`, `U`, `tD`: the level; `ed` defaults to `-U/2`. On the default
  mesh, `tD*np.sqrt(ysr.lambda_factor(Lambda))` stands for the
  continuum $t_D$.
- `site`: the spin that is a level; a list makes several levels, each on
  its own metal.
- `q` (in `get_stm_spectrum`): the direct tunneling into the metal
  relative to the level, `d^dag + q f^dag_0`, which gives Fano line
  shapes. 0 by default. Here $U$ is the repulsion of the level, and the
  direct path is `q=`, not the `U=` of a Kondo spin.

The example is `examples/kondo/anderson_level_on_spin_chain`. The
resonance of one level and its height are on
[The Kondo resonance by NRG](nrg.md#an-anderson-level).
