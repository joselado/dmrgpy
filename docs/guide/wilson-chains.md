# Wilson chains and impurity solvers

This page is for choosing the bath of an impurity calculation: the
length, the discretization and the mesh of a Wilson chain, a smooth
continuum, the modes a finite chain drops, and the basis of the bath.

## The Wilson chain

A Wilson chain is a band written as a chain. The band on $[-D,D]$ is cut
at the energies $\pm D\Lambda^{-(m+z)}$, $m=0,1,2,\dots$, with a twist $0\le z<1$,
each interval keeps one level, and the Lanczos tridiagonalization of the
levels gives the onsite energies $\epsilon_n$ and the hoppings
$t_n \sim \Lambda^{-n/2}$. Site $n$ resolves the energy
$D\Lambda^{-n/2}$, so the chain must reach below the smallest scale of
the problem, for example the Kondo temperature. The last hopping is the
energy resolution of the chain.

```python
import numpy as np
from dmrgpy import wilsonchain, ysr
eps, t = wilsonchain.wilson_chain(20, Lambda=4.0) # a flat band on [-1, 1]
print(abs(t[-1])) # the lowest energy the chain resolves
```

- `n`: the number of sites, which sets the lowest energy.
- `Lambda`: a larger value reaches low energies with fewer sites, at the
  price of a coarser band.
- `band`, `dos`: the band and the shape of its density of states, flat
  if not given.

## The mesh of the band

The Wilson chain keeps one level for each interval of the band. Where in
the interval should the level sit? The usual choice is the mean energy.
Then the impurity sees a density of states $\rho/A_\Lambda$ at low
energy, with $A_\Lambda = \frac{1+\Lambda^{-1}}{2(1-\Lambda^{-1})}\ln\Lambda$,
1.155 at $\Lambda = 4$ (`ysr.lambda_factor(Lambda)`). So a
coupling $J$ of the continuum goes on the chain as $J A_\Lambda$. The
levels of the top interval also pile up below the band edge. Zitko and
Pruschke (arXiv:0810.4765) put each level so that the average over the
twist $z$ gives back $\rho$ exactly, the zp mesh. No $A_\Lambda$ is
needed, and the density of states is right up to the band edge, where
the mean mesh is too high (`examples/kondo/wilson_mesh_band_edge`).

- `mesh`: `"mean"` (default) or `"zp"`, in `kondo_chain` as in
  `wilsonchain.wilson_chain`. With `"zp"` the continuum $J$ goes on the
  chain bare, and the twist average gives back the density of states up
  to the band edge, also for a `dos` of `wilson_chain` without a jump
  inside the band.
  A chain of `kondo_chain` stores the factor that applies, $A_\Lambda$
  or 1, as `dos_factor`.
- `z`: the twist of the mesh. One twist moves the low-energy scales by
  up to 13% on the zp mesh, so average over several.

## A smooth continuum

One Wilson chain has a few discrete levels for each factor $\Lambda$ in
energy, so above the gap of a superconductor the coherence peaks are a
comb of poles. As in the numerical renormalization group, we solve one
chain for each of $n_z$ meshes twisted by $z = k/n_z$, broaden each pole
with a log-Gaussian of width $b$, in $\xi = \sqrt{\omega^2 - \Delta^2}$
above the gap, and average. This is what is called z-averaging.

```python
from dmrgpy.ysrtk import zaverage
J, Lambda, Delta = 0.4, 4.0, 0.01
es = Delta*np.linspace(-4, 4, 801)
es, dIdV, info = zaverage.zaverage_stm_spectrum(10, es,
        J=J*ysr.lambda_factor(Lambda), Delta=Delta, Lambda=Lambda,
        nz=4, b=0.4, U=0.3, delta_sub=0.03*Delta, maxm=48, nsweeps=30)
print([np.unique(np.round(s["omega"]/Delta, 4)) for s in info["subgap"]])
```

This prints the subgap poles of each mesh, the Yu-Shiba-Rusinov (YSR)
states, in units of $\Delta$.

- `nz`: number of twisted meshes. Each one is a full DMRG solve.
- `b`: width of the log-Gaussian, $b = 0.4$ with `nz=4`. Within a few
  percent of $\Delta$ above a bound state the curve is high by
  $e^{3b^2/2}$, so take $b = 0.15$ with `nz=16` there.
- `nkry`: the Krylov space of each spectrum. It sets how close to the
  gap edge the continuum is converged, from about $1.3\,\Delta$ at 300.
- `delta_sub`: width given to the subgap peaks, discrete levels at $T=0$.
- `U`: the direct relative to the spin-flip tunneling, as in `get_stm_spectrum`.

`zaverage_stm_spectrum` multiplies the spectrum by the factor of the
mesh, $A_\Lambda$ or 1, so it stands for the continuum density of states
$\rho$. On the default mesh it is not the continuum one within a factor
$\Lambda$ of the band edge $D$.

### Sharp lines

With one relative width $b$ for every pole, a line whose energy the
physics fixes, such as a spin flip in a field, gets the width $b|\omega|$
of the comb of the mesh. On the NRG route of
[The Kondo resonance](nrg.md#the-kondo-resonance) with `head="exact"` and `nz` of 2 or more, and in
`zaverage_stm_spectrum` with `adaptive=True`, each pole gets its own width
$b\,r$, not below `b_min` (0.015), and `adaptive=False` gives $b$ back. Here
$r=|d\omega/dx|/|\omega|$ measures how fast the pole moves when the mesh is
twisted, $x = z\ln\Lambda$, so a pole that follows the mesh has $r = 1$ and keeps $b$ ([Lee and Weichselbaum](https://arxiv.org/abs/1609.01248)).

```python
hb = ysr.kondo_chain(40, J=0.4*ysr.lambda_factor(4.0), Lambda=4.0,
                     B=0.1) # a field B S^z on the spin, about 30 T_K
es = np.geomspace(0.03, 0.3, 200)
for ad in (False, True): # the spin-flip peak: 0.103, 0.407, then 0.099, 0.474
    (e, a) = ysr.get_stm_spectrum(hb, es, submode="NRG", head="exact", nz=4,
                                  adaptive=ad)
    print(e[np.argmax(a)], np.max(a))
```

The peak moves to the field and grows, which is what eight times more
meshes with an eight times smaller $b$ give, the reference curve. The
continuum and the Kondo resonance follow the mesh and keep $b$. No width
moves a pole that the truncation misplaces, so compare two values of `keep`.

## Scans over the gap and the anisotropy

A scan over the gap $\Delta$ or the anisotropy $D_z$, or a bisection of
the critical gap $\Delta_c$, where the ground state changes from the
screened singlet to the free doublet, solves the same chain many times.
The states at two neighboring points are close, so each point starts from
the states of the point before, as in
[Converging the ground state](solver.md).

```python
from dmrgpy.ysrtk import subgapscan
J, Lambda, n = 0.4, 4.0, 14
Jchain = J*ysr.lambda_factor(Lambda)
Deltas = np.logspace(-3, -1, 9)
r = subgapscan.subgap_scan(n, Deltas=Deltas, J=Jchain, Lambda=Lambda,
                           maxm=64, nsweeps=20, nsweeps_warm=6)
tr = subgapscan.find_transition(n, Jchain, Deltas[4], Deltas[5],
                                Lambda=Lambda, maxm=64, nsweeps=20,
                                nsweeps_warm=6)
print(r["E_ysr"]/Deltas, tr["Delta_c"])
```

This gives the YSR energy $E_{\text{odd}} - E_{\text{even}}$ of
`ysr.subgap_energies` at every point, and $\Delta_c = 0.0137$ on this
14-site chain. A warm start
does not see a large jump of the gap, so check a scan with
`cold_every`, which solves every k-th point again from a fresh start and
warns where the warm start stayed in a wrong state. See
`examples/kondo/ysr_transition_scan`.

## Open Wilson chains

In this section, as in the paper, site $k$ sits at $\Lambda^{-k}$ times
the band, so a chain here with $\Lambda$ goes as deep per site as a
Wilson chain of [The Wilson chain](#the-wilson-chain) with $\Lambda^2$. A
chain of $N$ sites stands for the bath at the temperature
$T \sim \Lambda^{-N}$, and the modes below that scale are missing. They
also shift the levels, because the bath correlator at zero frequency,
$\mathrm{Re}\, G_{\text{bath}}(0) = -\int d\omega \, A(\omega)/\omega$,
is not zero when the spectrum $A(\omega)$ is not symmetric, as for every
bosonic bath. So the impurity energy depends on $N$, so on $T$, the
mass-flow problem. We follow Bruognolo et al., arXiv:1611.05291.

The open Wilson chain is a continued fraction of the bath correlator. At
site $k$ the self-energy is split by energy: the part inside the window
$\Lambda^{-(k+1)}$ times the band becomes site $k+1$, the rest stays as
the own bath of site $k$, its fast bath. What is left after the last
site is the slow bath. The renormalized chain keeps only the static
part of the baths it drops, as onsite shifts
$\delta\epsilon_k = \mathrm{Re}\,\Sigma_k(0)$. Chain C0 has no shifts,
C1 the shifts of the fast baths only, C2 also the shift of the slow bath
on the last site. C2 gives $\mathrm{Re}\, G_{\text{bath}}(0)$ exactly at
any length, meaning that a static quantity does not drift with $N$.

```python
owc = wilsonchain.open_wilson_chain(20, Lambda=2.0, band=(0.0, 1.0),
                                    dos=lambda e: e**0.4)
for kind in ["C0", "C1", "C2"]:
    eps, t = owc.renormalized(10, kind=kind)
    print(kind, wilsonchain.chain_green(eps, t).real)

bc = wilsonchain.spin_boson_chain(6, alpha=0.1, s=0.4, Delta=0.1, eps=0.01,
                                  kind="C2", maxnb=8)
bc.maxm = 40
bc.nsweeps = 20
print(bc.vev(bc.x_imp).real)
```

For the sub-Ohmic bath $A \propto \omega^s$ with $s=0.4$ the exact value
is $-(s+1)/s = -3.5$. On 10 sites C0 gives $-2.44$, C1 gives $-3.42$, and
C2 gives $-3.5$ to 1e-15. The second part is the spin-boson model,
$H = -\frac{\Delta_{\rm sb}}{2}\sigma_x + \frac12\sigma_z\left(\epsilon + t_{\text{imp}}(b+b^\dagger)\right) + H_{\text{bath}}$,
a spin with tunneling $\Delta_{\rm sb}$ and bias $\epsilon$, coupled by
$t_{\text{imp}}$ to the first bosonic site $b$ of a C2 chain of 6 sites,
for the bath spectrum $\Gamma(\omega) = 2\alpha\,\omega_c^{1-s}\omega^s$
of strength $\alpha$ and cutoff $\omega_c$. `bc.x_imp` is $\sigma_z$,
and the code prints $\langle\sigma_z\rangle = -0.90$ at $\epsilon = 0.01$.
Its response to the bias on $N$ sites is the susceptibility at
$T \sim \Lambda^{-N}$. For the oscillator of `oscillator_chain` the
susceptibility is known exactly, and C2 gives it at every length, where
the standard chain drifts with $N$.

- `n`, `Lambda`, `band`, `dos`: site $k$ has the energy $\Lambda^{-k}$
  times the band. A bosonic bath has `band=(0, wc)`.
- `kind`: `"C0"`, `"C1"` or `"C2"`; C2 removes the mass flow.
  `anderson_chain` and `boson_bath_chain` take it too. In
  `anderson_chain` the factor per site is $\Lambda^{1/2}$, so `n` and
  `Lambda` mean the same there for every kind.
- `alpha`, `s`, `Delta`, `eps`, `wc` (in `spin_boson_chain`): $\alpha$,
  $s$, $\Delta_{\rm sb}$, $\epsilon$ and $\omega_c$.
- `maxnb`: bosons per chain site. The C2 shift lowers the energy of the
  last site, so that site needs more bosons near a critical point.

What we neglect is the dynamics of the dropped baths: only their static
shift is kept, so the chain has no dissipation. For a fermionic band with
a finite density of states at the Fermi level, C2 is an approximation,
not an identity. For a symmetric band all the shifts vanish, and C0, C1
and C2 are the same chain. See `examples/kondo/open_wilson_chain_mass_flow`.

## A basis for impurity models

In the site basis the bath is a Fermi sea, whose entanglement grows with
its length, so DMRG of an Anderson impurity on a long bath needs a large
`maxm` even though the correlations sit near the impurity. We rotate the
bath with the circuit that writes the ground state without the
interaction, the resonant level model, as an MPS
([Free-fermion states](starting-states.md#free-fermion-states)), into
the orbitals $f^\dagger_r=\sum_iV_{ri}c^\dagger_i$ (Wu et al.,
arXiv:2212.09798). There the resonant level model is a product state but
for the impurity and one partner orbital, and the interacting ground
state is close to it. $V$ leaves the impurity as it is, so $U$ stays
local:

```python
from dmrgpy import fermionchain
n = 32 # the impurity (orbital 0) and 31 bath sites
hc = fermionchain.Spinful_Fermionic_Chain(n)
hc.maxm = 16
hmat = np.zeros((n, n))
for i in range(n-1): hmat[i, i+1] = hmat[i+1, i] = -1.0 # hopping 1, also from the impurity
h = sum(hmat[i, j]*(hc.Cdagup[i]*hc.Cup[j] + hc.Cdagdn[i]*hc.Cdn[j])
        for i in range(n) for j in range(n) if hmat[i, j] != 0)
h = h + 4.0*(hc.Nup[0]-0.5)*(hc.Ndn[0]-0.5) # U=4 on the impurity
basis = hc.get_gaussian_basis(h=hmat, nf=n, fixed=[0]) # circuit of the U=0 state
hc.set_gaussian_basis(basis, h) # sets the rotated H, keeps the basis
e0 = hc.gs_energy()
d = hc.vev(hc.Nup[0]*hc.Ndn[0]) # the impurity is not rotated
n5 = hc.vev(basis.rotate(hc.Ntot[5])) # site 5 of the original bath
```

The rotation is exact, and the reference only decides how weakly
entangled the ground state is. The price is a larger MPO. An operator of
the original bath goes through `basis.rotate`, which `get_kondo_screening`
and `get_kondo_cloud` do themselves. On a uniform bath the gain
in `maxm` is large. On a Wilson chain it is small and the MPO several
times larger, so the site basis stays the better choice there.

- `h=`, `nf=`: the reference, the Slater determinant of `nf` fermions of
  the hopping matrix, at $\epsilon_d=0$ for the particle-hole symmetric
  impurity with $U(n_\uparrow-\frac12)(n_\downarrow-\frac12)$.
- `cm=`: a correlation matrix $\langle c^\dagger_ic_j\rangle$ instead.
- `fixed=`: the orbitals that are not rotated. A term with more than two
  fermion operators must act on them only. A bath may not sit between
  two fixed orbitals, only between them and an end of the chain.

The interacting ground state can also give the basis: `natural_basis()`
builds the circuit of its natural orbitals, with the same fixed orbitals,
and leaves the few that are far from occupation 0 and 1 next to the
impurity:

```python
hc.set_gaussian_basis(hc.gaussian_basis.natural_basis()) # H kept by the chain
e1 = hc.gs_energy()
```

On a Wilson chain, `wilsonchain.anderson_chain(..., basis="gaussian")`
does all of this, with the impurity level `reference_level` of the
reference, by default the Hartree level of a half-filled impurity. Away
from particle-hole symmetry, and for two levels, the best reference
level is not settled. See `examples/kondo/gaussian_basis_anderson`.
