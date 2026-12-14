# Wilson chains and impurity solvers

## The Wilson chain

- `Lambda`: the discretization. A larger value reaches low energies with
  fewer sites, at the price of a coarser band.
- `B`: a field $B S^z$ on the impurity, and a rigid shift $\pm B$ of the
  bath bands.
- `dos`: a function giving the shape of the density of states, flat if
  not given.

### The mesh of the band

The Wilson chain keeps one level for each interval of the band. Where in the interval should the level sit? The usual choice is the mean energy. Then the impurity sees a density of states $\rho/A_\Lambda$ at low energy, with

$$
A_\Lambda = \frac{1+\Lambda^{-1}}{2(1-\Lambda^{-1})}\ln\Lambda ,
$$

which is 1.155 at $\Lambda = 4$. The levels of the top interval also pile up below the band edge. Zitko and Pruschke choose the energy $E(z)$ of each level so that the average over the twist $z$ gives back $\rho$ exactly, $\int_{I}\rho\,d\epsilon / |dE/dz| = \rho(E)$. For a flat band every interval below the top then sits at its logarithmic mean. The top interval $[D\Lambda^{-z}, D]$ sits at $E_1 = D[(1-\Lambda^{-z})/\ln\Lambda + 1 - z]$, with $z=1$ in this formula for the untwisted mesh. No $A_\Lambda$ is needed, and the band edge is right.

```python
import numpy as np
from dmrgpy import wilsonchain, ysr
from dmrgpy.ysrtk import zaverage
xi = np.array([0.01, 0.5, 0.7, 0.9])
w = np.sqrt(xi**2 + 1e-3**2)
for mesh in ["mean", "zp"]:
    A = 0*xi
    for z in zaverage.twists(16):
        eps, t = wilsonchain.wilson_chain(20, Lambda=4.0, z=z, mesh=mesh)
        e, wt = zaverage.bdg_poles(eps, t, 1e-3)
        A = A + zaverage.broaden_poles(w, e, wt, b=0.15, omega0=abs(t[-1]), gap=1e-3)[0]/16
    print(mesh, A*xi/w*(ysr.lambda_factor(4.0) if mesh == "mean" else 1.0))
```

This prints the density of states per spin on the first chain site of a superconductor with $\Delta = 10^{-3}$, as a function of the normal-state energy $\xi = \sqrt{\omega^2-\Delta^2}$. Both meshes give 0.5 in the bulk. At $0.7D$ the mean mesh gives 1.08 and the zp mesh 0.4998. At $0.9D$ the zp curve is 0.41, because the width $b$ smears the step at $D$. The weight per side is 0.578 on the mean mesh after the factor, and 0.500 on the zp mesh.

On the zp mesh the continuum $J$ goes on the chain as it is:

```python
fc = ysr.kondo_chain(14, J=0.4, Delta=0.003, Lambda=4.0, mesh="zp")
fc.maxm = 64
fc.nsweeps = 20
r = ysr.subgap_energies(fc)
print(r["E_ysr"]/0.003, r["ground_state"])
```

This gives $0.51\,\Delta$ and a singlet. At $\Delta = 0.03$ it gives $-0.27\,\Delta$ and a doublet. At $\Lambda = 4$ the absolute scales depend on the mesh: on the zp mesh $\Delta_c = 4.26\times 10^{-5}$ and Wilson's $T_K = 1.08\times 10^{-5}$ at $\rho J = 0.1$, averaged over four twists, both about 23% below the mean mesh. The ratio $\Delta_c/T_K$ does not depend on the mesh: with Wilson's $T_K$ it is 3.94 on the zp mesh and 3.95 on the mean mesh, and with the local one 4.40 and 4.41. So at $\Lambda = 4$ we compare ratios on either mesh. See `examples/kondo/wilson_mesh_band_edge`.

- `mesh`: `"mean"` (default) or `"zp"`, in `kondo_chain` as in `wilsonchain.wilson_chain`. With `"zp"` the continuum $J$ goes on the chain bare, and the density of states is right up to the band edge.
- `z`: the twist of the mesh. On the zp mesh one twist moves $\Delta_c$ and $T_K$ by up to 13%, so average over several.

## A smooth continuum

One Wilson chain has a few discrete levels for each factor $\Lambda$ in energy. So above the gap the coherence peaks are a comb of poles, not a curve. We fix this as the numerical renormalization group does. We take several meshes, twisted by $z = k/n_z$, and solve one chain for each. Each pole is broadened with a log-Gaussian of width $b$, and the $n_z$ spectra are averaged.

A pole at $|\omega| > |\Delta|$ is broadened in the normal-state energy $\xi = \sqrt{\omega^2 - \Delta^2}$ and mapped back with the factor $|\omega|/\xi$. This keeps all the weight outside the gap. It also gives the BCS shape $|\omega|/\sqrt{\omega^2-\Delta^2}$ exactly from a smooth density in $\xi$. The poles inside the gap, the YSR states, are kept apart and get a small Lorentzian width.

```python
import numpy as np
from dmrgpy import ysr
from dmrgpy.ysrtk import zaverage
J, Lambda, Delta = 0.4, 4.0, 0.01
es = Delta*np.linspace(-4, 4, 801)
es, dIdV, info = zaverage.zaverage_stm_spectrum(10, es,
        J=J*ysr.lambda_factor(Lambda), Delta=Delta, Lambda=Lambda,
        nz=4, b=0.4, U=0.3, delta_sub=0.03*Delta, maxm=48, nsweeps=30)
print([np.unique(np.round(s["omega"]/Delta, 4)) for s in info["subgap"]])
```

- `nz`: number of twisted meshes. Each one is a full DMRG solve.
- `b`: width of the log-Gaussian. Use $b = 0.4$ with `nz=4` for the continuum. Within a few percent of $\Delta$ above a bound state, use $b = 0.15$ with `nz=16`, because there the broadened curve is high by $e^{3b^2/2}$.
- `nkry`: size of the Krylov space of each spectrum. It sets how close to the gap edge the levels are resolved. With `nkry=300` the continuum is converged from about $1.3\,\Delta$ up.
- `delta_sub`: width given to the subgap peaks. They are discrete levels at $T=0$.
- `info["subgap"]`: the subgap poles of each mesh, with their electron and hole weights.

The spectrum is multiplied by `fc.dos_factor`, $A_\Lambda$ on the default mesh and 1 on `mesh="zp"`, so it stands for the continuum density of states $\rho$, the same convention as for `J`. On the default mesh the spectrum within a factor $\Lambda$ of the band edge $D$ is not the continuum one.

### Scans over the gap and the anisotropy

A scan over $\Delta$, or a bisection of $\Delta_c$, solves the same chain many times. The states at two neighbouring gaps are close, so each point can start from the states of the point before. The Hamiltonian is linear in both parameters,

$$
H(\Delta, D_z) = H_0 + \Delta \sum_n \left(f^\dagger_{n\uparrow} f^\dagger_{n\downarrow} + \text{h.c.}\right) + D_z \left(S^z_{\text{imp}}\right)^2 ,
$$

so a scan changes one coefficient and keeps everything else. In a scan over $D_z$ the charge penalty and the Hund coupling stay fixed. They shift the absolute energies by a constant and do not change any energy difference.

```python
import numpy as np
from dmrgpy import ysr
from dmrgpy.ysrtk import subgapscan
J, Lambda, n = 0.4, 4.0, 14
Jchain = J*ysr.lambda_factor(Lambda)
Deltas = np.logspace(-3, -1, 9)
r = subgapscan.subgap_scan(n, Deltas=Deltas, J=Jchain, Lambda=Lambda,
                           maxm=64, nsweeps=20, nsweeps_warm=6)
t = subgapscan.find_transition(n, Jchain, Deltas[4], Deltas[5],
                               Lambda=Lambda, maxm=64, nsweeps=20,
                               nsweeps_warm=6)
print(r["E_ysr"]/Deltas, t["Delta_c"])
```

This gives the same $E_{\text{odd}} - E_{\text{even}}$ as `ysr.subgap_energies` at every point, for instance $0.54\,\Delta$ at $\Delta = 0.0032$ (singlet) and $-0.085\,\Delta$ at $\Delta = 0.018$ (doublet). The bisection puts the transition at $\Delta_c = 0.0137$ on this 14-site chain. The snippet uses 6 warm sweeps, fewer than the default, and on this chain they give the energies of the cold solves. `r` holds the keys of `subgap_energies` as arrays, one entry per gap. `t` holds every point visited, in `t["Delta"]` and in `t["x"]` $= E_{\text{ysr}}/\Delta$. `examples/kondo/ysr_transition_scan` plots both.

- `Deltas`, `Dzs`: the scanned parameter, exactly one of the two. A scan over `Dzs` needs `Delta`, and a scan over `Deltas` takes `Dz`.
- `nsweeps_warm`: the sweeps of every point after the first. Each point starts from the one before, in the order given, so the points should be monotonic and closely spaced. The default is the larger of 8 and a third of `nsweeps`, at most `nsweeps`. Only `cold_every` checks a smaller value. With `"auto"` each sector is swept in blocks of two sweeps until its energy moves by less than `warm_tol` between two blocks, and `r["nsweeps_warm"]` lists the sweeps used at every point.
- `warm_tol`: the stop of `nsweeps_warm="auto"`, relative to $\lvert\Delta\rvert$, $10^{-6}$ by default. The stop is a change between two blocks, not an error bound, so `cold_every` is still the check.
- `cold_every`: solve every k-th point once more from a fresh start with `subgap_energies`. `r["warm_cold"]` is the largest difference in the sector energies, and a warning names a point where the warm start stayed in a metastable or unconverged state.
- `mesh`: the Wilson mesh, `"mean"` (default) or `"zp"`, as in `kondo_chain`.
- `ratio`: `find_transition` halves the bracket in $\ln\Delta$ until $\Delta_{\text{hi}}/\Delta_{\text{lo}}$ is below `ratio` (default 1.04). It then interpolates $E_{\text{ysr}}/\Delta$ linearly in $\ln\Delta$. `check_cold=True` also solves the two final ends cold.

## Open Wilson chains

We now see how to keep the bath modes that a Wilson chain drops. We follow
Bruognolo et al., arXiv:1611.05291. A chain of $N$ sites stands for the
bath at the temperature $T \sim \Lambda^{-N}$, and the modes below that
scale are missing. They do not only broaden the levels, they also shift
them, because the bath correlator at zero frequency,

$$
\mathrm{Re}\, G_{\text{bath}}(0) = -\int d\omega \, \frac{A(\omega)}{\omega},
$$

is not zero when the spectrum $A(\omega)$ is not symmetric. For a bosonic
bath it is never symmetric. A chain that misses part of this shift gives a
renormalized impurity energy that depends on $N$, so on $T$. This is what
is called the mass-flow problem.

The open Wilson chain is a continued fraction of the bath correlator. At
site $k$ the self-energy is split by energy: the part inside the window
$\Lambda^{-(k+1)}$ times the band becomes site $k+1$, the rest stays as
the own bath $F_k$ of site $k$, with the coupling $t^F_k$. The chain with
all these baths is exact. The renormalized chain keeps only the static
part of the baths it drops, as onsite shifts,

$$
\tilde\epsilon_k = \epsilon_k + \delta\epsilon^F_k
  + \delta_{k,N-1}\,\delta\epsilon^S_{N-1}, \qquad
\delta\epsilon^X_k = \mathrm{Re}\,\Sigma^X_k(0).
$$

Chain C0 has no shifts, C1 the fast shifts only, C2 also the slow shift of
the last site. C2 gives $\mathrm{Re}\, G_{\text{bath}}(0)$ exactly at any
length, meaning that a static quantity does not drift with $N$.

```python
from dmrgpy import wilsonchain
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

For the sub-Ohmic bath $A \propto \omega^{0.4}$ the exact value is
$-(s+1)/s = -3.5$. On 10 sites C0 gives $-2.44$, C1 gives $-3.42$, and C2
gives $-3.5$ to 1e-15. The arrays `owc.eps`, `owc.tS`, `owc.tF`, `owc.dF`
and `owc.dS` are the chain, and `owc.bath_spectrum(k, omega, eta)` is the
spectrum $\Gamma^F_k(\omega)$ of the own bath of site $k$.

The second part is the spin-boson model,
$H = -\frac{\Delta}{2}\sigma_x + \frac12\sigma_z\left(\epsilon + t_{\text{imp}}(b+b^\dagger)\right) + H_{\text{bath}}$,
with $\Gamma(\omega) = 2\alpha\,\omega_c^{1-s}\omega^s$, on a C2 chain of 6
bosonic sites. The spin is site 0, a two-level site, and `bc.x_imp` is
$\sigma_z$. Here $\langle\sigma_z\rangle = -0.90$ already at
$\epsilon = 0.01$, a strong response of the spin to the bias. Its response to the bias, $\chi = d\langle\sigma_z\rangle/d\epsilon$
on a chain of length $N$, is the susceptibility at $T \sim \Lambda^{-N}$,
as in the paper. `oscillator_chain` builds the dissipative harmonic
oscillator in the same way. That model is quadratic, so its
susceptibility $1/(\Omega - 2\alpha/s)$ is known exactly. The standard
Wilson chain at $\Lambda=2$, $\alpha=0.1$, $s=0.4$, $\Omega=1$ gives 1.67 on
4 sites and 1.93 on 40 sites instead of 2, while C2 gives 2 at every
length, and DMRG on C2 agrees with it to 1e-5.

- `n`: the number of chain sites. Site $k$ has the energy
  $\Lambda^{-k}$ times the band, on a bosonic and on a fermionic bath.
- `Lambda`: the factor by which the slow window shrinks per site.
- `band`, `dos`: the support and the shape of the bath spectrum. A
  bosonic bath has `band=(0, wc)`.
- `kind`: `"C0"`, `"C1"` or `"C2"`. Use C2 to remove the mass flow.
  `anderson_chain(..., kind="C2")` and `boson_bath_chain` take it too,
  and `"standard"` is the Wilson chain of the section above. In
  `anderson_chain` the factor per site is $\Lambda^{1/2}$, so `n` and
  `Lambda` mean the same there for every kind.
- `nsub`: levels per factor $\Lambda$ in the fine discretization of the
  bath. The chain coefficients converge as $1/\texttt{nsub}$, about 1% at
  the default 8. The static identities hold at any value.
- `maxnb`: bosons per chain site. The C2 shift lowers the energy of the
  last site, so that site needs more bosons near a critical point.

What we neglect is the dynamics of the dropped baths: only their static
shift is kept, so the chain has no dissipation. For a fermionic band with
a finite density of states at the Fermi level the self-energies have an
imaginary part at $\omega=0$, and then C2 is an approximation, not an
identity. For a symmetric band all the shifts vanish, and C0, C1 and C2
are the same chain. The finite-temperature NRG averages of the paper are
not used: as in its variational MPS results, the temperature is the length
of the chain. See `examples/kondo/open_wilson_chain_mass_flow`.

## A basis for impurity models

We now see how to choose the single-particle basis of an impurity model,
so that its ground state needs a small bond dimension. In the site basis
the bath is a Fermi sea, whose entanglement grows with the length of the
bath, so DMRG of an Anderson impurity on a long bath needs a large `maxm`
even though the correlations sit near the impurity. The way we do this
is by rotating the bath with the circuit that writes the ground state
without the interaction, the resonant level model, as an MPS (see
[Free-fermion states](starting-states.md#free-fermion-states)). The new orbitals are
$f^\dagger_r=\sum_iV_{ri}c^\dagger_i$, with $V$ the product of the
rotations of the circuit (Wu et al., arXiv:2212.09798). In these
orbitals the resonant level model is a product state, except for the
impurity and one partner orbital, and the interacting ground state is
close to it. The rotations that touch the impurity are dropped, so $V$
leaves the impurity as it is and $U$ stays local, and the circuit runs
from the far end of the bath toward the impurity, so the orbitals that
stay entangled end next to it:

```python
import numpy as np
from dmrgpy import fermionchain
n = 32                                      # the impurity (orbital 0) and 31 bath sites
fc = fermionchain.Spinful_Fermionic_Chain(n)
fc.maxm = 16
h = np.zeros((n,n))
for i in range(n-1): h[i,i+1] = h[i+1,i] = -1.0          # hopping, and V=t=1 to the impurity
H = sum(h[i,j]*(fc.Cdagup[i]*fc.Cup[j] + fc.Cdagdn[i]*fc.Cdn[j])
        for i in range(n) for j in range(n) if h[i,j] != 0)
H = H + 4.0*(fc.Nup[0]-0.5)*(fc.Ndn[0]-0.5)               # U=4 on the impurity
basis = fc.get_gaussian_basis(h=h, nf=n, fixed=[0])       # circuit of the U=0 state
fc.set_gaussian_basis(basis, H)             # sets the rotated H, keeps the basis
e0 = fc.gs_energy()
d = fc.vev(fc.Nup[0]*fc.Ndn[0])             # the impurity is not rotated
n5 = fc.vev(basis.rotate(fc.Ntot[5]))       # site 5 of the original bath
```

The rotation is exact: the rotated Hamiltonian has the spectrum of the
original one whatever the reference, and the reference only decides how
weakly entangled the ground state is. On this chain `maxm=16` gives the
energy to 1e-4 in the rotated basis, while the site basis is still 5e-3
off at `maxm=64`. The price is a larger MPO, since a hopping of the bath
becomes a sum over all pairs of rotated orbitals: its bond dimension is
34 instead of 6 here, and it grows roughly as the logarithm of the
length of the bath. On a Wilson chain ($\Lambda=2$, $U=0.5$, 32
orbitals) the gain we measured is smaller, about a factor 2 in `maxm` at
equal accuracy. An operator on the impurity is measured as it is, and an
operator of the original bath goes through `basis.rotate`. The chain
keeps the basis as `fc.gaussian_basis` and the Hamiltonian of the
original orbitals as `fc.site_hamiltonian`, so `get_kondo_screening` and
`get_kondo_cloud` measure the original bath through the rotation and give
the numbers of the site basis; a later `set_hamiltonian` drops both. `basis.occupations`
are the occupations of the rotated orbitals in the reference: the ones
far from 0 and 1 carry the entanglement. On a Wilson chain,
`wilsonchain.anderson_chain(..., basis="gaussian")` does all of this (see
[Kondo screening](kondo-screening.md#kondo-screening-on-a-wilson-chain)). The keywords are:

- `h=`, `nf=`: the reference, the Slater determinant of `nf` fermions of
  `h`. Any `h` gives an exact rotation; it only decides how weakly
  entangled the ground state is in the new basis. For the particle-hole
  symmetric impurity, with $U$ written as
  $U(n_\uparrow-\frac12)(n_\downarrow-\frac12)$, we take the hopping
  matrix at $\epsilon_d=0$, the resonant level model. On a spinful chain
  an $n\times n$ matrix is used for both spins.
- `cm=`: a correlation matrix $\langle c^\dagger_ic_j\rangle$ instead,
  for instance that of an interacting state. It does not need to be pure.
- `fixed=`: the orbitals that are not rotated (modes on a spinless
  chain). A term with more than two fermion operators must act on them
  only, and `rotate` raises otherwise. Every bath must lie outside the
  fixed orbitals, at one end of the chain or at both.
- `eigval_cutoff` (default 1e-8), `maxblocksize` (default: no limit): as
  for `get_gaussian_state`. A small `maxblocksize` gives a smaller MPO
  and a reference that is less disentangled; at `maxblocksize=4` the
  entanglement in the rotated basis grows again with the bath.

Can the interacting state give a better basis than the state without
$U$? Its correlation matrix $\langle c^\dagger_ic_j\rangle$ is diagonal
in the natural orbitals, and `natural_basis()` builds the circuit of it,
with the same fixed orbitals. It measures the matrix on the ground state
of the chain, takes it back to the original orbitals, and gives a basis of
the original orbitals, so it rotates the original Hamiltonian:

```python
fc.set_gaussian_basis(fc.gaussian_basis.natural_basis())   # H kept by the chain
e1 = fc.gs_energy()
```

The interacting state is not Gaussian, so a few natural orbitals keep
occupations far from 0 and 1, and the circuit leaves them next to the
impurity. On the chain above, with the state at `maxm=32` as the source,
the error at `maxm=8` goes from 5e-3 to 8e-4, with an MPO of 26 instead
of 34, while at `maxm=32` the two bases are within a factor 2. On a
Wilson chain the gain at `maxm=8` and 16 is a factor 1.4 to 4.5. A second
step from the new state gives nothing more. `natural_basis` takes
`eigval_cutoff` (default 1e-5): the 1e-8 of a pure state gives a larger
MPO, a better basis on the uniform bath and a worse one on a Wilson chain.

The example `examples/kondo/gaussian_basis_anderson` compares the
ground-state energy against `maxm` in the two bases, and
`examples/kondo/gaussian_basis_natural_orbitals` the circuit of the state
without $U$ against the natural orbitals.

With `basis="gaussian"` the chain is written in the Gaussian basis of
[A basis for impurity models](#a-basis-for-impurity-models):
each Wilson chain is rotated by the circuit of the ground state without
$U$, and the impurity is not. That reference has the impurity level
`reference_level`, by default $\epsilon_d + U(2L-1)/2$ for $L$ levels, the
Hartree level of a half-filled impurity, which is the Fermi level at
particle-hole symmetry. Any level gives the same spectrum, and it only
decides how weakly entangled the ground state is. Away from particle-hole
symmetry, and for two levels, the best reference is not settled.
`get_kondo_screening` and `get_kondo_cloud` measure the original Wilson
sites through the rotation, so their numbers are those of the site basis.

- `basis`: `"site"` (default) or `"gaussian"`, the Wilson chains rotated
  by the circuit of the ground state without $U$. On a Wilson chain the
  gain is small: about a factor 2 in `maxm` at $\Lambda=2$, and none at
  $\Lambda=4$ on 21 sites, with an MPO several times larger. The site
  basis stays the better choice there; the Gaussian basis pays off on a
  uniform bath (see [A basis for impurity models](#a-basis-for-impurity-models)).
- `reference_level`: the impurity level of that reference, one number or
  one per level; only with `basis="gaussian"`.
