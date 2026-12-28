# Infinite chains

An infinite chain repeats a unit cell of `n_uc` sites forever in both
directions. It describes the thermodynamic limit directly, with no edges
and no finite-size extrapolation. The state is a uniform matrix product
state, and the results are densities per site and correlators at any
distance.

## Building the Hamiltonian

Each operator exists in three copies per
site `i` of the unit cell: `SzC[i]` in the central cell, `SzR[i]` in the
next cell and `SzL[i]` in the previous cell. A term is written once, and
it is repeated in every cell. Our main example is the spin-1/2 Heisenberg
chain on a one-site cell:

```python
import numpy as np
from dmrgpy import infinitechain
ic = infinitechain.Infinite_Spin_Chain(["1/2"])          # n_uc = 1
h = ic.SxC[0]*ic.SxR[0] + ic.SyC[0]*ic.SyR[0] + ic.SzC[0]*ic.SzR[0]
ic.set_hamiltonian(h)
e = ic.gs_energy()      # energy per site
```

A two-site cell, `Infinite_Spin_Chain(["1/2", "1/2"])`, describes for
example a dimerized chain, with one bond inside the cell
(`SzC[0]*SzC[1]`) and one between cells (`SzC[1]*SzR[0]`).

For longer couplings, `ic.get_operator(name, i, group=c)` gives site `i`
of the cell at distance `c`, so `c=-1,0,1` are `L`, `C`, `R`. For example
a J1-J2 chain on a one-site cell:

```python
icj = infinitechain.Infinite_Spin_Chain(["1/2"])
h1 = 0
for op in ("Sx", "Sy", "Sz"):
    o0 = icj.get_operator(op, 0)
    h1 = h1 + o0*icj.get_operator(op, 0, group=1)        # J1
    h1 = h1 + 0.4*o0*icj.get_operator(op, 0, group=2)    # J2
icj.set_hamiltonian(h1)
```

At $J_2=0.4$ this chain is dimerized, so its ground state has a period of
two sites. A one-site cell can hold only the superposition of its two
dimerized states, and a warning says so. The same couplings on a two-site cell
give a single state.

A term can act on any number of sites, such as the chirality
$\mathbf S_0\cdot(\mathbf S_1\times\mathbf S_2)$ or a hopping that depends on
the density of the site it passes.

Fermionic chains use `Infinite_Many_Body_Chain` with a list of site
codes: `0` for a spinless fermion (`C`, `Cdag`, `N`), `1` for a
spinful site (`Cup`, `Cdagup`, `Cdn`, `Cdagdn`, `Nup`, `Ndn`), and `2` to `6`
for a spin 1/2, 1, 3/2, 2 and 5/2. The
Jordan-Wigner string is added automatically, in the Hamiltonian and in
the correlators. A cell can hold sites of different kinds. This is a Kondo
lattice, with one electron site and one spin 1/2 per cell:

```python
ick = infinitechain.Infinite_Many_Body_Chain([1, 2])   # electrons, spin 1/2
C = {s: [ick.get_operator(s, 0, group=c) for c in (0, 1)]
     for s in ("Cdagup", "Cup", "Cdagdn", "Cdn")}
hop = C["Cdagup"][0]*C["Cup"][1] + C["Cdagdn"][0]*C["Cdn"][1]
S = {s: [ick.get_operator(s, i) for i in (0, 1)] for s in ("Sz", "S+", "S-")}
hk = -(hop + hop.get_dagger()) + 2.0*(S["Sz"][0]*S["Sz"][1]       # t=1, J_K=2
         + 0.5*(S["S+"][0]*S["S-"][1] + S["S-"][0]*S["S+"][1]))
ick.set_hamiltonian(hk)
```

A site without the operator that we measure counts as zero in a profile, and a
structure factor or a spectral function is per site that has the operator.

In a topological superconductor the solver holds one of two states that the
fermion parity exchanges. For one sign of the hopping these two states
alternate from cell to cell, so the cell has to be doubled. On a chain of one
site per cell this is the case for
$H=+t\sum_i(c^\dagger_ic_{i+1}+\mathrm{h.c.})$ with $t>0$ and any
nearest-neighbor pairing, and not for $t<0$. The solver warns that it did not
converge.

## Two solvers

`ic.gs_method` selects the algorithm:

- `"vumps"` (the default): variational uniform MPS (Zauner-Stauber,
  Vanderstraeten, Fishman, Verstraete and Haegeman,
  [arXiv:1701.07035](https://arxiv.org/abs/1701.07035)), the best state of
  bond dimension `maxm` directly in the thermodynamic limit, for any unit
  cell and any range of coupling.
- `"idmrg"`: infinite DMRG, which grows a finite chain from the center
  until the energy per site converges. Only `n_uc` of 1 or 2, and a larger
  cell is solved by VUMPS, with a warning.

The keywords are:

- `ic.maxm`, `ic.cutoff`: the bond dimension (default 30) and the
  truncation cutoff, which the VUMPS solver does not use. Increase `maxm`
  until the results stop changing.
- `ic.maxiter`, `ic.etol`: the maximal number of iterations and the
  tolerance (default $10^{-10}$), on the energy per site for iDMRG and on
  the state itself for VUMPS.
- `ic.vumps_nrestarts`: the largest number of starts of VUMPS at the final
  bond dimension (default 4). It stops earlier when two converged starts
  give the same lowest energy. A larger value also gives more starts at the
  smallest bond dimensions, 10 by default, where the solver chooses between
  a stable and a metastable state.
- `ic.noise`, `ic.noise_iters`: for iDMRG, a noise (default $10^{-4}$)
  that keeps a particle-conserving model out of the empty or full state.

After the solve, `ic.converged` says whether the tolerance was reached.
If it was not, `gs_energy()` also warns with the reason, and so do `vev`,
`correlator` and the excitations of an unconverged VUMPS state, whose
correlators can be wrong by 10 per cent while its energy is accurate.
VUMPS starts from a random state, so on a hard model
call `gs_energy()` a few times and keep the lowest energy.

With iDMRG at finite `maxm`, a gapless chain can end in a dimerized
state, with bonds that alternate in strength and an alternation that
shrinks when `maxm` grows. A one-site cell cannot hold this state, so
`converged` stays `False` while the energy is already accurate, and
`gs_energy`, `vev` and `correlator` warn. On a two-site cell both bonds
are measured, and their mean is the energy per site.

![Energy and spin correlator of the infinite Heisenberg chain](img/infinite-chains_energy.png#only-light)
![Energy and spin correlator of the infinite Heisenberg chain](img/infinite-chains_energy-dark.png#only-dark)

The left panel shows the error of the iDMRG energy per site of the
spin-1/2 Heisenberg chain, against the Bethe-ansatz value
$e_\infty=1/4-\ln 2$, as a function of `maxm`. The chain is gapless, so
the error falls as a power of `maxm`, from $3\times10^{-4}$ at `maxm=8`
to $1.6\times10^{-6}$ at `maxm=64`. On the one-site cell the error does
not fall further. A two-site cell gives $5\times10^{-7}$ at `maxm=96`
(square). The right panel is described in
[Static correlators](#static-correlators).

??? example "Code of this figure (docs/figures/infinite-chains_energy/)"

    ```python title="compute.py"
    --8<-- "infinite-chains_energy/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "infinite-chains_energy/plot.py"
    ```

## Static correlators

In the thermodynamic limit an expectation value is the same in every
cell, and a correlator depends only on the distance $r$ in sites:

```python
r = 5
mz = ic.vev("Sz", 0)                    # <Sz> on site 0 of the cell
czz = ic.correlator("Sz", 0, "Sz", r)   # <Sz_0 Sz_r>, r >= 0
```

They work with both solvers. A good check of `maxm` needs no reference
value: the sum of the bond correlators of one unit cell must be equal to
`n_uc` times the energy per site. On a dimerized one-site cell of iDMRG
(see [Two solvers](#two-solvers)), `ic.correlator("Sz", 0, "Sz", 1)`
gives only one of the two bonds. In the same way `vev` reads only the
first of the two sites of a Néel state there. Take a two-site cell then.

In a phase with a broken symmetry the ground state is degenerate. VUMPS
gives one of the ordered states, and iDMRG a superposition of them, where
an order parameter averages to zero. VUMPS gives a superposition too when the
order has a longer period than the cell, such as a Néel state on a one-site
cell. An average is then the mean over the ordered states, and the structure
factor and the correlation length are those of each one. A warning says so.
With VUMPS the excitations and `td_dynamical_correlator` are those of one
ordered state.
A cell with the period of the order gives a single state.

`vev` also takes a sum of operators, where each term can act on any number
of sites, for example the exchange energy of one bond:

```python
bond = ic.vev(ic.SxC[0]*ic.SxR[0] + ic.SyC[0]*ic.SyR[0] + ic.SzC[0]*ic.SzR[0])
```

The static structure factor
$S(q)=\sum_re^{iqr}(\langle A^\dagger_0A_r\rangle-\langle A^\dagger_0\rangle\langle A_r\rangle)$,
measured by neutrons for a spin operator, sums the correlator over all
distances. For the spin-1 Heisenberg chain it has a finite peak at $q=\pi$, of a
width given by the correlation length of the Haldane phase:

```python
ic1 = infinitechain.Infinite_Spin_Chain(["1"])
ic1.set_hamiltonian(ic1.SxC[0]*ic1.SxR[0] + ic1.SyC[0]*ic1.SyR[0]
                    + ic1.SzC[0]*ic1.SzR[0])
qs = np.linspace(0, np.pi, 50)            # radians per site
S = ic1.get_structure_factor("Sz", qs)
```

The state of a gapless chain at a finite `maxm`, such as spin 1/2, has a small
staggered moment. Take a cell of two sites there. A cell of one site holds the two
states of this moment together, so each of them has only a part of `maxm`.

With `"C"` on a fermionic chain it is the occupation $n(-q)$ of the
momentum $-q$. `get_rdm(i, n)` gives the reduced density matrix of the `n`
sites from site `i` on. `m, P = ic.get_counting_statistics("Sz", n)` gives the
probabilities $P$ of the values $m$ of $\sum_iS^z_i$ on `n` sites, which
snapshots of cold atoms measure.

The right panel of the figure in [Two solvers](#two-solvers) shows
$|\langle S^z_0S^z_r\rangle|$ of the Heisenberg chain on a two-site
cell at `maxm=96`, averaged over the two sites. There is no edge, so the
correlator decays as the power law $a\sqrt{\ln r}/r$ of a Luttinger
liquid (dashed, $a$ fitted at $r=8$ to 20). At $r=1$ it gives
$3\langle S^z_0S^z_1\rangle=-0.443147$, which is $e_\infty$. At the
largest $r$ the data fall a little below the power law, because a finite
`maxm` gives a finite correlation length.

### String order

The Haldane phase of `ic1` has no local order parameter. We see its order with a
string on every site between the two spins,

$$O(r)=\Big\langle S^z_0\,\exp\Big(i\pi\sum_{0<k<r}S^z_k\Big)\,S^z_r\Big\rangle,$$

which goes to a constant at large $r$, while $\langle S^z_0S^z_r\rangle$ decays
to zero:

```python
O = [ic1.get_string_correlator("Sz", 0, "Sz", r).real for r in (10, 20)]
```

The keywords `string` and `angle` give another string,
$\exp(i\,\mathrm{angle}\sum_kO_k)$ with $O$ the operator `string`. For example
`string="N"` is the parity of the particles between the two sites.

## Entanglement and correlation length

The state on a cut has the Schmidt weights $w_i$, the eigenvalues of the
reduced density matrix of half of the chain. The profiles and the
entanglement are read from the solved state:

```python
m = ic.get_magnetization()             # <Sx>, <Sy>, <Sz> per site of the cell
w = ic.get_entanglement_spectrum(0)    # the w_i, cut after site 0 of the cell
s = ic.get_bond_entropy(0)             # -sum_i w_i log w_i
xi = ic.get_correlation_length()       # in sites
```

On a fermionic chain `get_density()` gives the number of particles per site
of the cell. The correlation length $\xi$ is the slowest decay
$e^{-r/\xi}$ of any connected correlator of the state. At a critical point
both numbers grow with `maxm`, as $S=\frac{c}{6}\ln\xi$ with $c$ the central
charge, so a few values of `maxm` give $c$. In a gapped phase they converge,
$\xi$ more slowly than the energy. In a topological superconductor the
solver gives one of the two states that the fermion parity exchanges, and
its entropy is smaller by $\ln 2$ than the one of a state of definite
parity. A warning says so.

Two sites at any distance $r$ have an entropy and a mutual information too,
$I_{0r}=S_0+S_r-S_{0r}$, as on a [finite chain](entanglement.md). $I_{0r}$ is zero
only when no correlator joins the two sites:

```python
s0 = ic1.get_site_entropy(0)               # S_0
s03 = ic1.get_pair_entropy(0, 3)           # S_03
Imut = ic1.get_mutual_information(0, 3)    # S_0 + S_3 - S_03
```

## Thermal averages

The averages of the previous sections take a temperature, in the units of
$H$:

```python
e = ic.vev(ic.hamiltonian, T=0.5)             # energy per cell at T=0.5
czz = ic.correlator("Sz", 0, "Sz", 1, T=0.5)  # <Sz_0 Sz_1>
```

The readers of the state (`get_magnetization`, `get_density`,
`get_structure_factor`, `get_rdm`, `get_counting_statistics`,
`get_correlation_length`, and the entropies of one and two sites, the mutual
information and the string correlator) take `T` too. `get_free_energy(T)` is the free
energy $f$ per site, so $(e-f)/T$ with $e$ per site is the entropy. The
average is grand canonical, with the chemical potential that is in $H$. On a
fermionic chain, `mu = fc.set_filling(0.3, T=0.5)` finds the one that gives 0.3
particles per site, and leaves $H-\mu N$ as the Hamiltonian. The state is
$e^{-H/T}$ written as a pure state with one ancilla per site, as in
[Purification](purification.md), here directly in the thermodynamic limit.
So there is no edge and no level spacing, and the specific heat
$de/dT$ is that of the bulk. The correlation length grows as $T$ goes down,
and with it the bond dimension that is needed. When `maxm` is too small a
warning says so. Far below the gap of an ordered chain a second warning can
appear: there $\langle S^x\rangle$ without a field is not reliable, and the
order is read from a correlator. The state of the last temperature is kept, so several
operators at one `T` cost one calculation.

## Excitations

In an infinite chain the excitations form bands $E(k)$.
We use the quasiparticle ansatz: one tensor $B$ inserted on top of the
ground state, in a plane wave of momentum $k$. This gives the dispersion
of the lowest modes, as measured by inelastic neutron scattering. From
here on we use a gapped chain, the transverse-field Ising chain
$H=-\sum\sigma^x\sigma^x-g\sum\sigma^z$ at $g=2.5$, in its
paramagnetic phase ($\sigma=2S$):

```python
g = 2.5
ict = infinitechain.Infinite_Spin_Chain(["1/2"])
ict.set_hamiltonian(-4.0*ict.SxC[0]*ict.SxR[0] - 2.0*g*ict.SzC[0])
ict.maxm = 4
k = np.pi
ek = ict.excitation_energies(k, n=1)   # n lowest energies at momentum k
gap = ict.excitation_gap()             # minimum over k
```

$k$ is in radians per unit cell. On a fermionic chain the levels of both
fermion parities are returned. A level with one more fermion is at the
momentum $k$ of $\sum_ne^{ikn}c^\dagger_n|\mathrm{GS}\rangle$, and one with
one fermion less at that of $\sum_ne^{ikn}c_n|\mathrm{GS}\rangle$. So the
lowest level of a band insulator follows its band, and that of a
superconductor its quasiparticle energy $E_k$. The calculation takes the
VUMPS state, and the couplings can have any finite range. The cell
is treated as one site
here, so the cost grows as the product of its local dimensions. A cheaper and rougher
estimate, `local_excitation_gap()`, comes
out about 5 per cent too high. With `window=2` two more free sites on each
side are kept, and it is closer.

## Dynamical structure factor

Each quasiparticle branch $a$ contributes
a delta peak to $S(k,\omega)$ with weight
$w_a=|\langle k,a|O_k|\mathrm{GS}\rangle|^2$:

$$S(k,\omega)=\sum_aw_a\,\delta(\omega-E_a(k)).$$

```python
ek2, w, total = ict.spectral_weights("Sx", k, n=2, return_total=True)
ks, omegas, S = ict.dynamical_structure_factor("Sx", delta=0.05)  # map in (k, omega)
```

The peaks are exact in momentum and energy. They do not contain the
continuum of two or more particles. `total` is the static structure
factor $\sum_re^{ikr}(\langle O_0O_r\rangle-\langle O\rangle^2)$, so
`w.sum()/total` is the fraction of the weight in the computed branches.
When it is close to 1, a single-mode picture is valid at that $k$. In
`dynamical_structure_factor`, `delta` is a Lorentzian broadening for
plotting. On a fermionic chain a density or
a spin operator gives the branches of even fermion parity. A fermionic
operator (`"C"`, `"Cdag"`) gives the single-particle branches, the peaks
of the spectral function $A(k,\omega)$ measured by ARPES. For `"Cdag"`,
`total` is then $1-n(k)$, with $n(k)$ the occupation of momentum $k$.

![Excitation bands and structure factors of infinite chains](img/infinite-chains_excitations.png#only-light)
![Excitation bands and structure factors of infinite chains](img/infinite-chains_excitations-dark.png#only-dark)

The left panel is the Ising chain above, with `maxm=4`, and the map is
$S^{xx}(k,\omega)$. The VUMPS band (dashed) lies on the exact free-fermion
band $2\sqrt{1+g^2-2g\cos k}$ (dotted) within $10^{-8}$. The right panel is
the spin-1 Heisenberg chain with `maxm=16`, and the map is
$S^{zz}(k,\omega)$ on a log color scale. The magnon branch has its
minimum at $k=\pi$. There it gives the
[Haldane gap](excited-states.md) $0.4098$, against the
reference $0.4105$ (dotted line). Near $k=0$ the weight goes to zero,
because $\sum_jS^z_j$ is conserved. The weak features above the branch
come from higher states of the ansatz. The ansatz does not describe the
two-magnon continuum, which starts at $2\Delta$.

??? example "Code of this figure (docs/figures/infinite-chains_excitations/)"

    ```python title="compute.py"
    --8<-- "infinite-chains_excitations/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "infinite-chains_excitations/plot.py"
    ```

See `examples/idmrg/dynamical_structure_factor_tfim`.

## Dynamical correlators

Two methods compute
$\langle O_i(t)O_j\rangle$ and its spectrum in an infinite chain:

```python
es, ys = ict.kpm_finite("Sx", 0, "Sx", 0, n_window=16,
             window_chain_kwargs=dict(maxm=30, nsweeps=15),
             delta=0.3, es=np.linspace(0, 10, 200))
ks, omegas, Skw = ict.td_dynamical_correlator("Sx", 0, "Sx", n_window=32,
             dt=0.1, maxdim=30, x_values=range(-14, 15),
             ks=np.linspace(-np.pi, np.pi, 41), delta=0.5)
```

- `kpm_finite`: the KPM [dynamical correlator](dynamical-correlators.md)
  on an open window of `n_window` cells. Converge it in `n_window`; a small
  `delta` makes the edges matter even for a long window.
- `td_dynamical_correlator`: real-time evolution of a window attached at
  both ends to the infinite environment (Binder and Barthel,
  [arXiv:1804.09163](https://arxiv.org/abs/1804.09163)), with no edges,
  every distance `x` and every momentum `k` from one run. The total time
  `nt*dt` sets the resolution: the lines have the width `delta` when
  `delta*nt*dt` is about 5 or more, and a shorter time gives a warning. A
  smaller `delta` then needs a larger `nt`, and a window that holds the
  excitation for that time. The default `delta` is 0.2, and without `nt` the
  time is $6/\delta$. A warning
  comes when the signal reaches the edge of the window (raise `n_window`) or
  leaves the distances `x_values`.
  `connected=True` (default) subtracts $\langle O_i\rangle\langle O_j\rangle$.
  It returns the one-sided Fourier transform, unlike a finite chain, so
  take the real part of `Skw` for the spectral function. With `T=0.5` the
  average is that of the thermal state at this temperature
  ([Thermal averages](#thermal-averages)), and `ict.maxm` is the bond
  dimension of that state. The spectrum then has weight at negative
  $\omega$ too, smaller by $e^{-|\omega|/T}$.
- `ks, es, A = fc.get_spectral_function(delta=0.5)`: the spectral function
  $A(k,\omega)$ of a fermionic chain, the added particle at $\omega>0$ and the
  removed one, which ARPES measures, at $\omega<0$. It is the sum of two such
  window runs per site of the cell, on the momentum per site. The time and the
  window grow as $1/\delta$.

See `examples/idmrg/td_dynamical_correlator` for both.

## Global quench

We will now see how the whole infinite chain evolves after a sudden change
of its Hamiltonian. The chain starts in the ground state of its own $H_0$,
and evolves with another $H_1$,

$$\langle O\rangle(t)=\langle\mathrm{GS}_0|e^{iH_1t}Oe^{-iH_1t}|\mathrm{GS}_0\rangle.$$

Here we quench the field of the Ising chain from the paramagnet, $g=2.5$,
to the ordered phase, $g=0.5$:

```python
h1 = -4.0*ict.SxC[0]*ict.SxR[0] - 2.0*0.5*ict.SzC[0]
ts, mz, info = ict.evolve_and_measure(2*ict.SzC[0], h=h1, nt=20, dt=0.1,
                                      maxdim=60, info=True)
rate = info["loschmidt"]
```

`rate` is the return rate
$-\frac1L\log|\langle\psi(0)|\psi(t)\rangle|^2$, with $L$ the number of
sites. It has a kink at $t\approx1.1$, which is a dynamical quantum phase
transition. For a finite chain the kink is rounded. In the infinite chain
there is also no reflection from an edge. The keywords are:

- `operator`: the operator to measure, or a list of them.
- `h`: the Hamiltonian after the quench, written as in `set_hamiltonian`.
  It can be non-Hermitian, and the average is then in the normalized state.
- `nt`, `dt`: the number of times and the time between them. The step of the
  integration is chosen inside.
- `T`: start from the thermal state of $H_0$ at temperature `T`.
- `maxdim`: the bond dimension of the evolution (default `maxm`).
- `info=True`: also return the return rate (at $T=0$), the entanglement
  entropy of a bond, the energy per site, and the weight dropped by the
  truncation.

The entropy grows linearly in time after a quench, so the bond dimension
grows exponentially, and `maxdim` sets the longest time. A warning gives the
time from which the values are not converged. The method is iTEBD (Vidal,
[cond-mat/0605597](https://arxiv.org/abs/cond-mat/0605597)). To start from a
product state, such as the Néel state, we take the ground state of a
staggered field on a cell of two sites.

## Operators on the state, overlaps and sums

Three methods act on the converged state itself. `apply_operator` returns
the result as a new chain, so that `vev` and `correlator` measure it:

```python
flipped = ict.apply_operator(2*ict.SxC[0])   # Pauli X on every site
mzf = flipped.vev("Sz", 0)                   # -<Sz> of ict
f = ict.overlap(flipped)                     # fidelity per site, 0 to 1
```

- `apply_operator(op)`: `op` on the central cell, applied in every cell,
  with `flipped.eta` the change of the norm per cell; give `maxdim=` for
  a gate that entangles neighboring sites.
- `overlap(other)`: the fidelity per site, 1 for the same state, the
  infinite-chain version of [Fidelity susceptibility](fidelity.md). On a
  fermionic chain two states that differ by the total fermion parity count
  as the same state. The two chains may use different solvers and backends.
- `summps(other, weights=(w1, w2))`: the superposition of the two states, for
  example of the up and the down state of a magnet. No local operator joins
  two different states of an infinite chain, so every average is the mean over
  the two with these weights.

The chain that `apply_operator` returns is not a ground state;
`set_hamiltonian()` makes it an ordinary chain again. See
`examples/idmrg/apply_mpo_to_infinite_chain` and
`examples/idmrg/imps_overlap`.
