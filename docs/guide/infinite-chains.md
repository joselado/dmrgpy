# Infinite chains

An infinite chain repeats a unit cell of `n_uc` sites forever in both
directions. It describes the thermodynamic limit directly, with no edges
and no finite-size extrapolation. The state is a uniform matrix product
state, and the results are densities per site and correlators at any
distance. The bands of excitations, the spectra and the quenches are on
[Excitations and dynamics of infinite chains](infinite-dynamics.md).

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

A site without the quantity that we measure, such as a spin for the number of
electrons, counts as zero in a profile. A structure factor is per site that has the
quantity, so `"N"` reads the electrons and `"Sx"` reads both sites.

In a topological superconductor the solver holds one of two states that the
fermion parity exchanges. For one sign of the hopping these two states
alternate from cell to cell. On a chain of one site per cell this is the case
for $H=+t\sum_i(c^\dagger_ic_{i+1}+\mathrm{h.c.})$ with $t>0$ and any
nearest-neighbor pairing, and not for $t<0$. VUMPS, the default solver, then
takes a cell twice as long, and the state is the superposition of the two, with
the same averages. A warning says so.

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
With VUMPS the excitations and the spectra of the
[next page](infinite-dynamics.md) are those of one ordered state.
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
$\xi$ more slowly than the energy. In a topological superconductor each of the
two states that the fermion parity exchanges has an entropy smaller by $\ln 2$
than their superposition, which has a definite parity. A warning says whether
the solver holds one of the two or the superposition.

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
fermionic chain `fc`, `mu = fc.set_filling(0.3, T=0.5)` finds the one that gives 0.3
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
