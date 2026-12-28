# Ground state

On this page we compute the ground state of a chain and measure it. All
the examples use a spin-1/2 Heisenberg chain:

```python
from dmrgpy import spinchain
n = 16
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        for i in range(n-1))
sc.set_hamiltonian(h)
```

## Ground-state energy

The ground state is the state with the lowest
energy,

$$E_0=\min_{|\psi\rangle}\frac{\langle\psi|H|\psi\rangle}{\langle\psi|\psi\rangle}.$$

```python
e0 = sc.gs_energy()   # E0
wf = sc.get_gs()      # the ground state |GS> as an MPS
```

DMRG finds this minimum within matrix product states of bond dimension
`sc.maxm`. The result is exact when `maxm` is large enough, and an upper
bound on $E_0$ otherwise. The keywords that control accuracy are:

- `sc.maxm`: the bond dimension. Increase it until $E_0$ stops changing.
  Gapped chains need a small `maxm`; critical chains and wide ladders need
  a large one.
- `sc.nsweeps`: the number of DMRG sweeps. After the solve, DMRG checks
  how much the energy changed in the last sweep. If it is still moving,
  you get a warning that names `nsweeps`, or `maxm` when the truncation
  is the limit. A second warning names `maxm` when the truncation leaves
  an error on the energy above about $3\times 10^{-6}$ of the sum of the couplings.
  The sweeps can then stop above the lowest energy, and another start can
  give another one. For a finer check of `maxm`, use the
  [Energy fluctuation](#energy-fluctuation).
- `gs_energy(maxde=1e-4)`: doubles `maxm` until the energy fluctuation per
  site ([Energy fluctuation](#energy-fluctuation)) is smaller than `maxde`,
  at most `maxdepth=5` times. A warning gives the fluctuation when this is
  not enough.
- `mode="ED"`: exact diagonalization, for small chains and for checking
  DMRG.

The chain stores the ground state. A second call to `gs_energy()` returns
it without solving again. The sweep schedule, warm starts and bond
expansion are on [Converging the ground state](solver.md).

![Energy convergence with the bond dimension](img/ground-state_convergence.png#only-light)
![Energy convergence with the bond dimension](img/ground-state_convergence-dark.png#only-dark)

The figure shows the energy error and the energy fluctuation per site of
a Heisenberg chain with $n=16$, as a function of `maxm`. The reference is
ED. Both fall fast with `maxm`. The energy error follows $\delta E^2$
(dashed line). From `maxm=64` on, both stay at the numerical precision.

??? example "Code of this figure (docs/figures/ground-state_convergence/)"

    ```python title="compute.py"
    --8<-- "ground-state_convergence/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "ground-state_convergence/plot.py"
    ```

## Expectation values

For any operator $O$ built from the chain
operators, as $H$ is,

$$\langle O\rangle=\langle\mathrm{GS}|O|\mathrm{GS}\rangle,\qquad
\langle O^n\rangle=\langle\mathrm{GS}|O^n|\mathrm{GS}\rangle.$$

```python
mz = [sc.vev(sc.Sz[i]).real for i in range(n)]   # magnetization profile
e2 = sc.vev(h, npow=2)                           # <H^2>
```

With `wf=` we measure in another state $|\psi\rangle$. The result is
$\langle\psi|O|\psi\rangle/\langle\psi|\psi\rangle$, so the state does not
have to be normalized. The state can
also be an exact ED vector, for example to check DMRG against ED on the
same small chain:

```python
wf = sc.get_gs()                                 # DMRG ground state
print(sc.vev(sc.Sz[0]*sc.Sz[1], wf=2*wf).real)   # the same as with wf
wed = sc.get_gs(mode="ED")                       # exact, small chains only
print(sc.vev(sc.Sz[0]*sc.Sz[1], wf=wed).real)    # the exact value
```

Common profiles have their own methods, each returning one value per site:

- `get_density()`: the occupation $\langle n_i\rangle$, summed over spin.
  Fermionic chains.
- `get_density_fluctuation()`: $\langle n_i^2\rangle-\langle n_i\rangle^2$.
  Fermionic chains.
- `get_onsite_pairing()`: $\langle c_{i\uparrow}c_{i\downarrow}\rangle$.
  Spinful fermionic chains. On spinless fermions `get_pairing(pairs=[(0, 1)])`
  gives $\langle c_ic_j\rangle$ of a list of pairs.
- `get_magnetization()`: $\langle S^x_i\rangle$, $\langle S^y_i\rangle$,
  $\langle S^z_i\rangle$. A $3\times n$ array on spin chains, and an
  $n\times 3$ array on spinful fermionic chains.

On a `Mixed_Spin_Fermion_Chain` the same methods give one value per location,
and the density, its fluctuation and the pairing are zero at a local moment.
On a `SpinBoson_Chain` the density is that of the bosons, zero at a spin, and
the magnetization, an $n\times 3$ array, is zero at a boson.

## Static correlators

A two-point correlator is the expectation value of
a product of two operators:

```python
czz = [sc.vev(sc.Sz[0]*sc.Sz[i]).real for i in range(n)]       # <Sz_0 Sz_i>

from dmrgpy import fermionchain
fc = fermionchain.Fermionic_Chain(n)          # spinless fermions, hopping t=1
fc.set_hamiltonian(-sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
                        for i in range(n-1)))
cdc = fc.vev(fc.Cdag[0]*fc.C[5])              # <c^dag_0 c_5>
```

The equal-time structure factor is its Fourier transform,
$S(q)=\sum_{i,j}e^{iq(i-j)}\langle O_iO_j\rangle$. This is the
quantity measured by neutron or X-ray diffraction, and it is the
frequency integral of the [dynamical correlators](dynamical-correlators.md).

![Spin correlations in spin-1/2 and spin-1 chains](img/ground-state_correlators.png#only-light)
![Spin correlations in spin-1/2 and spin-1 chains](img/ground-state_correlators-dark.png#only-dark)

The figure shows $|\langle S^z_iS^z_{i+r}\rangle|$ in two open Heisenberg
chains with $n=64$, measured from site $i=16$. The spin-1/2 chain is
gapless, and its correlations decay as a power law, $\sqrt{\ln r}/r$
(dashed line). The small zigzag between even and odd $r$ is an effect of
the open ends. The spin-1 chain has the Haldane gap, and its correlations decay
exponentially, as $e^{-r/\xi}/\sqrt r$ with $\xi=6.03$ (dotted line). A
free fit of the DMRG data gives $\xi=6.09$. In the spin-1 chain, the two
end sites are spin 1/2. They bind the edge states of the open chain, so
that the ground state is unique.

??? example "Code of this figure (docs/figures/ground-state_correlators/)"

    ```python title="compute.py"
    --8<-- "ground-state_correlators/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "ground-state_correlators/plot.py"
    ```

## Energy fluctuation

The energy variance tells us how close the state is
to an eigenstate of $H$:

$$\delta E=\sqrt{\langle H^2\rangle-\langle H\rangle^2}.$$

```python
de = sc.gs_energy_fluctuation()
```

For an exact eigenstate $\delta E=0$. In DMRG, $\delta E$ comes from the
truncation of the bond dimension, so it is a direct check of `maxm`. It is
a stricter check than the energy itself: roughly, the energy error is of
order $\delta E^2$, while the error of other observables is of order
$\delta E$. The figure in
[Ground-state energy](#ground-state-energy) shows this on a Heisenberg
chain.

## Fixed particle number or fixed magnetization

Without any constraint,
DMRG returns the global ground state, at whatever particle number or total
$S^z$ it has. When $H$ conserves a charge $Q$, we can instead ask for the
ground state of one sector,

$$E_0(q)=\min_{\hat Q|\psi\rangle=q|\psi\rangle}
\frac{\langle\psi|H|\psi\rangle}{\langle\psi|\psi\rangle}.$$

Here `fc` is the fermionic chain of [Static correlators](#static-correlators),
and `hc` is a Hubbard chain on native spinful sites:

```python
hc = fermionchain.Spinful_Fermionic_Chain_Native(n)
hop = sum(hc.Cdagup[i]*hc.Cup[i+1] + hc.Cdagdn[i]*hc.Cdn[i+1] for i in range(n-1))
hc.set_hamiltonian(-(hop + hop.get_dagger())
                   + 4.0*sum(hc.Nup[i]*hc.Ndn[i] for i in range(n)))   # U=4
fc.set_conserved_sector(Nf=6)          # exactly 6 fermions
sc.set_conserved_sector(Sz=0)          # total Sz = 0
hc.set_conserved_sector(Nf=8, Sz=0)    # Hubbard chain: both
fc.set_conserved_sector()              # back to the full Hilbert space
```

`Sz` is given in units of $1/2$, so `Sz=2` means $S^z_\mathrm{tot}=1$.
A penalty $\lambda(\hat Q-q)^2$ in $H$ fixes the charge too, but with a large
$\lambda$ the sweeps can stay in a wrong state. Prefer the sector.
The available charges are `Nf` for spinless fermions, `Sz` for spins, both
for spinful fermions, and `Nb` for bosons. A chain of spins and bosons takes
`Nb`, and a chain of spins and fermions `Nf`, each alone or together with
`Sz`. Alone it serves a Kondo chain in a transverse field, for example.

Some charges are conserved only modulo a number. With pairing the number of
fermions is not conserved, but its parity is. It is `Pf`, 0 for an even and 1
for an odd number. On a parafermion chain
the charge is `T`, the sum of the clock variables modulo $N$, from 0 to $N-1$.
Spins and bosons have parities too:

- `Ps` is the parity of the steps of all spins from their lowest state, and an
  up electron counts as one step. A coupling $S^x_iS^x_j$ conserves `Ps` but not
  `Sz`. It is the parity of the XYZ chain, and of the Ising chain in a
  transverse field, with the field written along $z$.
- `Pb` is the parity of the number of excitations, the bosons and the steps of
  the spins. The Rabi coupling $S^x(a+a^\dagger)$ conserves only this one.
- `Nexc` is the number of excitations itself, on a chain of spins and bosons.
  The Jaynes-Cummings coupling $S^+a+S^-a^\dagger$ conserves it.

All these charges can be given together, for example `Nf` with `Ps`, or `Nb`
with `Ps`. For a Kitaev chain the difference between the two parities is the energy of
the lowest state inside the gap:

```python
kc = fermionchain.Fermionic_Chain(n)
h = sum(-kc.Cdag[i]*kc.C[i+1] + 0.5*kc.C[i]*kc.C[i+1] for i in range(n-1))
kc.set_hamiltonian(h + h.get_dagger() + 0.5*sum(kc.N))
e = []
for parity in (0, 1):
    kc.set_conserved_sector(Pf=parity)
    e.append(kc.gs_energy())
print(e[1] - e[0])                     # close to 0: two Majorana end modes
```

With sectors we compute the addition spectrum $E_0(N)$, the
[charge gap](excited-states.md#gap-to-another-particle-number), and the
magnetization curve, each point being a true ground state of its own
sector. The same calls work with `mode="ED"`, where the size limit is on
the dimension of the sector and not on the whole Hilbert space: two
fermions on 30 sites are solved exactly. On large chains a sector is also
faster with DMRG.

![Magnetization curves from sector energies](img/ground-state_sectors.png#only-light)
![Magnetization curves from sector energies](img/ground-state_sectors-dark.png#only-dark)

The figure shows the magnetization curve of two open chains with $n=32$.
In a field $h$, the ground state is in the sector $M=S^z_\mathrm{tot}$ that
minimizes $E_0(M)-hM$. So the magnetization jumps from $M$ to $M+1$ at
$h_M=E_0(M+1)-E_0(M)$, and one solve per sector gives the whole curve. For
the XX chain ($S^xS^x+S^yS^y$) the steps follow the free-fermion curve
$\arcsin(h/J)/\pi$ (dashed line), and every $E_0(M)$ agrees with free
fermions on the same chain within $3\times10^{-10}$. The Heisenberg chain saturates
close to $h_s=2J$; on this open chain the last step is at
$J(1+\cos(\pi/n))=1.995\,J$.

??? example "Code of this figure (docs/figures/ground-state_sectors/)"

    ```python title="compute.py"
    --8<-- "ground-state_sectors/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "ground-state_sectors/plot.py"
    ```

Inside a sector, every operator must conserve the charge. An operator that
changes it, for example $c_i$ at fixed $N_f$ or $S^x_i$ at fixed $S^z$,
is refused. The exceptions are a [dynamical correlator](dynamical-correlators.md)
and a [local quench](real-time.md#local-quench), which take such operators in a
sector as well. To apply such an operator to the
sector ground state, first convert the state to an ordinary MPS:

```python
fc.set_conserved_sector(Nf=6)
fc.gs_energy()
fc.promote_to_dense()                    # same state, no sector
wf = fc.applyoperator(fc.C[3], fc.get_gs())   # c_3 |GS_N>, now with 5 fermions
```

Change `maxm` and the other settings before this step. A change after it makes
the next `gs_energy()` solve again, now in the full space, and the state can
leave the sector.

Two ground states with $N$ and $N-1$ fermions, both converted this way, can
be compared directly. This gives for example the photoemission weight
$Z_i=|\langle\mathrm{GS}_{N-1}|c_i|\mathrm{GS}_N\rangle|^2$
(see `examples/groundstate/sector_promotion_to_dense`).
