# Converging the ground state

On this page we control the DMRG solve itself: the sweep schedule, the
state a solve starts from, the one-site updates with bond expansion, and
saving a state to a file. We come here when an energy does not converge,
or when a solve lands in a wrong state. The physics of the ground state is
on the [Ground state](ground-state.md) page, and we use its Heisenberg
chain:

```python
from dmrgpy import spinchain
n = 20
sc = spinchain.Spin_Chain(["S=1/2" for i in range(n)])
h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        for i in range(n-1))
sc.set_hamiltonian(h)
```

## Sweep schedule

Each sweep moves through the chain and updates two sites at a time,
keeping at most `sc.maxm` Schmidt states on every bond. The settings are:

- `sc.maxm` (default 64): the bond dimension. The one that sets the
  accuracy; increase it until the result stops changing.
- `sc.nsweeps` (default 15): the number of sweeps. A gapped chain
  converges in a few sweeps, a critical or frustrated one needs more.
- `sc.cutoff` (default $10^{-12}$): Schmidt weights below this are
  discarded, so a weakly entangled bond uses fewer than `maxm` states.
  Keep the default where far sites are coupled: with a larger value the
  sweeps can stop well above the ground state.
- `sc.noise` (default $10^{-7}$): a small density-matrix perturbation
  during the first half of the sweeps, which helps the state leave a
  local minimum, for example a product state that is an exact
  eigenstate. It is zero in the final sweeps, so it does not bias the
  result. Raise it to $10^{-5}$ when a solve is stuck, set it to 0 for a
  model that converges without it.
- `sc.bond_ramp` (default `True`): the first sweeps grow the bond
  dimension from `sc.bond_ramp_start` (default 10) up to `maxm`, which
  makes the solve cheaper without changing the result. `False` runs every
  sweep at `maxm`.
- `sc.verbose = True`: prints the progress of each sweep, to see whether
  `nsweeps` is enough.

These settings are also constructor keywords,
`Spin_Chain(sites, maxm=60, nsweeps=20)`. The chain remembers the solved
state: `gs_energy()` and `get_gs()` return it without a new solve as long
as the Hamiltonian and the settings above do not change, and
`sc.restart()` forgets it.

## Starting from a given state

By default a solve starts from a random state. `wf0=` starts the sweeps
from a state we give, for example the ground state of the previous point
of a parameter scan:

```python
import numpy as np
bs = np.linspace(0.0, 0.5, 11)
hst = sum((-1)**i*sc.Sz[i] for i in range(n))     # staggered field
wf = None
es = []
for b in bs:
    sc.set_hamiltonian(h + b*hst)
    es.append(sc.gs_energy(wf0=wf, reconverge=True))
    wf = sc.get_gs()                                # start of the next point
```

`sc.set_initial_wf_guess(wf)` does the same for the next solve. A warm
start follows one branch of states along the scan, which is what we want
when a symmetry-broken state has to be tracked, or when the solve from a
random start lands in a wrong state. It can be wrong across a level
crossing of a conserved quantity. In a scan over a uniform field
$B\sum_iS^z_i$ the ground state jumps from one $S^z_\mathrm{tot}$ sector
to the next, and a state in the old sector leaves it only through the
noise term, slowly. With a few sweeps the warm start then stays in the old
sector, with an energy that is too high. Start from a random state there.

Three more states are useful here. `sc.random_mps()` is a random
normalized MPS, a start that tests whether a solve depends on where it
begins. `mps.random_product_state(sc)`, with `from dmrgpy import mps`, is a random
state with no entanglement, on any kind of site. In a conserved sector it is one
basis state of the sector. It is also a start for a
[time evolution](real-time.md).
`sc.get_gs(best=True, n=3)` solves `n` times from independent
random starts and keeps the lowest energy, for a frustrated or disordered
chain where a single solve can end in an excited state.

## One-site updates with bond expansion

The default sweep updates two sites at a time. Its local problem has
dimension $d^2D^2$, which is expensive for a large local dimension $d$,
for example $d=4$ in a Hubbard chain. A one-site local problem has
dimension only $dD^2$, but alone it cannot grow a bond. Controlled bond
expansion (Gleis, Li and von Delft,
[PRL 130, 246402 (2023)](https://arxiv.org/abs/2207.14712)) solves this.
Before each one-site update, the bond gets the few states of the two-site
space, outside the current bond, on which $H|\psi\rangle$ has the largest
weight. After the update the bond is cut back to `sc.maxm`. So it converges like two-site
DMRG with one-site local problems.

```python
sc.set_hamiltonian(h)               # back to the Heisenberg chain
sc.dmrg_method = "CBE"
e0 = sc.gs_energy()
```

- `sc.dmrg_method` (default `"TWO_SITE"`): `"CBE"` for one-site updates
  with controlled bond expansion. Use it for chains with a large local
  dimension; for spin-1/2 chains the two-site update is usually faster. In a
  conserved sector on `itensor_version=3`, and for excited states, the
  two-site update runs, with a warning.
- `sc.cbe_delta` (default 0.1): each bond is expanded to $(1+\delta)$`maxm`
  states before the update, as in the paper.

See `examples/groundstate/cbe_ground_state`.

## Saving a state to a file

A state can be written to a file and read back in a later run. This is
useful on a cluster: one job solves the ground state, and other jobs
measure it or evolve it in time without solving again.

```python
wf = sc.get_gs()
wf.save("gs")                      # writes gs.npz

# later, in a new run with the same chain and Hamiltonian
wf = sc.load_state("gs")
sc.set_gs(wf)                      # the chain now measures this state
e = sc.gs_energy()                 # <wf|H|wf>, no sweep
```

The file holds the site tensors of the MPS and the list of sites of the
chain. The state comes back as it was saved, with the same norm and the
same bond dimensions. `load_state` only returns the state. After
`sc.set_gs(wf)` every method of the chain measures it, and
`sc.gs_energy(wf0=wf, reconverge=True)` sweeps from it instead.

- `wf.save(name)`: writes the state; `.npz` is added to the name.
- `sc.save_state(wf, name)`: the same, called on the chain. Use it for a
  `mode="ED"` state, so that the file also records the sites.
- `sc.load_state(name)`: reads the state on a chain with the same sites. A
  state of a conserved sector is also read by the chain without a sector, and
  a chain with `mode="ED"` reads an MPS as an ED vector.
