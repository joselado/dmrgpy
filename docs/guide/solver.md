# Controlling the solver

On this page we control the DMRG solve itself: the sweep schedule, the
one-site updates, and copies of a chain. The state a solve starts from
is on [Starting states](starting-states.md). The physics of the
ground state is on the [Ground state](ground-state.md) page; here `sc` is
its Heisenberg chain.

## Sweep schedule

Each sweep moves through the chain and updates two sites at a time,
keeping at most `sc.maxm` Schmidt states on every bond. The settings are:

- `sc.maxm` (default 64): the bond dimension. The one that sets the
  accuracy; increase it until the result stops changing.
- `sc.nsweeps` (default 15): the number of sweeps. A gapped chain
  converges in a few sweeps, a critical or frustrated one needs more.
- `sc.cutoff` (default $10^{-12}$): Schmidt weights below this are
  discarded, so a weakly entangled bond uses fewer than `maxm` states.
- `sc.noise` (default $10^{-7}$): a small density-matrix perturbation
  during the first half of the sweeps, which helps the state leave a
  local minimum, for example a product state that is an exact
  eigenstate. It is zero in the final sweeps, so it does not bias the
  result. Raise it to $10^{-5}$ when a solve is stuck, set it to 0 for a
  model that converges without it.
- `sc.bond_ramp` (default `True`): the first half of the sweeps grow the
  bond dimension geometrically from `sc.bond_ramp_start` (default 10) to
  `maxm`, and the second half run at `maxm`. The early sweeps mostly
  locate the right state and gain little from a large bond dimension, so
  this makes the solve cheaper without changing the result. Set it to
  `False` to run every sweep at `maxm`; `sc.bond_ramp_fraction` (default
  0.5) is the fraction of the sweeps spent growing. A first solve in a
  conserved sector on `itensor_version=3` runs every sweep at `maxm`,
  since there the early sweeps at a small bond dimension can settle in
  the wrong value of a charge the sector does not fix.
- `sc.verbose = True`: prints the progress of each sweep, to see whether
  `nsweeps` is enough.

These settings are also constructor keywords,
`Spin_Chain(sites, maxm=60, nsweeps=20)`. The chain remembers the solved
state: `gs_energy()` and `get_gs()` return it without a new solve as long
as the Hamiltonian and the settings above do not change, and
`sc.restart()` forgets it.

## One-site updates with bond expansion

The default sweep updates two sites at a time. This lets a bond grow, but
the local problem has dimension $d^2D^2$, so it becomes expensive for a
large local dimension $d$, for example $d=4$ in a Hubbard chain. A one-site
update costs only $dD^2$, but alone it cannot grow a bond: from a product
state it stays a product state. Controlled bond expansion (Gleis, Li and
von Delft, [PRL 130, 246402 (2023)](https://arxiv.org/abs/2207.14712))
solves this. Before each one-site update, the bond gets the few new states
on which $H|\psi\rangle$ has weight outside the current two-site space,
the part that a two-site update would add. After the update the bond is
cut back to `sc.maxm`. So it converges like two-site DMRG with one-site
local problems.

```python
sc.dmrg_method = "CBE"
e0 = sc.gs_energy()
```

- `sc.dmrg_method` (default `"TWO_SITE"`): `"CBE"` for one-site updates
  with controlled bond expansion. Use it for chains with a large local
  dimension; for spin-1/2 chains the two-site update is usually faster.
- `sc.cbe_delta` (default 0.1): each bond is expanded to $(1+\delta)$`maxm`
  states before the update, as in the paper.

On `itensor_version="python"` it also works with a conserved sector
([Fixed particle number or fixed magnetization](ground-state.md#fixed-particle-number-or-fixed-magnetization)).

!!! note "Backends"
    `"CBE"` exists on `itensor_version="python"`, on
    `itensor_version=3` and on `"julia_live"`; on the last two it does not
    work in a conserved sector. The
    other backends raise an error, and so do the excited-state search and
    the non-Hermitian ground state.

See `examples/groundstate/cbe_ground_state`.

## Several chains

`sc.copy()` returns an independent chain with the same Hamiltonian and
settings, to compare two values of `maxm` on the same model, or to keep a
converged chain while another one is modified. Two chains never share a
state.

Two methods solve an auxiliary problem on a copy of the chain and leave
`sc` untouched:

```python
e_min = sc.lowest_eigenvalue(sum(sc.Sz))   # smallest eigenvalue of any Hermitian operator, here -n/2
W = sc.bandwidth(h)                        # E_max - E_min of H
```

The bandwidth is the energy scale the kernel polynomial method rescales
by ([Choosing a correlator method](correlator-methods.md)).

!!! note "Backends"
    `cutoff`, `noise`, the warm starts and the bond ramp work on every
    backend. `verbose` prints on `itensor_version=2`, `3` and `"python"`.
