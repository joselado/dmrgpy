# Non-Hermitian Hamiltonians

On this page $H\neq H^\dagger$: gain and loss, complex or non-reciprocal
hopping, or the effective Hamiltonian of an open system between quantum
jumps (the full Lindblad dynamics is on [Open systems](open-systems.md)).
We find the levels of smallest real part with their left and right
states, the excited states, the time evolution and the dynamical
correlators.

## Levels and left and right states

When $H\neq H^\dagger$ (gain and loss,
complex or non-reciprocal hopping), the ground state is the eigenvalue with
the smallest real part. Eigenstates come in left and right pairs,

$$H|\psi_R\rangle=E|\psi_R\rangle,\qquad
H^\dagger|\psi_L\rangle=E^*|\psi_L\rangle,\qquad
\langle\psi_L|\psi_R\rangle=1.$$

`gs_energy()` detects a non-Hermitian $H$. With `mode="DMRG"` it evolves a
random state in imaginary time with $H$ itself,
$|\psi(\tau)\rangle\propto e^{-\tau H}|\psi(0)\rangle$, normalized at every
step. The levels of smallest real part grow fastest, so the state ends in
their span. Several levels often share that real part, for example a
complex-conjugate pair in a PT-symmetric chain. Then the state keeps
rotating between them, so the energies are read from a small
diagonalization of $H$ in the span of the last states of the evolution.
The left state comes from the same evolution with $H^\dagger$. Here `fc`
is a fermionic chain with a non-Hermitian Hamiltonian, for example a
staggered imaginary potential $i\gamma(-1)^in_i$:

```python
e = fc.gs_energy()              # E; stores the right state as the ground state
es, res = fc.get_nh_levels()    # the levels of smallest real part, with residuals
e, psil, psir = fc.nhdmrg()     # non-Hermitian DMRG: E, left and right states
```

`get_nh_levels()` returns every level it finds, sorted by real part, with
its relative residual. When the spectrum is degenerate in the real part,
the first entries are all the levels that share it, which a single
eigenpair cannot show. `vectors=True` also returns their right states. A
level in a symmetry sector the random start has no weight in does not
appear. `nhdmrg()` is non-Hermitian DMRG (NH-DMRG), which returns one
left and right pair.

The energy is not a variational bound, so the result is checked with the
residuals $\lVert H|\psi_R\rangle-E|\psi_R\rangle\rVert$ and
$\lVert H^\dagger|\psi_L\rangle-E^*|\psi_L\rangle\rVert$. The keywords are:

- `tol`: the largest relative residual accepted (default `1e-4`).
- `ntries`: how many times NH-DMRG restarts from a random state when the
  residual is too large (default 5).
- `fc.nh_gs_method` (default `"imaginary_time"`): `"nhdmrg"` makes
  `gs_energy()` use NH-DMRG. NH-DMRG is faster where it converges, and the
  imaginary-time route also runs it when its own result fails the residual
  check, keeping the pair with the smaller residual. When neither passes,
  that pair is returned with a warning.
- `fc.maxm`: the state has to hold all the levels that share the real part
  at once, so a multiplet of many tied levels needs a larger bond
  dimension than one level does. Raise it when the check fails.

!!! note "Backends"
    The imaginary-time route and `get_nh_levels()` run on
    `itensor_version=3` and `"python"`, without a conserved sector. On the
    other backends `gs_energy()` uses NH-DMRG, which works on
    `itensor_version=2`, `3`, `"python"` and `"julia_live"`. In a
    conserved sector `gs_energy()` uses NH-DMRG too, and on
    `itensor_version=3` and `"python"` it returns the level of smallest
    real part inside the sector.

See `examples/non_hermitian/nh_levels_imaginary_time`, where the four
levels of smallest real part of a PT-symmetric XX chain come out together.

For a non-Hermitian $H$ the count is over the real
parts, so a complex-conjugate pair counts twice; `dmode="complex"` counts
the levels at the complex value of $E_0$ instead.

A non-Hermitian $H$ is
also accepted, and then $\lambda$ is the complex eigenvalue with the
smallest real part.

## Excited states

Excited states of a non-Hermitian $H$ come from `get_excited_states(n)` and
`get_excited(n)`. They use the implicitly restarted Arnoldi method on
matrix product states, followed by the diagonalization of $H$ in the span
of the states found. The states are right eigenvectors, and the energies
are $\langle\psi|H|\psi\rangle$ of the normalized right state. The residual
$\lVert H\psi-E\psi\rVert$ of every state is measured and stored in
`excited_residuals`, relative to the scale of $H$, and a warning names
every state above the tolerance. When the bond dimension truncates, this
residual is what tells you that `maxm` limits the result. One search finds
the copies of a degenerate level only in part, so check a highly
degenerate spectrum against `mode="ED"` on a small chain.

- `recursive=True`: one search per state, slower and less reliable than
  the default single search.
- `ncv`: the size of the Krylov space, 40 by default.

![Skin effect of the interacting Hatano-Nelson chain](img/excited-states_nonhermitian.png#only-light)
![Skin effect of the interacting Hatano-Nelson chain](img/excited-states_nonhermitian-dark.png#only-dark)

The figure shows the many-body skin effect of an interacting
Hatano-Nelson chain at half filling, with hopping $t\pm\gamma$ and a
nearest-neighbor repulsion $V=t$. On the left is the density of the right
ground state, $\langle\psi_R|n_i|\psi_R\rangle/\langle\psi_R|\psi_R\rangle$,
from `nhdmrg()` on 16 sites. It is flat at $\gamma=0$, and charge moves to
the left end as $\gamma$ grows. On the right is the charge moved into the
left half. The dashed curves are exact, since with open ends $H$ is a
similarity transform of a Hermitian chain, and ED on 10 sites agrees with
NH-DMRG to $10^{-14}$. The problem becomes ill conditioned fast with $n$
and $\gamma$; `nhdmrg` warns when it does not converge, and again each
time the unconverged state is used.

??? example "Code of this figure (docs/figures/excited-states_nonhermitian/)"

    ```python title="compute.py"
    --8<-- "excited-states_nonhermitian/compute.py"
    ```

    ```python title="plot.py"
    --8<-- "excited-states_nonhermitian/plot.py"
    ```

## Real-time evolution

For a non-Hermitian $H_1$, `evolve_and_measure` gives the normalized
$\langle\psi(t)|O|\psi(t)\rangle/\langle\psi(t)|\psi(t)\rangle$, the
no-jump trajectory of an open system. The biorthogonal formulation uses a
second observable. We evolve a right state under $H$ and a left state under
$H^\dagger$, both from $|\psi(0)\rangle$:

$$O_{LR}(t)=\frac{\langle L(t)|O|R(t)\rangle}{\langle L(t)|R(t)\rangle},\qquad
|R(t)\rangle=e^{-iHt}|\psi(0)\rangle,\quad |L(t)\rangle=e^{-iH^\dagger t}|\psi(0)\rangle.$$

This is $\langle\psi(0)|e^{iHt}Oe^{-iHt}|\psi(0)\rangle$, the Heisenberg
picture of a non-Hermitian generator. It enters the dynamical quantum phase
transitions of non-Hermitian chains. For a Hermitian $H$ the two
observables are the same.

```python
sc.set_hamiltonian(h0)
wf0 = sc.get_gs()
sc.set_hamiltonian(h1 + 0.3j*sc.Sz[0])     # non-Hermitian H1
(ts, sz, info) = sc.evolve_and_measure_biorthogonal(sc.Sz[2], wf0,
                                                   nt=100, dt=0.05, info=True)
```

The overlap $\langle L(t)|R(t)\rangle$ is conserved by the exact evolution,
so its drift `info["eps"]` is a check of the truncation, not a bound on
the error of $O_{LR}$. The
method warns when it exceeds $10^{-3}$; then raise `sc.maxm` or lower
`sc.cutoff`. The drift does not see the error of the time step, since a
step error conserves the overlap too, so check `dt` by halving it. `info["beta"]` is $|\langle L|R\rangle|$ for unit
states: it decays when gain and loss pull the two states apart, and then
the ratio is more sensitive to truncation. Once it falls below about
$10^{-5}$, the error of $O_{LR}$ can be 100 times the drift. It uses two-site TDVP, on
`itensor_version=3` and `"python"`; `mode="ED"` states are evolved exactly.
The method follows arXiv:2609.15099 (Javanmard and Kazemian), with each
state truncated on its own.

## Dynamical correlators

For a non-Hermitian $H$ the ground state is a pair of left and
right eigenstates, and the correlator is
$\langle\psi_L|A(z)B|\psi_R\rangle$. `submode="KPM"` then uses the
non-Hermitian KPM of [PRL 130, 100401](https://doi.org/10.1103/PhysRevLett.130.100401),
and needs `E_max`, an upper bound on the spectral radius of $H$. It
recomputes the moments at every frequency, so it is much slower. `"CVM"`,
`"CVM_explicit"` and `"EX"` also work; the other submodes raise an error.
Non-Hermitian KPM works with `mode="ED"`, `itensor_version=3`,
`"python"` and `"julia_live"`. See `examples/non_hermitian/nhkpm_v3_VS_ED`.
