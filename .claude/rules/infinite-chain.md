---
paths:
  - "src/dmrgpy/infinitechain.py"
  - "src/dmrgpy/pyitensor/idmrg*.py"
  - "src/dmrgpy/pyitensor/vumps*.py"
  - "src/dmrgpy/mpscpp3/chain_session.h"
  - "tests/test_infinite*.py"
  - "tests/test_idmrg*.py"
  - "tests/test_vumps*.py"
  - "tests/test_audit_2026_12_13_infinite.py"
  - "tests/test_audit_2026_12_23_infexc.py"
  - "tests/test_audit_2026_12_23_infperf.py"
  - "tests/test_audit_2026_12_23_window.py"
  - "tests/test_audit_2026_12_23_vumps.py"
  - "tests/test_audit_2026_12_23_small9.py"
  - "tests/test_audit_2026_12_23_cpp10.py"
  - "tests/test_audit_2026_12_23_inf11.py"
  - "tests/test_audit_2026_12_23_inf12.py"
  - "tests/test_audit_2026_12_23_last13.py"
  - "tests/test_lanczos_residual_criterion.py"
  - "examples/idmrg/**"
  - "tests/test_audit_2026_12_23_infinite14.py"
  - "tests/test_audit_2026_12_23_parity18.py"
  - "tests/test_audit_2026_12_25_infinite.py"
  - "tests/test_audit_2026_12_27_inf.py"
  - "tests/test_holes_2026_12_25_infnh.py"
  - "tests/test_holes_2026_12_28_infinite.py"
  - "tests/test_audit_2026_12_30_infinite.py"
  - "src/dmrgpy/pyitensor/branches.py"
  - "src/dmrgpy/pyitensor/itebd.py"
---

# Infinite chains: iDMRG and VUMPS

These are the notes CLAUDE.md used to carry under its "ITensor library"
header; they load when `infinitechain.py`, `pyitensor/idmrg*.py`,
`pyitensor/vumps*.py`, `mpscpp3/chain_session.h` or one of their tests is
read or edited. The short version of the hard rules is in CLAUDE.md's
"Infinite chains" section; this file is the reasoning and the measurements
behind them.

## Upstream reference

ITensor's own infinite-MPS package,
<https://github.com/ITensor/ITensorInfiniteMPS.jl>, implements iDMRG, VUMPS,
the infinite MPO/`InfiniteMPS` types and the transfer-matrix fixed-point
machinery that `infinitechain.py`, `pyitensor/idmrg.py`,
`pyitensor/vumps.py` and the `ic_*`/`vx_*` helpers in
`mpscpp3/chain_session.h` reimplement here. It is not vendored in this repo
and dmrgpy does not depend on it; consult it as the reference implementation
when an infinite-chain algorithm (unit-cell gauging, McCulloch wavefunction
prediction, environment energy subtraction, fixed-point conventions for
`<Sz>`/correlators) looks wrong or ambiguous, the same way `mpscppN/ITensor`
is consulted for the finite algorithms.

## Readers, long couplings and speed (2026-12-24)

- The Schmidt weights of a cut inside a grouped site are the singular
  values of AC reshaped at that cut, and those of the sequential solver are
  the ones of `C[p]`
  (`test_infinite_readers.py::test_cuts_and_profile_of_a_cell_against_a_long_chain`).
- The state of a topological superconductor breaks the fermion parity, so
  its entropy misses log(2), and the correlators of odd operators decay with
  the transfer matrix that carries the string. `get_bond_entropy` warns, and
  `get_correlation_length` takes the larger of the two radii.
- A topological superconductor can need a doubled cell. After the
  Jordan-Wigner transformation its two states are those of an Ising chain, and
  for positive hopping the order is antiferromagnetic, so the translation by
  one cell exchanges them. One cell is then solved on two
  (`_solve_over_the_period`), and the stored superposition is the state of
  definite parity, with the entropy larger by log(2)
  (`test_infinite_readers.py::test_superconductor_that_needs_two_cells`).
  With negative hopping the Kitaev chain converges at every `maxm` tried
  (1 to 8 at mu = 0, 0.5, 3, both backends).
- A rung of VUMPS at D of 1 and 2 takes at least 10 starts and does not stop
  when two agree (`vumps._rung_attempts`, `VumpsRung::nstart`). A random start
  ends in a metastable state about half of the time there, two such starts
  agree, and the rungs above inherit it. Do NOT remove the early stop at the
  larger rungs, where the time is
  (`test_audit_2026_12_24_hunt.py::test_vumps_does_not_end_in_the_false_vacuum`).
- A VUMPS run that stalls between 1e-9 and 1e-6 is extrapolated
  (`_StallAccelerator`, `Chain::vumps_accelerate`, both solvers on both
  backends). The stall comes when `maxm` cuts a multiplet of nearly equal
  Schmidt values: AL and AR keep turning, by 1e-3 to 1 per iteration, inside
  those bond directions, while AC and C are solved exactly and the energy is
  exact to 1e-12. The iteration has eigenvalues close to 1 and to -1 there,
  so a damped update cannot cure it. Do NOT start it above 1e-6
  (`_STALL_MAX`): a Haldane chain at `maxm=16` that is 1e-5 away was led to a
  state 5e-9 higher in energy. Do NOT shorten the wait of 20 iterations: at
  12 a run that converged by itself took 46 iterations instead of 38. The
  flag is unchanged. Still open: with one or three sites per cell and `maxm=8`
  the Kitaev chain (hopping -1, pairing 0.7, mu=0.4) stops at 1e-9 instead of
  2e-7, and tighter inner solves do not lower it
  (`tests/test_infinite_readers.py::test_vumps_converges_when_maxm_cuts_a_multiplet`).
- The primitives of `vumps_ms.py` are matrix products over all the channels
  at once. Do NOT go back to one `np.tensordot` per channel pair: they are
  called some 10^6 times per solve, and the calls cost more than the
  arithmetic.
- Tried and dropped for the grouped solver (`vumps.py`): H_AC and H_C as
  stacked matrix products over all the bond terms. Whole runs at D = 12 to 64
  went from 27 percent faster to 45 percent slower on a busy machine, with no
  trend in D.
- The transfers of the excitation ansatz are `_SiteTransfer`, applied site
  by site. The rank-4 tensor is built only for the dense LU, at
  D*D <= `_RESOLVENT_DENSE_MAX`.

## Inner tolerances and rungs of VUMPS (2026-12-23)

- The local solves and the environments of a VUMPS iteration follow the
  gauge mismatch (`vumps._InnerTolerance`, `VumpsInnerTolerance` in C++):
  1e-3 of it, at most 1e-4, down to the final tolerance. Only a tight
  iteration may end the run, since a Lanczos already below a loose
  tolerance returns its start, and AC and C that did not move read as
  converged. The returned environments are built anew at the full tolerance
  (`test_audit_2026_12_23_vumps.py::test_returned_state_is_stationary`).
- A loose iteration takes the bond candidates with no residual test. This
  shifts GL and GR by a multiple of the identity only, so do NOT run the
  guarded eigensolver there; a tight iteration still tests them
  (`::test_loose_environments_differ_by_a_multiple_of_the_identity`).
- A rung ends when two converged attempts share its lowest energy, within
  1e-9 of the unit of H. Do NOT end it at one: the warm start of an
  easy-axis chain converges to a saddle at D=4, about 3e-4 above the
  minimum (`::test_easy_axis_chain_is_not_left_at_a_saddle`). The smaller
  rungs give only a start, so they run to 1e-6 and with half the
  iterations.
- In a cell of several sites the right gauge of site n is compared with
  C[n-1] and the left one with C[n]. v3 used C[n] for both, so a cell of
  three or more sites had a mismatch of 1.3 to 1.4 for ever, and only the
  flag `converged` showed it
  (`::test_sequential_solver_gives_the_free_fermion_energy`).
- The dense H_eff(k) of the excitations is built from stacks of vectors
  (`idmrg_excitations._h_eff_action_many`), and equals the one built column
  by column
  (`test_audit_2026_12_23_small9.py::test_the_stacked_effective_hamiltonian_is_the_one_by_columns`).
- A real H runs in float64 on `"python"` when `maxm` is at least 32, on the
  rungs above D=16, and only after the real and the complex runs agree on
  the rungs up to D=16 (`vumps._climb_ramp`, both solvers). Do NOT drop this
  check: a real state cannot carry an order along y or a chirality, it is
  then the mixture of the state and its conjugate. Do NOT take float64 in
  the growth of iDMRG, which has no such check
  (`test_audit_2026_12_23_inf11.py::test_real_route_equals_the_complex_one`,
  `::test_order_along_y_stays_on_the_complex_route`,
  `::test_a_field_along_y_keeps_the_complex_route`). An order that sets in
  only above D=16 passes this check, so the last real state is tested for the
  mixture itself (`vumps._is_mixture`: an antisymmetric eigenvalue 1 of its
  transfer map between different states), and the complex ramp is solved too
  when it is one. Do NOT count symmetric fixed points, which are ordinary cat
  states, nor spare copies of one state on a larger bond. An order that the
  complex state has at the target D and not at half of it is still not seen
  (`test_audit_2026_12_23_infinite14.py::test_order_along_y_above_the_checked_bond_dimensions`,
  `::test_mixture_of_a_state_and_its_conjugate_is_recognized`,
  `::test_spare_copies_of_a_state_are_no_mixture`).
- On `"python"` a rung below the last one gives only a start, so only the
  last one may raise. v3 does the same (by reading there;
  `test_audit_2026_12_23_inf12.py::test_a_failing_smaller_rung_does_not_end_the_run`).
- The sequential solver of `"python"` takes one automaton size for the whole
  cell, and `vumps_ms.uniform_automaton` pads the smaller bonds with zero
  channels; do NOT catch `Exception` in its driver, which hid the shape
  error as a failed attempt
  (`test_audit_2026_12_23_inf12.py::test_polarized_cell_with_open_bonds`,
  `::test_free_fermions_with_bonds_of_different_range`).

## Subspace expansion on the D-ramp

One thing has already been ported from upstream: `pyitensor/vumps.py`'s
`_subspace_expand` (after upstream's `subspace_expansion.jl`) is how the
`"python"` VUMPS D-ramp warm-starts each rung. It picks the new bond
directions from the SVD of `H` projected into `AL`/`AR`'s null spaces,
instead of the noise-padding `_grow_initial_state` still does on
`itensor_version=3`. The expansion cannot change the state or the energy
(both enlarged tensors stay exactly isometric, `C` is embedded with zeros in
the new block), only how fast the next rung converges: a wash on most
models, and 4.6x faster plus 5x more accurate (and run-to-run reproducible,
which the noise start is not) on the hardest one tested, a gapless `D=8`
Heisenberg chain. `pyitensor/vumps_ms.py` (the sequential solver) has the
per-bond version too, a loop over every bond of the cell, which is the shape
upstream's own `subspace_expansion(psi, H)` has. Two things generalize
rather than repeat: bond `n`'s two null spaces come from different tensors
(`AL[n]` and `AR[n+1]`), so `AR[n]`'s new directions come from bond `n-1`;
and the cell's last bond straddles the cell boundary, where the right
environment, automaton and tensor are site 0's of the next cell, by
periodicity the same `GR[0]`/`W_list[0]`/`AR[0]` this cell already holds.
Every bond grows by the same amount so the state stays uniform-`D`. Measured
the same way (`nrestarts=1`, median of 5): a wash on TFIM and on the easy
rows, 4.3x faster on gapless Heisenberg `n_uc=2 D=8` (1701 to 909
iterations, 21.4s to 5.0s), and on `n_uc=1 D=8` (where neither start
converges within `maxiter`) 1.4x faster with the accuracy spread about 5x
tighter at both ends. `itensor_version=3`'s own `vms_ground_state` has not
picked up subspace expansion; it noise-pads (`Chain::vms_grow_init`, the
per-site `vumps_grow_init`). It did for a while have neither: its ramp's
`reuse` test compared the previous rung's tensor size against the new `D`,
so it could never hold across a rung and every rung started from pure
noise. That is not a speed nicety on a model whose exact state is smaller
than the requested `D`, see "Redundant bond dimension" below. The residual
criterion, the AC/C phase alignment and the variational safety net are now
ported too.

## Couplings reaching further than one unit cell

The sequential solver is also the route for couplings reaching further than
one unit cell, which used to be rejected outright
(`infinitechain._canonicalize_hamiltonian` refused any term touching both
the previous and the next cell). A Hamiltonian with reach>1 has no grouped
reach-1 representation on that cell at all, so `vumps_ground_state` sends it
to `vumps_ms` regardless of `n_uc`; `idmrg_excitations.is_reach_one` read
off the grouped automaton is the test. The excitation ansatz takes any reach
since 2026-12-24: a coupling of reach R passes through R-1 `links` between
pending channels, walked in the order of `_channel_order`. That is what
makes a long-range model affordable: range-R costs the sequential path R
extra automaton channels (linear), where the only previous route, rewriting
the chain on an `n_uc >= R` cell so every coupling is reach-1, costs the
grouped path a `d**R` supersite. `get_operator(name, i, group=c)` takes an
integer cell offset (`c = -1, 0, 1` being `L`, `C`, `R`) to write one, and
`_canonicalize_hamiltonian` canonicalizes a term's position by translating
it whole onto the cell its leftmost site lives in (well defined at any
reach, identical to the old three-cell rules everywhere those applied). Two
things worth knowing before touching this: `gs_method="idmrg"` needed no
change at all, since its growth loop consumes whatever `_build_periodic_mpo`
builds, and `_active_channels_at` has always carried one pending channel per
site of a term's reach, confirmed directly against exact answers, so do NOT
"fix" that by adding a guard; and `_window_hamiltonian` (`kpm_finite`'s
open-boundary tiling) tests the fit per term rather than dropping one fixed
copy, because a longer-ranged term runs off the end of the window sooner.
`itensor_version=3` has the same dispatch (`Chain::vumps_ground_state`'s
`use_multisite`, on `vumps_is_reach_one`) and agrees with `"python"` to
2e-13. `vev`/`correlator` follow along on it too, at any `n_uc` and any
reach. They briefly did not, and the reason is worth keeping: the C++ picks
the SOLVER on `n_uc>2 || reach>1` while `infinitechain.py` picked the READER
on `n_uc>2` alone, so a reach>1 chain on a short cell ran the sequential
solver and was then handed to the grouped reader, which had no snapshot,
even though `Chain::vms_onsite_expectation`/`vms_two_point_correlator`
could answer it and had existed since `b81b6a9`.
`Chain::vumps_onsite_expectation`/`vumps_two_point_correlator` now fall
through to the `vms_*` pair on `have_vms_snapshot_`, i.e. the snapshot that
exists decides the reader, and the Python side has no dispatch of its own
left to drift. `tests/test_infinite_long_range.py`,
`examples/idmrg/long_range_infinite_chain`.

## Redundant bond dimension

Redundant bond dimension used to be fatal on `itensor_version=3`. A gapped
model's exact state often needs fewer directions than the requested `maxm`
(a field-polarized chain needs exactly one), the extra ones then carry no
weight, and the transfer matrix picks up a decoupled unimodular block: a
genuinely DEGENERATE dominant eigenvalue, which looks identical to the one
thing `vx_check_perron_nondegenerate` exists to reject (a "cat state": two
branches with matched nonzero weight). So `gs_energy()` raised "every
attempt at D=... failed" for any such model at `maxm>1` on the sequential
solver, and the grouped one survived only by never landing exactly on the
degeneracy (its second eigenvalue was measured at 0.99996, just outside the
guard's 1e-9). Both environment builders now fall back to the fixed points
the state itself names, `C C^dag`/`C^dag C` (`Chain::vx_bond_fixed_points`),
exact under redundancy, and for a real cat state the same branch mixture an
unchecked eigensolver would give, where the eigensolver may instead return
an arbitrary single branch with its own wrong energy. Note what was tried
first and is the WRONG shape: a threshold on `C`'s weight spectrum to tell
redundancy from a cat state. The guard trips mid-convergence, where the
redundant direction is still on its way down, so the ratio to catch is a
moving number (2.7e-9, 1.2e-4 and 1.6e-2 on three cells of the same model)
with no defensible cutoff.

The pure-Python reference has since gone one step further, and the ORDERING
is the point: both its environment builders (`vumps_ms._cell_fixed_points`
on the sequential path, `vumps._transfer_fixed_points` on the grouped one)
prefer the bond candidate, `C C^dag` for the AL transfer's right fixed
point and `conj(C^dag C)` for the AR transfer's left one in this codebase's
`X[ket,bra]` ordering, whenever it reproduces itself under the transfer map
to a residual <= 1e-6, which in mixed canonical gauge is an exact algebraic
identity and therefore a yes/no test rather than a tuned threshold, so at
convergence no eigensolve runs at all; the guarded eigensolver runs only
when the residual says the gauge relation does not hold, and the two are
cross-checked against each other by residual. That is bond-candidate-FIRST,
and `itensor_version=3` got there on 2026-09-12: `Chain::vx_choose_fixed_point`,
one shared selection that both `vumps_build_environments` and
`vms_environments` go through, where each used to hold its own
`catch (ITError const&)` reaching `vx_bond_fixed_points` as a failure
fallback.
The difference between the two orderings was measurable and was not in the
C++'s favour: on a field-polarized reach-1 one-site cell at `maxm=4`,
`gs_energy()` on `itensor_version="python"` raised "every attempt at D=4
failed" in 7 of 20 runs before its own change and 0 of 20 after, while
`itensor_version=3` returned energies below the exact variational minimum
at a rate that moved between runs and builds (13 and 17 of 80 measured at
D=6 on the grouped cell, worst 2.3e-8; worst 2.8e-3 on the sequential one)
where `"python"` did so in 0 of 40. It is now 0 of 330 past 1e-12 across six
cells. NUMBERS CHANGE: any `itensor_version=3` VUMPS energy from before
2026-09-12 on a model whose exact state is smaller than the requested
`maxm` is not comparable, on either solver; those were wrong, not merely
less converged. Energies from runs that were already fine move only at
about 1e-15. Quote the threshold with any rate, as the known-issue file
itself instructs; see `docs/known_issue_v3_vumps_variational_floor.md`, now
FIXED, and `tests/test_vumps_redundant_bond_dimension.py`, whose narrow
`xfail` came out and which gained a repeated-run guard (a 6-in-30 defect is
invisible about 80% of the time to a one-run test).

Porting that ordering is what caught a latent defect in the primitive
itself, and the lesson generalizes: `vx_bond_fixed_points`' LEFT candidate
was `C^dag C` where the `X[ket,bra]` ordering needs `conj(C^dag C)`, the
transpose. Nothing had caught it because nothing had ever measured that
candidate; adding the residual read it immediately (4e-15 for the correct
orientation against 0.38 to 0.53 for the transpose, at convergence on the
polarized cell at D=6). It survived because the only two models this
function had been exercised on, a field-polarized chain, whose converged
`C` is real diagonal, and AKLT, whose `C` is real, both have a real
symmetric `C^dag C`, where the two orientations coincide. A fallback that is
only reached on failure is a fallback nothing validates.

## The Lanczos stopping criterion

Reading that led to a bigger, unrelated find, and it is the one to know
about: `pyitensor/dmrg.py`'s `_lanczos_ground_state` stops when the lowest
Ritz value stops moving. For a Hermitian operator the value error is
quadratic in the eigenvector error, so a value tolerance of 1e-12 caps the
eigenvector at about 1e-6: fine for finite DMRG, which reports energies, and
fatal for VUMPS, whose convergence criterion is a norm difference between
`AC` and `C`, two independently-solved eigenvectors. VUMPS's gauge mismatch
therefore floored at about 1e-6 and `tol=1e-10` was unreachable at any
number of outer iterations, while the energy was already correct, which is
exactly why nothing in `tests/` caught it. `_lanczos_ground_state` has an
opt-in `residual_tol` (Ritz residual `beta*|s_k|`, free from the
tridiagonal problem) that `vumps.py`/`vumps_ms.py` pass as `tol/10`; every
other caller is byte-identical. Alongside it, `AC`/`C` are sign-aligned
against the vectors they were warm-started from: solved independently,
their relative sign was arbitrary, and a flip made the mismatch read about
4 instead of about 1e-6 in 11 of every 100 iterations. Measured through the
public driver: `D=8` TFIM went from `converged` in 0/3 runs to 3/3, and
32.6s to 6.7s (g=1.5), 38.4s to 4.6s (critical g=1.0), energies unchanged
to every printed digit.

One consequence looked alarming and, measured, is not: finite DMRG's own
local solves carry the same ~1e-6 per-solve eigenvector cap, so anything
consuming a DMRG wavefunction rather than its energy was flagged as worth a
look. It has had one (2026-09-12) and the answer is that the cap does not
reach any consumer. On an 8-site Heisenberg chain at FULL bond dimension,
where the MPS can represent the exact state so the local solver is the only
error left, energies, `<Sz_i>`, two-site correlators, the bond entropy,
`<wf|wf>` and the first three excited states all agree with ED to
1e-13..1e-15, and forcing `residual_tol=1e-13` into finite DMRG's own two
`_lanczos_ground_state` call sites (`dmrg.py:421`/`:726`) moves every one of
them by <= 5e-15. Below full bond dimension the error is
truncation-dominated and the criterion makes no systematic difference either
way: swept over `maxm` in 4..32 against ED, the loose/tight difference in the
excited-state errors is non-monotonic noise (tight is slightly worse at
maxm=8 and 12), not an improvement. The mechanism is the sweep: each local
solve is warm-started from the previous sweep's own tensor and the sweep is
iterated to convergence, so a per-solve vector error contracts instead of
accumulating, which is exactly what VUMPS lacks, its criterion being a
difference between two independently solved eigenvectors with no outer
contraction. So do not "fix" finite DMRG's criterion on this reasoning; it
costs Krylov iterations and buys nothing measurable.

The C++ `itensor_version=3` port carried the eigenvalue criterion for a
while after this, so `Chain::vumps_ground_state` floored at about 1e-6 and
reported `converged=False` at `D>=8`, a documented divergence between the
two VUMPS backends. `Chain::vx_lanczos_ground_state` now has the same
`residual_tol` (both VUMPS drivers pass `tol/10`; every other caller is
byte-identical; since 2026-09-25b finding 24 its reference
`max(1,|lambda|)` is capped by the Hamiltonian's own unit, its largest
non-identity coefficient, on both backends, so that it holds in small units
and next to an offset) and `vx_align_phase` the same alignment, removing the
whole phase rather than just the sign, since a vector from the dense
`vx_dense_eig_max_` branch comes out of `zheev` with no fixed phase at all.
Re-measured through the public driver at `D=8`, `nrestarts=6`: `converged`
in 3/3 runs at both `g=1.5` and critical `g=1.0`, from 0/3.
`tests/test_lanczos_residual_criterion.py` covers both backends. See also
`docs/development.md`'s D-ramp section,
`tests/test_vumps_subspace_expansion.py`, and the measurement tables in
`vumps.py`'s own section comments.

That fix also overturned a previously-recorded diagnosis, which is worth
knowing before trusting a similar one: the tangent-space excitation ansatz's
accuracy loss at redundant bond dimension (excitation error 1.8e-15 at
`maxm=1` up to 3.5e-3 at `maxm=8` on an exactly-`D=1` state, and a ~33%
flake in the dispersion tests) had been investigated at length and
attributed to conditioning alone; `_random_raw_tensor`'s docstring in
`vumps.py` concluded "the ground-state solver is not the thing to change".
The amplification was real, but what it amplified was the ~1e-6
eigenvector error; the ground-state solver's stopping criterion was exactly
the thing to change. Re-measured, the error is now 1e-13 to 1e-12 across
`maxm` = 1..16 and no longer monotonic. The regression that pinned the
degradation now pins its absence
(`test_redundant_bond_dimension_no_longer_costs_excitation_accuracy`), as
its own predecessor's docstring had asked for; both docstrings keep the
superseded reasoning rather than deleting it.

## iDMRG on `itensor_version=3`

`gs_method="idmrg"` covers a cell of 1 or 2 sites and needs `maxiter` of at
least 2. On a larger cell the setter of `gs_method` takes "vumps" and warns, so
no reader sees "idmrg" there, and `infinitechain.gs_energy` checks `maxiter`
before either backend (ValueError). The C++ guards behind it are throws;
as ITensor's `Error()` they aborted the process on v3. Do NOT leave a check
of the public input to the C++ alone
(`test_audit_2026_12_23_cpp10.py::test_idmrg_refuses_what_it_cannot_solve`).

`Chain::idmrg_ground_state` is a full port of `pyitensor/idmrg.py`, static
observables included. It was for a long time only most of one, and the
three missing pieces are worth knowing about because they are exactly the
parts an energy-only test cannot see: (1) McCulloch's wavefunction
prediction (`theta = lambda_k . B_k . lambda_{k-1}^{-1} . A_k . lambda_k`)
as each micro-step's Krylov start, now `idmrg_wavefunction_prediction` (the
older heuristic it replaced, reusing a raw flat vector whenever its size
matches, survives as the fallback when the previous step's shapes do not
line up yet); (2) extraction of the converged unit cell from a single
micro-step's theta, now `idmrg_theta_cell` + `ic_canonicalize_cell`, kept on
the Chain as `idmrg_cell_`; tiling the per-micro-step `idmrg_U_` chain
instead (whose two ends live in bond bases minted by different micro-steps)
leaves the energy correct while putting `<Sz>` at -0.13 against an exact 0
on the XX chain; (3) the per-site energy baseline subtracted from both
growing environments each micro-step (`idmrg_subtract_energy_baseline`, the
reference `idmrg.h`'s `HL += -energy*IL`), with the density adding the shift
back. On top of (2), `bindings.cc` exposes
`idmrg_onsite_expectation`/`idmrg_two_point_correlator`/
`idmrg_local_excitation_gap`, so `gs_method="idmrg"` supports
`vev`/`correlator`/`local_excitation_gap` on `itensor_version=3`;
`td_dynamical_correlator_window`'s own connected-background subtraction
reads the same cell-based expectation value (it used to tile `idmrg_U_`,
i.e. it had the gauge bug (2) exists to fix).
`tests/test_infinite_chain.py::test_itensor_version3_matches_python_backend`
compares `vev` and a `correlator` sweep as well as `e0`, so the divergence
is guarded rather than merely documented, and
`tests/test_idmrg_correlator_v3.py` covers the surface directly.
`local_excitation_gap(window>0)` runs since 2026-12-24 on the superblock of
either backend. It inserts copies of the superblock's own `W_pL`, `W_pR`
in turn, and a rebuilt automaton must NOT replace them, since the channel
order of v3 is not that of `"python"`. The iMPS algebra (`imps_overlap`/
`apply_mpo`/`imps_sum`) is exposed since 2026-10-15 as
`Infinite_Many_Body_Chain.overlap`/`apply_operator`/`summps` on
`itensor_version="python"` for both `gs_method`s, and on
`itensor_version=3` for `gs_method="vumps"` (grouped cells; through
`vumps_apply_mpo`/`vumps_imps_sum`, the result loaded into a fresh Chain
by `vumps_load_uniform_state`), and since 2026-12-24 for v3
`gs_method="idmrg"` with the Python kernels on the exported cell
(`idmrg_get_cell`, `idmrg_load_cell`; `kpm_finite`'s window chain follows
the chain's own backend); `overlap` returns the fidelity per site
as the spectral radius of the mixed transfer matrix, not one eigenvalue,
since a state and its spin-flipped copy give a tied pair of opposite sign.

The iDMRG static observables on v3 are dense arrays, not ITensors: the
`ic_*` helpers in `chain_session.h`, the same design (and for the same
reasons) as the VUMPS `vx_*` ones next to them. Two deliberate departures
from a literal transcription of `idmrg.py`, both pure performance and
neither changing a returned number: the measurement-independent part
(both families of fixed points) is built once per
ground-state run and cached (`ic_build_cache`) rather than recomputed inside
every `vev`/`correlator` call the way `idmrg.py` does; and a two-point
correlator applies the operator string to the right fixed point one site at
a time (O(chi^3 d) per site) instead of composing transfer matrices (O(chi^6)
per site). Measured on a critical Heisenberg chain at `maxm=24`: a single
`r=3` correlator went from ~4.1s to ~0.01s. Above `ic_dense_eig_max_` (=64,
matching `idmrg.py`'s own `_DENSE_EIG_MAX`) the transfer-matrix
eigenproblems switch from a dense `zgeev` on the whole `chi^2 x chi^2`
matrix to a matrix-free restarted Arnoldi (`ic_arnoldi_dominant`), the C++
counterpart of `idmrg.py`'s own ARPACK branch. Net effect against
`itensor_version="python"` on that same chain: the growth loop is no faster
(v3 runs ~1.5-2x slower, being ITensor-object-bound, see the benchmark note
in `docs/development.md`), while the observables are 5-500x faster.

## A dimerized iDMRG fixed point is not an extraction bug

On the S=1/2 Heisenberg chain, iDMRG at finite `maxm` gives alternating
bonds (n_uc=2, maxm=16: -0.4719 and -0.4143 for 3<SzSz>), and on n_uc=1
`correlator("Sz",0,"Sz",1)` reads -0.4137 against e=-0.4431. The 2026-10-15
audit checked the obvious suspect, a missing `lambda^-1` in `_theta_cell`/
`idmrg_theta_cell`, and it is not there: the growing chain's own central
bond, read straight off each micro-step's theta, alternates -0.4721/-0.4140
step to step, the cell reproduces both values, AKLT (maxm=2) and
Majumdar-Ghosh (two-site cell) tile exactly on both backends, and on n_uc=2
the mean bond equals e to 4e-7 (truncation; unchanged from etol 1e-10 to
1e-13, 1e-8 at maxm=48). The alternation shrinks with maxm. So it is the
iDMRG fixed point, and on n_uc=1 the density itself alternates between
macro-iterations, which is why `converged` stays False there. The response
is a warning, not code: `infinitechain._measure_cell_asymmetry` compares
the Schmidt spectra of the two bonds of the n_uc=1 cell
(`idmrg.cell_bond_weights`/`Chain::idmrg_cell_bond_weights`, gauge
invariant) and `gs_energy`/`vev`/`correlator` warn above an L1 distance of
1e-2 (dimerized: 0.4 to 0.8; uniform: 1e-9 to 3e-4). Do NOT average the
two cell positions for n_uc=1: that reports a bond no bond has.
`tests/test_audit_2026_10_15_infinite.py`.

## The `"python"` iDMRG transfer chain

`idmrg.py`'s transfer chain is `_TransferChain` (2026-09 audit, finding
#20): the per-position site tensors rather than materialized chi^4 arrays,
so `_CorrelatorEnv`, `_canonicalize_periodic`, `imps_overlap`, the window
environment and three of `vumps.py`'s own fixed-point sites allocate no
chi^4 array at all (a materialized chain is still built by the dense
eigensolve below `_DENSE_EIG_MAX`, by the ARPACK fallback and by
`_dominant_eigenvalue_mixed`, all through `_compose_chain`). Measured on a
2-site Heisenberg cell at maxm=64, seeded so the growth trajectory is
identical: the tracemalloc peak of the first `vev` went 517.8 MB to 5.8 MB
and of the growth loop 519.0 MB to 10.4 MB, peak RSS 810.8 MB to 304.1 MB,
growth 23.92 s to 5.23 s, with every returned number unchanged to every
printed digit (both routes on the same state agree to 4.4e-16 in the fixed
points and 5.8e-17 in the observables). The class is deliberately not
list-like, so a leftover `Es[p]` raises instead of quietly materializing
again.

## Stored state and the grouped reader (audit_2026_12_13)

Every reader of an infinite chain asks `_ensure_ground_state`, which
solves again when the settings of the stored solve (`_solve_settings`:
the backend, gs_method, the Hamiltonian token and what that solver reads)
differ from the chain's; do NOT go back to a test on `_vumps_result is
None` alone, which served the state of maxm = 2 after maxm = 16. The
grouped VUMPS correlator of "python" walks the transfer of each cell with
two tensordots and never forms a (D, D, D, D) tensor (860 MB at D = 72
before), and `overlap` takes its spectral radius by Arnoldi above the
dense size (`tests/test_audit_2026_12_13_infinite.py`). The v3 one does the
same since 2026-12-23 (next section).

## No rank-4 tensor above the dense size (audit of 2026-12-23)

The energy sources, the environments and the grouped correlator of VUMPS
walk the site tensors on both backends (`_transfer_action`,
`vms_push_left`/`vms_push_right`). A (D, D, D, D) tensor is formed only
where the solve is dense, D <= 8 on `"python"` and D <= 16 on v3
(`vms_dense_solve_max_` = 256 = D^2), or as the fallback of an iterative
solve that did not converge. The cell of the v3 iDMRG is held as site
tensors too, and the closure of its window pushes the left cap one site at
a time, where the ket and bra bonds may differ. Do NOT build a transfer
matrix per operator
(`tests/test_audit_2026_12_23_infperf.py::test_vumps_above_the_dense_size_matches_the_exact_ising_chain`,
`::test_python_environments_match_the_dense_transfer_matrix`,
`::test_v3_idmrg_static_observables_match_free_fermions`,
`::test_v3_window_closure_matches_free_fermions`,
`tests/test_idmrg_window_v3.py`). In the noisy split of iDMRG both factors
are eigenvectors in the (ket, bra) order of theta, for a complex theta too
(`tests/test_audit_2026_12_23_infperf.py::test_noise_split_keeps_the_leading_states_of_both_density_matrices`,
`"python"` only).

## Fermionic excitations have two parity sectors (audit of 2026-12-23)

An excitation that changes the fermion parity carries the parity P of every
cell on its left, so the tensor to the left of B is P.AL and not AL. The
tangent space has therefore an even and an odd sector
(`idmrg_excitations.py`, "Fermionic chains"). Without the string the band
of a chain comes out at k + pi: the SSH chain gave 0.7 for a level of 1.3,
and the gap of the Kitaev chain was 4 for 2, on both backends, silently. Do
NOT drop the string of the odd sector
(`tests/test_audit_2026_12_23_infexc.py::test_ssh_levels_are_the_band_at_their_own_momentum`,
`::test_kitaev_topological_band_is_the_quasiparticle`).

- The parity of a bond state is read off the ground state, and the state
  is cut to the bond directions that its solver resolves BEFORE that
  reading (`_resolved_state`, `_SCHMIDT_FLOORS`), not only when the reading
  fails. At `maxm=3` on v3 a full band gave a spurious level of 2.0003 at
  k = 0 for 5 (`::test_bond_dimension_above_what_the_state_needs`). The cut is
  at 10 times the gauge error of the solve while this is below 1e-3, and never
  below that error; do NOT put it at the gauge error itself. A solve that
  did not converge left a spare direction at 1.3 times that error, and the level
  was 3.07 (`::test_spare_direction_of_a_solve_that_did_not_converge`).
- Where P.AL is another ground state and not a gauge transform of AL, the
  parity is broken (the topological phase in the spin language) and both
  spaces are kept in full.
- `spectral_weights` returns the branches of the parity sector of its
  operator, odd for C and even for N
  (`::test_ssh_spectral_weights_by_parity`).
- The action of H_eff goes site by site, and `_h_eff_action_reference` is
  the list of its three terms as written; keep it
  (`::test_fast_action_is_the_reference_action`).
- v3 runs the Python kernels on its own exported ground state
  (`environment_from_mixed_gauge`). The C++ functions `vumps_excitation_*`
  and `vumps_spectral_*` are not on the public route and have no string
  sector, so do NOT route a fermionic chain to them.
- The excitations and the iMPS algebra take the state of the sequential solver
  (`n_uc` > 2, or a coupling longer than the cell, for the algebra only) through
  `vumps.grouped_state`, which contracts the cell into one site. The isometry
  check of `idmrg._canonicalize_periodic` lets a deviation pass when its weight
  in the state is below 1e-8 (`weighted=True`), and makes the tensor isometric:
  unweighted it refused a converged state with a Schmidt value next to 1e-6. The
  cell extraction of iDMRG keeps the strict check, since its raw cell is better
  (`tests/test_idmrg_window_fermionic.py`,
  `tests/test_infinite_large_cell.py`).
- `kpm_finite` refuses a window that `mode.py` would send to ED
  (`::test_kpm_finite_refuses_a_window_that_dmrg_cannot_solve`).

## Terms on many sites and the window of any state (2026-12-26)

- A term is one pending channel per site that it passes, with the matrix of
  each of these sites in `mats_mid` (`idmrg._classify_terms`,
  `idmrg_classify_terms`): Id, F where the string is open, or the operator of
  the term. Its reach decides the solver, not the number of its operators
  (`test_holes_2026_12_26_infinite.py::test_cluster_ising_chain`,
  `::test_three_site_terms_in_real_time`).
- `td_dynamical_correlator` and `local_excitation_gap` of a VUMPS state run on
  `idmrg_window.MixedGaugeState`. Its cell is left-canonical, its frozen right
  block is right-canonical and the Schmidt matrix between them is diagonal. Do
  NOT build GR from the left tensors: the right block is then not orthonormal
  (`::test_window_of_a_vumps_state`).
- At T > 0 the window evolves with H on the chain minus its transpose on the
  copy. Do NOT drop the part of the copy: the purification is an eigenstate of
  the difference only, and with H alone the blocks outside the window would
  move (`::test_thermal_green_function`, `::test_thermal_spin_correlator`).

## The window of an iDMRG state (audit of 2026-12-23)

- **The string of a fermionic operator goes through the frozen left
  block.** With P_L the parity of that block, the perturbed branch evolves
  with P_L H P_L, which is H with the parity-odd MPO channels of the left
  environment negated (`_parity_conjugated_left_env`,
  `idmrg_window_parity_env` on v3). The vacuum branch keeps the plain
  environment. Do NOT stop the string at the edge of the window: the Green
  function was then off linearly in t, 3.4e-2 at t = 0.4, and it is 3e-8 at
  maxm 20 and a window of 6 now
  (`tests/test_audit_2026_12_23_window.py::test_the_sign_of_the_channels_is_the_parity_of_the_block`,
  `::test_kitaev_chain_window_matches_bogoliubov_de_gennes`).
- **The window is the state in the orthonormal bases of its two blocks.**
  Its last tensor carries Y, the square root of the right fixed point, and
  an overlap that ends at the edge closes with Y, never by a division. An
  XX window of 4 cells at t = 1.5 was 3.3e-3 off and is 3.8e-8 off now
  (`::test_small_window_stays_exact_at_long_times`,
  `::test_truncation_below_the_bond_dimension_cuts_schmidt_values`).
- The unit cell of iDMRG needs two iterations without noise in a row, on
  both backends, since a noisy split cuts its two bonds independently and they
  can differ in dimension; there is then no cell
  (`test_audit_2026_12_23_infinite14.py::test_window_of_a_polarized_chain_in_large_units`).
- The second level of a local block comes from `_lowest_two_eigenvalues`,
  never from P H P, whose zero mode is below a positive block energy
  (`::test_local_gap_of_a_wider_block_does_not_move_with_a_constant`), and
  iDMRG reports the last density it computed, also after two iterations
  (`::test_a_short_growth_reports_its_energy`).
- **The background of a connected correlator is read at the position in
  the tiled cell**, never modulo n_uc, on both backends. At n_uc=1 the cell
  of iDMRG has two sites, and in a Neel state they differ. The false peak
  at k = pi and zero frequency was 1.357 there. `vev` and `correlator` read
  the first site and warn when the two differ, and so does
  `td_dynamical_correlator`. The check also reads the local densities, since
  Sm and Sp have nearly equal averages on the two sites
  (`test_audit_2026_12_23_last13.py::test_a_pair_with_equal_averages_in_a_neel_state_warns`).
  Which site the centre of the window falls on still follows `n_window`
  (`tests/test_audit_2026_12_23_inf11.py::test_connected_window_correlator_of_a_neel_state`,
  `::test_a_neel_state_on_a_one_site_cell_warns`).

## The algebra of a VUMPS state (2026-12-23)

- **`apply_operator`, `overlap` and `summps` take the state cut to the bond
  directions that carry weight** (`vumps.resolved_state`, on both backends).
  A state solved at a bond dimension above its own, a product state at
  maxm=4 for example, has directions where AL is an arbitrary isometry. An
  expectation value does not see them, but the transfer matrix of O.AL
  does. The stored state keeps them. The cut is at 1e-7 of the largest
  Schmidt value, or at 10 times the gauge error up to 1e-4; the 1e-7 is
  reasoned and was not measured
  (`tests/test_audit_2026_12_23_inf12.py::test_apply_operator_to_a_product_state_at_a_larger_bond`,
  `::test_apply_operator_to_dimers_across_the_cells`).
- **The grouped VUMPS tensor is one unit cell**, so the leading eigenvalue
  of its transfer matrix is already the norm per cell. Only the cell of
  iDMRG takes the power n_uc/n_cell. With that power at n_uc=2, `eta` came
  out squared
  (`::test_norm_of_an_entangling_operator_on_a_two_site_cell`).
- **The average of an odd number of fermionic operators is zero**, and
  `vev` returns 0 without a contraction. A topological Kitaev chain gave
  |<C>| = 0.496, since VUMPS ends in one of its two parity-broken states.
  For the same reason `overlap` is the larger of the fidelities with and
  without the fermion parity on one of the states; two solves of one phase
  gave 0.23 for 1. Do NOT take the parity as a gauge choice of the solver
  (`tests/test_audit_2026_12_23_parity18.py::test_kitaev_chain_and_its_parity`).

## Open

On v3 the gauge steps of `apply_operator` and `summps`
(`vx_canonicalize_n1`, `vumps_complete_mixed_gauge`) and the C++ excitation
functions still form rank-4 tensors: a memory limit, not a wrong number.
The sign of the odd channels of the window of an iDMRG state on v3 is tested
only through the Green function. The C++ window of an iDMRG state on v3 evolves
its vacuum branch to the end, which doubles the cost. By reading only, with no run that shows it:
a state whose spare bond directions repeat the physical one has no small
Schmidt value, so `resolved_state` would cut nothing there and
`apply_operator` would raise.

`pyitensor/idmrg_excitations.py::_deflated_lanczos_run`'s `max(1,|lam|)`
reference is still absolute (2026-09-25b, left open). `"python"`'s Lanczos
at small units was fixed for VUMPS in that pass. `_grow_initial_state` on
`itensor_version=3` still noise-pads where `"python"` subspace-expands.

- iDMRG in an ordered phase ends in a superposition of the ordered states. Its
  transfer matrix has one leading eigenvalue per state, equal to rounding, and an
  eigensolver returns an arbitrary vector of that space or raises. The fixed
  points come from products of the transfer matrix with the Schmidt weights of
  the cell (`idmrg._guided_fixed_point`, `Chain::ic_guided_fixed_point`), and the
  eigensolver decides only where the leading eigenvalue is single. Do NOT go back
  to the eigensolver alone, and do NOT start the products from a random vector
  (`test_holes_2026_12_27_infinite.py::test_ordered_ising_chain_under_idmrg`).
- `summps` of two states of one norm is block diagonal (`branches.join`). Every
  ordered state gets the norm 1 per period first: with norms that differ by the
  error of a solve, a reader over many periods keeps one of them only. Do NOT
  canonicalize the sum with an eigensolver
  (`::test_superposition_of_ordered_states`).
- A state is split into its ordered states by a random Hermitian matrix of the
  commutant of its tensors (`branches.split`), never by a threshold on the
  Schmidt values.
- **A static reader goes over the period of the state (`_state_period`,
  `_ordered_states`), never over the cell.** A one-site cell holds a Neel state,
  and VUMPS gives the superposition of both there, with transfer eigenvalues 1
  and -1. Its C can hold one of them only, so the weights come from the cycle
  (`branches.closed_cycle`). Do NOT read C C^dagger there
  (`test_audit_2026_12_27_inf.py::test_superposition_of_translates`,
  `::test_neel_state_on_the_one_site_cell_of_idmrg`).
  The state of a non-Hermitian H can differ on every block of its solve, so its
  period is all of them (`_solve_non_hermitian`): with the period of the cell a
  coupling to the second neighbor gave the energy -2.79 for -3.13
  (`::test_non_hermitian_chain_with_a_far_coupling`).
- `idmrg._dominant_fixed_point` asks for more eigenvalues until the positive one is
  among those of largest modulus. A state of period three has three, and two
  of them gave a matrix that is no density matrix
  (`::test_superposition_of_translates`).
- `apply_operator` on a superposition acts on each ordered state by itself, and
  only those of the largest norm per cell stay (`_apply_to_parts`)
  (`::test_operator_on_a_superposition`).
  An operator can also leave several states out of one (Sz^2 on AKLT), with
  norms that are equal up to the error of the solve, and a single fixed point
  then takes one of them at random. `branches.canonical_sum` keeps them all
  (`test_holes_2026_12_28_infinite.py::test_projected_aklt_chain_is_a_neel_state`).
- The chain of `summps` or `apply_operator` keeps its parts (`_derived_chain`,
  `_branches["tensors"]`), and they are one state only above an overlap of
  1 - 1e-12 per cell (`SAME_IN_A_SUM`), or above what the gauge mismatch of the
  two solves leaves (`::test_sum_of_two_loose_solves_is_one_state`). Do NOT find
  them again in the joined
  tensors, nor use `SAME` there: averages differ by the square root of the
  overlap (`::test_sum_of_two_close_states`).
- VUMPS that does not converge on a cell shorter than the period solves the
  longer cell (`_solve_over_the_period`): the cells of the cycle where the state
  shows one, else two. On a one-site cell the orders of period 3 and 4 that were
  tried show none, so they keep the warning. It replaces the state only when its energy is not
  higher and when the translation by one cell gives another state there, also
  when the fermion parity exchanges the two
  (`test_infinite_readers.py::test_superconductor_that_needs_two_cells`).
  The excitations and the window go to
  `_period_twin`, never to the superposition
  (`::test_order_with_a_period_of_two_cells`). A longer cell never tries a
  longer one (`_is_twin`): a metal converges on none, and the cells doubled up
  to 256 sites (`::test_longer_cell_is_tried_only_once`).
  A reader that solves the longer cell (`_ordered_twin`, where VUMPS converged on
  the superposition) keeps it in `_period_twin` only, and never replaces the
  stored state (`::test_excitations_leave_the_ground_state_as_it_is`).
- The density matrix of fermions has no elements between the two parities, and the
  MPS of a topological superconductor has them: `itebd.even_part` in every
  reader of a density matrix
  (`::test_density_matrix_of_a_topological_superconductor`).
- The default `dt` of the window follows the lines of B|GS>, read from H on a block of
  sites between the environments of the state (`idmrg_window.energy_reach`), on
  every route. Do NOT fix it at 0.1, which folded the lines above 30, and do NOT bound
  it by the coefficients of H, which count a field on another site
  (`test_audit_2026_12_30_infinite.py::test_narrow_band_at_a_high_energy`, where only
  the reach asks for a short step, `::test_the_spectrum_does_not_depend_on_the_units`).
- A reader that goes over the cell with one name reads each site through
  `sites/quantities.py`, which knows the other names of a quantity ("Ntot" for "N",
  S+ and S- for "Sx"). Do NOT take a site without that name as zero, and do NOT add
  the names to the site types, which v3 does not have
  (`test_audit_2026_12_30_infinite.py::test_number_of_particles_on_spinless_and_spinful_sites`,
  `::test_spin_of_an_electron_next_to_a_spin`).
- The warning of the window reads the damped signal at its edges
  (`idmrg_window.cone_errors`), not a velocity: a fixed window with a smaller
  `delta` was 0.29 of the peak off without a warning
  (`::test_window_smaller_than_the_light_cone_warns`).
- At T = 0 the string of a pure state of definite parity is a gauge
  transformation, so `itebd.correlation_radius` takes the radius of the transfer
  with the string only where it is below 1 (a state that breaks the parity). The
  state of a non-Hermitian H has no ancilla and goes the same way
  (`::test_correlation_length_of_non_hermitian_fermions`).
- `idmrg._lowest_two_eigenvalues` solves an operator in small units in units of
  its own spectral spread, since its shift and the stops of the Lanczos hold
  absolute numbers of order one
  (`test_audit_2026_12_25_infinite.py::test_local_gap_scales_with_the_hamiltonian`).
- A gate that is not unitary (imaginary time, a non-Hermitian h) spoils the
  canonical form, so `itebd.State.canonicalize` runs after every step of the
  splitting; leave out neither the call nor the two fixed points
  (`test_holes_2026_12_25_infnh.py::test_non_hermitian_quench`).
- A truncated thermal state warns each time it is read, not only when it is
  built, and `converged` of a quench at T>0 counts its truncation
  (`_itebd_thermal`).
- The fixed points of the thermal state (`pyitensor/itebd.py::_fixed_point`)
  come from products of the transfer matrix with the guess, at every D, and
  from an eigensolver only when 100 products do not settle. Do NOT call the
  eigensolver first: a chain that orders at T = 0 has two leading eigenvalues
  that are equal to rounding at low T, and any mixture of the two gave <Sx> =
  0.5 for 0
  (`test_audit_2026_12_25_infinite.py::test_no_order_at_finite_temperature`).
  For the same reason the window takes the fixed points that a state in mixed
  gauge names (`MixedGaugeState.fixed_points`, `idmrg._known_fixed_point`)
  (`test_holes_2026_12_26_infinite.py::test_window_of_a_chain_that_orders_at_zero_temperature`).
- The correlation length at T > 0 has two sectors on a fermionic chain: even
  matrices without a string, and odd ones with F on the physical sites only
  (`itebd.correlation_radius`). Do NOT read it off the whole spectrum, as at
  T = 0: there the string is a gauge transformation, at T > 0 it is not. Its
  state is cut at 1e-4 of `cutoff`: at a hundredth of it xi of free fermions was
  up to 0.3 per cent off at T = 3 and 3 per cent at T = 30, against 0.03 and 0.5
  (`::test_thermal_correlation_length`). The leading eigenvector is projected out
  at every bond and not once per period, and an action of small norm is
  rescaled before the eigensolver: at high T the second eigenvalue of a long
  period is below the rounding of the first, and xi came out as 0
  (`::test_correlation_length_at_high_temperature`).
- Where the eigensolver of `_fixed_point` finds two eigenvalues closer than
  `UNRESOLVED_GAP`, the thermal state warns (`State.gap`). Do NOT replace the
  warning by a rule that keeps the products: it removes the false order without
  a field, and it loses the true polarization in a small one (6e-6 for 3.4e-3)
  (`::test_order_parameter_at_low_temperature`).
  Below `ROUNDING_GAP` the two vectors cannot be told apart by any solver, and there
  the products are kept, which have the symmetry of H
  (`test_holes_2026_12_27_infinite.py::test_order_far_below_the_gap`).
- `itebd.State.canonicalize` takes the factor of each tensor from the traces of
  the fixed point, never from the norm of the tensor: on a bond with directions of
  no weight the norm counts them, and every average came out twice too large. For
  the same reason `branches.cut` also cuts the bonds inside the period
  (`::test_superposition_of_ordered_states`).
- A non-Hermitian H is solved by imaginary time (`itebd.lowest_state`), under both
  `gs_method`s. Do NOT send it to VUMPS or iDMRG, whose local solves assume a
  Hermitian operator and return a real energy
  (`::test_non_hermitian_ising_chain`).
- The vacuum branch of the window of the Python kernels stops after two steps when
  they show that its amplitude is a power of that of one step within `VACUUM_TOL`
  until the last time (`idmrg_window.dynamical_correlator_td`). Do NOT drop the two
  steps: a state cut by `maxm` fails this test and needs the branch.
- The sum over distances of `itebd.structure_factor` ends at the error of the solved
  state too (`SUM_FLOOR`). A VUMPS state left a correlator of 1e-12 that never
  decays, and the sum ran over 1e5 sites
  (`::test_structure_factor_and_density_matrix`).
- A coupling that needs blocks of more than `NEAR_BLOCK_DIM` states goes by swaps
  of small blocks (`Couplings._swap_steps`). The fermionic sign is in the swap,
  so the string of the term between its two blocks is left out there. Do NOT
  put it back. While a block is away from its place the bonds carry more
  entanglement, so at one `maxm` this route truncates more than larger blocks do
  (`::test_long_hoppings_at_finite_temperature_and_in_time`).
- The blocks of `itebd.py` are the smallest ones that hold every coupling on two
  neighboring blocks (`itebd.blocks_fit`), and a period is any even number of
  them. Do NOT group whole cells: a gate costs the third power of the block
  dimension (`::test_thermal_state_and_quench_of_a_large_cell`). Do NOT take the
  reach of the coupling either: a coupling 0-7 in a cell of 4 fits on blocks of
  4 sites, and was refused with 7
  (`::test_a_long_coupling_from_one_site_of_the_cell`).
- Two blocks after a gate stay as three factors (`itebd._TwoBlocks`). Their
  product has the fourth power of the block dimension in entries, so do NOT
  form it for a block of several sites. It is cut with a sampled range (`itebd._leading_svd`),
  and the weight that the sample misses counts as discarded
  (`::test_thermal_average_with_a_long_coupling`).
- When every start of the last rung of `"python"` failed, up to
  `vumps._RESCUE_STARTS` random ones follow. The warm start has directions of
  zero weight when `maxm` is above the bond dimension of the state, and with
  `vumps_nrestarts=1` it was the only one
  (`test_holes_2026_12_26_infinite.py::test_one_start_at_a_bond_dimension_above_that_of_the_state`).
