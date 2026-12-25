---
paths:
  - "src/dmrgpy/mpsalgebra.py"
  - "src/dmrgpy/pyitensor/sketch.py"
  - "src/dmrgpy/mpscpp3/sketch.h"
  - "tests/test_sketched_sum.py"
  - "src/dmrgpy/mpsalgebratk/**"
  - "src/dmrgpy/pyitensor/mpsalgebra.py"
  - "src/dmrgpy/algebra/inverse.py"
  - "src/dmrgpy/algebra/krylov.py"
  - "src/dmrgpy/mpsjulialive/bicgstab.jl"
  - "src/dmrgpy/mpsjulialive/mpsalgebra.jl"
  - "tests/test_bicgstab*.py"
  - "tests/test_audit_2026_11_21_exact-arith.py"
  - "src/dmrgpy/mpssum.py"
  - "src/dmrgpy/multioperatortk/staticoperator.py"
  - "src/dmrgpy/randommps.py"
  - "tests/test_mpssum.py"
  - "tests/test_audit_2026_12_06_mpssum.py"
  - "tests/test_audit_2026_12_23_evolve.py"
  - "tests/test_audit_2026_12_23_hunt5b.py"
  - "tests/test_audit_2026_12_23_cpp10.py"
  - "tests/test_audit_2026_12_23_edge10.py"
  - "tests/test_audit_2026_12_23_task12.py"
  - "tests/test_audit_2026_12_23_sectors14.py"
---

# MPS algebra: the linear solves

These are durable rules the hole hunts left, with the mechanism and the
numbers, each first in one line and then in full. Each rule names the test
that pins it. Do not undo one without reading its finding in
`docs/audit_*.md` first. The file loads when `mpsalgebra.py` or a file under
`mpsalgebratk/` is read or edited.

## The rules in one line

Each durable rule of the hole hunts in one line, with the test that
pins it. The rules in full, with the mechanism and the numbers, are
below.

- A BiCGSTAB solve checks its answer (`mpsalgebra.check_bicgstab`): it
  warns above 10 delta and raises above 1. Do NOT loosen it to quiet a
  test, and do NOT make `sum_mps_weighted(method="exact")` the default
  (`test_bicgstab_residual_check.py`, `test_audit_2026_11_21_exact-arith.py`).
- The fallback of MPSSum forms the exact sum with maxm lifted to the sum
  of the bond dimensions and cutoff 0, its rounding estimate is 8 eps
  sqrt(L), and `contract(method=)` has one vocabulary on every backend
  (`test_audit_2026_12_06_mpssum.py`).
- MPS arithmetic sends the chain's truncation at the point of use
  (`mpsalgebra.push_sweep_params`), and a route with its own bond
  dimension sets `truncation_override`; v3's session default is 64
  (`test_audit_2026_12_10_kpm_session.py`).
- Sums of MPO-MPS products on `"python"` and v3 are truncated by a random
  sketch where it is faster (`compress_method="auto"`), sent to the session
  by the setter; in a sector `"python"` projects the result on the sector
  (`Chain._sketched_sum`) and v3 sketches the states inside the charge blocks
  (`mpscpp3/qnsketch.h`), its MPO products and subspace expansion not; do
  NOT drop its last sweep (`test_sketched_sum.py`, `test_sketch_sector.py`).
  A state without sector labels is measured first (`Chain._sector_of`): do NOT
  take it to be in the sector of the chain, a sum over two sectors lost one
  of them silently up to 1e-2 of the weight
  (`test_audit_2026_12_24_readers.py::test_sum_of_states_of_two_sectors`).
- `exponential()` of an MPS with an imaginary exponent, and `evolve_WF`, on
  `"python"` and v3 sum the Chebyshev expansion, whose vectors are truncated
  by the size of their coefficients. Do NOT take it for a real exponent: one
  that grows amplifies these truncations, 1e-3 off on 8 sites
  (`test_sketch_sector.py::test_exponential_matches_the_dense_one`).
- `exponential()` with a real exponent, with a given `nt` or `nt0`, and on v2,
  takes a few steps of a
  factorized polynomial of order 8, their number from the bandwidth of H,
  and a given number that is too small warns and is raised; do NOT go back
  to many second-order steps, whose MPO loses the weak bonds of H
  (`test_audit_2026_12_23_evolve.py::test_exponential_keeps_a_weak_bond`,
  `::test_exponential_at_a_loose_cutoff`, `::test_too_few_steps_are_raised`).
  The check of a given number bounds H with the norms of the local operators
  (`mpsalgebra._terms_bound`); do NOT use the sum of the coefficients, which
  is too small for large spins and bosons: 0.43 off at nt0=6 on four spins
  5/2, silent
  (`test_audit_2026_12_23_hunt5b.py::test_exponential_with_few_steps_on_large_spins`).
- `exponential()` of an operator that is neither Hermitian nor anti-Hermitian
  takes the number of steps from the bands of its two Hermitian parts
  (`mpsalgebra.general_band`), which bound its norm. Do NOT take it from the
  levels: they do not bound a non-normal operator
  (`test_exponential_general.py`).
- The sum of two operators, A + B of `toMPO`, is an exact direct sum
  compressed once by SVD, on `"python"`, v3 (`Chain::sum_mpo`) and
  `julia_live`; do NOT take a density-matrix sum
  (`add(alg="densitymatrix")`, ITensor's `sum()`), whose squared weights
  lose the difference of two close operators: 26% off on `julia_live` at a
  relative difference of 1e-6, and 7.5e-4 on v3, 3.1e-2 at 1e-7. A v3
  conserved sector does the same on QN indices (`sector_direct_sum`,
  `test_audit_2026_12_23_sectors14.py::test_difference_of_two_close_mpos_in_a_sector`).
  The shifted H of KPM and of the generalized solvers takes it too since
  2026-12-25; `sum()` stays in the conjugate gradient of v3
  (`test_audit_2026_12_23_cpp10.py::test_difference_of_two_close_mpos`,
  and `test_audit_2026_12_23_julia.py::test_difference_of_two_close_mpos`,
  full suite only). On v3 and `"python"` it is cut at the larger of `maxm`
  and `mpomaxm`; do NOT cut it at `maxm`, the bond dimension of the states.
  With that cut the step operator of `tevol_method="MPO"` was truncated, and
  the norm drifted by up to 6e-2 in the random cases that were run again,
  against at most 8e-4 now. v2 and `julia_live` still cut at `maxm`. No
  test pins this one.
- `applyinverse(c, wf)` with a number c is wf/c, exactly, and 0 raises
  ZeroDivisionError. It is tested on v3, `"python"` and ED, and not yet on
  `julia_live`
  (`test_audit_2026_12_23_task12.py::test_inverse_of_a_number`).
- `random_state(orthogonal=)` is orthogonal to the given states on ED and,
  up to the truncation at `maxm`, on the MPS backends (7e-4 on
  `"python"` and 8.5e-4 on v3 are left on 20 sites at `maxm=20`). The states can have any norm and need not be
  orthogonal to each other. One helper does it,
  `randommps.orthogonal_draw`. The caller's list is
  orthonormalized once there; `krylov.gram_smith_single` keeps assuming
  orthonormal states, so do NOT divide by their norms in that inner loop
  (`test_audit_2026_12_23_edge10.py::test_random_state_is_orthogonal_to_states_of_any_norm`,
  `::test_random_state_with_a_linearly_dependent_list`,
  `::test_no_random_state_is_orthogonal_to_the_whole_space`).

## The rules in full

- **A BiCGSTAB solve checks its answer.** After BiCGSTAB, `applyinverse`
  on DMRG measures ||Ax-b||/||b|| once with the maxm cap lifted
  (`mpsalgebra.check_bicgstab`), warns above 10 delta and raises above 1;
  before, v3 returned a vector 3e64 times the right-hand side on 10 sites
  at maxm=12, silently. Do NOT loosen it to quiet a test; the divergence
  of the recurrence itself is still open
  (`test_bicgstab_residual_check.py`). On `"python"`, v3 without a
  conserved sector and `julia_live` the check forms A x and A x - b with
  nothing truncated (`residual_norm`, `mps_residual_norm`); the default
  density-matrix routes overstate a converged residual next to a level up
  to 2e6 times. A sum whose coefficients cancel passes
  `sum_mps_weighted(method="exact")`, as `nhlevels._combine` does; do NOT
  make it the default, the ESR Krylov route sums hundreds of states
  (`test_audit_2026_11_21_exact-arith.py`). The recurrence itself applies
  and sums exactly, truncating once per step, on `"python"` and on v3
  without a sector (the author's pick for v3): next to a level it converges
  where the density-matrix routes stopped at 0.62, and where `maxm` limits
  the solve it costs 2 to 4 times more and diverges in the same cases, so
  the divergence is not from the route of the apply.

- **The fallback of MPSSum truncates nothing.** When the cancellation
  estimate of a norm or an expectation value is above `tol`, MPSSum forms
  the exact sum with maxm lifted to the sum of the bond dimensions of the
  states and the cutoff at 0 (`MPSBasis.exact_sum`), and restores the
  session after. Through `contract(method="exact")` at maxm it was 3e-2
  to 2e-1 off on 10 spins at maxm=8, against 1e-8 for the pair value it
  replaced. Do NOT go back to the contraction at maxm. The cost is about
  2 times that of the truncated sum at 3 to 6 states of bond 32 on 40
  sites (`test_audit_2026_12_06_mpssum.py`).
- **The rounding estimate of MPSSum is 8 eps sqrt(L).** The norm of a
  cancelling sum of exact sums (canonical MPS) rounds at up to 3.8
  sqrt(L) eps sum|c|^2|b|^2, measured from 8 to 100 sites on v3 and
  `"python"`; a constant 8 eps was 3.9 times too small at 100 sites. Do
  NOT drop the factor sqrt(L) (`test_audit_2026_12_06_mpssum.py`).
- **contract(method=) has one vocabulary.** None, `"exact"`,
  `"pairwise"` and `"densitymatrix"` on every backend; an unknown name is
  a `ValueError` everywhere and a known name a backend has no route for
  is `capabilities.REFUSAL` (`MPSBasis.contract_methods`).
- **MPS arithmetic sends the chain's truncation at the point of use.**
  The sessions keep the `maxm`, `cutoff` and `mpomaxm` they were last
  sent, and their MPS sum, StaticOperator*MPS, MPO sum and product and
  `exponential_apply` (not called from Python since 2026-12-23) truncate at
  those, and `random_mps()` draws its
  bond dimension from them. Every Python entry that reaches
  them calls `mpsalgebra.push_sweep_params` first, as `applyoperator`
  always did; before, a fresh v3 session truncated at 30 and a chain set
  from `maxm=8` back to 64 at 8 (<wf|H^2|wf> 7.2% and 72% off on v3, 50%
  on `"python"`, 12 sites). A route that needs another bond dimension for
  a while (`cvm._cvm_sweep_params` at `cvm_maxm`, the block Davidson
  product with the cap lifted, the exact residual of BiCGSTAB) uses
  `mpsalgebra.truncation_override`, which the push reads and which sends
  the chain's values again on exit. Do NOT set the session directly
  around MPS arithmetic: the next sum overrides it
  (`test_audit_2026_12_10_kpm_session.py`).
- **Sums of MPO-MPS products are truncated by a random sketch.** Since
  2026-12-17 `compress_method="auto"` takes it on `"python"` and v3 in KPM,
  NH-KPM, BiCGSTAB, and from the sizes `SKETCH_APPLY_BOND`,
  `SKETCH_SUM_STATES` and `SKETCH_PRODUCT_BOND` (25 on `"python"` since
  2026-12-24, 1 on v3 since 2026-12-18b) in one apply, one sum and one MPO product (`docs/development.md` 4.17). Three things not to undo.
  The last sweep, from 1.5 chi to chi, stays: without it a recursion keeps
  the error of the sketch at every step. The value goes to the session in
  the setter and wherever a session is built: pushed only at the entries of
  KPM and the inverse, `"deterministic"` was silently ignored by `H*wf`, the
  thermal steps and the subspace expansion. And in a sector the dense
  sketch is allowed only where every vector is projected afterwards
  (`"python"`), since it leaks up to 1e-3 of the weight per step; the block
  sketch of v3 keeps the charge exactly. Its result has the centre and the
  flux on the last site, so a sum with a state centred elsewhere goes through
  `sum_states`, never through ITensor's `sum()`, which fails there (`test_sketched_sum.py`,
  `test_sketch_sector.py`). The residual of a solve
  (`residual_norm`, the sweeps of `inverse_solver="sweep"`) is the norm of a
  sketch at `implicit.RESIDUAL_WEIGHT` = 1e-3 shared by the bonds; do NOT
  raise it to 1e-1 (29 to 54% low), and do NOT give it to every bond (4% low
  at 100 sites). In the sketched BiCGSTAB the solution x is summed exactly:
  sketched too, the residual at 100 sites was 6 times the old one, since the
  error of a sketch is in random directions, which A amplifies.
- **The exponential keeps the weak bonds.** A second-order step
  1 + z h + ... of a small z is compressed as an MPO against the identity,
  so a bond whose z J is below the cutoff is cut. On a chain with one weak
  link of J' = 0.005 nothing crossed the link, where the exact transfer is
  1.695e-5, and a uniform chain at `cutoff=1e-8` did not move at all,
  silently. With few steps, |z (E-e)| at most 1/2 each, the terms are not
  small. `julia_live` still takes the second-order steps
  (`test_audit_2026_12_23_evolve.py`).
