# Biorthogonal real-time evolution, plan and checks

Status: stage 1 (the independent scheme) implemented on 2026-12-09, on v3 and
`"python"`, with the checks below; stage 2 (the coupled scheme) not started.

## The question

After a quench with a non-Hermitian H, dmrgpy returns today the normalized
expectation value <psi(t)|O|psi(t)>/<psi(t)|psi(t)>, with
|psi(t)> = e^{-iHt}|psi0>. This is the no-jump trajectory of an open system,
the quantity of a postselected experiment. A second observable appears in
the biorthogonal formulation of non-Hermitian quantum mechanics, in the
dynamical quantum phase transitions of non-Hermitian chains and in the
Heisenberg picture of a non-Hermitian generator:

    O_LR(t) = <L(t)|O|R(t)> / <L(t)|R(t)>,
    |R(t)> = e^{-iHt}|psi0>,   |L(t)> = e^{-iH^dagger t}|psi0>.

Written out, the bra is <L(t)| = <psi0|e^{+iHt}, so the numerator is
<psi0|e^{iHt} O e^{-iHt}|psi0>, the Heisenberg-picture operator
O(t) = e^{iHt} O e^{-iHt} in the start state. For a Hermitian H the two
states are one, and O_LR(t) is the normalized expectation value.

## The method

We follow arXiv:2609.15099 (Javanmard and Kazemian), its independent
scheme: R is evolved by two-site TDVP under H with its own environments,
the ket L by two-site TDVP under H^dagger with its own environments, and
each two-site tensor is split by its own SVD. The paper uses this scheme
for its production runs. The coupled scheme, a cross-Gram solve with a
joint truncation of the two bond bases, is stage 2 and is not started.

Three points fix the implementation.

- The certificate is exact and free. Since <L(t)|R(t)> =
  <psi0|e^{iHt}e^{-iHt}|psi0> = <psi0|psi0>, the overlap is conserved by
  the exact evolution. Its drift
  eps(t) = |<L(t)|R(t)>/<psi0|psi0> - 1|
  is the error of the truncation. This is Eq. 18 of the paper, which uses
  it as a consistency check. It is blind to the time-step error: a step
  error acts as a changed H', and R under e^{-i dt H'} with L under
  e^{-i dt H'^dagger} conserves <L|R> exactly (measured in check 7). So
  the warning names `maxm` and `cutoff`, and dt is checked by halving it.
- The norms are physics. Under a non-Hermitian H the norm of R grows or
  decays, so the loop cannot restore the input norm as `evolve_and_measure`
  does. Each state is put to unit norm after every step, to avoid overflow,
  and the logarithm of each norm change is accumulated. The observable is a
  ratio and does not see the scale factors; the drift needs them.
- The left ket is evolved forward with e^{-i dt H^dagger}, with H^dagger
  built at the `MultiOperator` level (`get_dagger()`). This is not the
  convention of NH-DMRG, which sweeps the transposed left state; evolving
  conj(L) under H^T with the same dt would give e^{+iH^dagger t}.

A second number, beta(t) = |<L(t)|R(t)>| for unit-norm L and R, is the
global overlap ratio of the paper (its Eq. 14). It is not an error. It
decays when gain and loss pull the two states apart, and then a fixed
truncation error is amplified by roughly 1/beta in the ratio. The drift
eps is a consistency check of the truncation, not a bound on the error of
O_LR. On the 6-site non-normal XY chain (hoppings e^{+g} and e^{-g},
g=1.6 to 2.0, cutoff 1e-12, t=3) the error relative to max|O_LR| was 8 to
15 times eps while beta stayed above 1e-4, and up to 110 times eps once
beta fell below 1e-5 (g=2.0: 3e-4 against eps 2.7e-6, beta 1.7e-6). No
silent run of that scan was off by more than 3e-4 of max|O_LR|. Beyond it
the drift crossed 1e-3 and warned. A warning on eps/min(beta) fires on
runs that agree with the exact evolution, so the warning stays on eps
alone (2026-12-10 audit).

## Interface (the author's picks of 2026-12-09)

- A new chain method, `evolve_and_measure_biorthogonal(operator, wf, nt=1000,
  dt=1e-2, mode="DMRG", info=False)`, returning `(ts, values)`, and
  `(ts, values, info)` with `info=True`. `evolve_and_measure` is unchanged,
  and its default for a non-Hermitian H stays the normalized observable.
- It warns when eps exceeds 1e-3 at any time of the grid, naming `maxm`
  and `dt`.
- v3 and `"python"`; `julia_live` raises `NotImplementedError`, and so
  does v2, which is frozen.
- `mode="ED"` evolves both vectors exactly with `expm_multiply`.
- When H is proven Hermitian (`MultiOperator.is_hermitian()`, the
  canonical form), L is R and only one state is evolved.

## Validation ladder (empty slots are filled from the runs)

1. Hermitian H: equal to `evolve_and_measure` on the same state and grid.
   Result: 8 sites, dt=0.1, 15 steps, maxm=64: below 1e-8 on both
   backends (`test_hermitian_h_is_evolve_and_measure`).
2. t = 0: equal to <psi0|O|psi0>/<psi0|psi0>. Result: 1e-10 on both backends
   (`test_first_value_is_the_start_expectation`).
3. ED, 8 sites, maxm 2, 3, 4, 8, 16, two models: a Heisenberg chain with
   an imaginary field on one site, and the nearest-neighbor Ising chain in
   a complex transverse field. Error against the exact O_LR(t), and eps.
   Result (t up to 3, dt=0.1, the same on v3 and `"python"` to the
   digits shown):

       model        maxm   error    eps      min beta
       Heisenberg    2     6.7e-4   4.7e-4   0.33
       Heisenberg    3     5.0e-5   1.4e-5
       Heisenberg    4     3.2e-6   5.1e-7
       Heisenberg   8,16   1.2e-7   4e-9 to 1e-8
       Ising         2     4.7e-3   6.9e-3   0.18
       Ising         3     1.2e-3   3.1e-3
       Ising         4     1.3e-5   7.7e-6
       Ising        8,16   1.2e-6   1.7e-6

   So eps follows the error within a factor of 1.5 on the Ising chain and
   up to 6 on the Heisenberg chain at maxm=4. It is a consistency check,
   not a bound, as the paper says. At maxm=64 (exact bonds) the error is
   set by the SVD cutoff, summed over the steps: 9.4e-5, 1.6e-5 and 1.0e-6
   at cutoff 1e-8, 1e-10 and 1e-12 (the default) on the Ising chain, with
   eps 1.3e-4, 2.2e-5 and 6e-7. It grows when dt is halved (2.3e-6 at
   dt=0.05), as a per-step error does. The normalized route
   `evolve_and_measure` has the same error on the same chain, so it is the
   TDVP step and not the loop. `mode="ED"` agrees with the dense expm to
   1e-9 (`test_ed_route_matches_exact`).
4. ED sign check: the exact O_LR(t) differs from the normalized
   expectation value on a non-Hermitian H. Result: they differ by 2.5e-2
   (Heisenberg) and 0.39 (Ising) on the grids above, so a route that
   returned the normalized one fails the exact tests.
5. v3 against `"python"` at 20 sites. Result: Ising chain, maxm=32,
   dt=0.05, 20 steps: they agree to 3.3e-10, eps 1e-6 on both, 2.2 s on
   `"python"` and 1.2 s on v3 (`test_python_matches_v3_at_larger_size`).
6. The warning: a run at small maxm whose eps passes 1e-3 warns. Result: the Ising chain at maxm=2 warns
   (`test_drift_above_the_bound_warns`); the Heisenberg chain at maxm=2,
   error 6.7e-4, correctly does not.

7. The paper's model, Eq. (S23) of its supplement:
   H = J sum_{i<j} Z_i Z_j/|i-j|^alpha - h sum_i X_i - i k sum_i Z_i
   (Pauli), J=-1, h=0.5, alpha=6, quenched from |+>^L. The formula and the
   parameters were read in the paper; |+> as the X eigenstate, the open
   chain and the absence of a Kac factor are inferred. Biorthogonal <Z>
   and <X> at the middle site, dt=0.05, t up to 3
   (`docs/biorthogonal_tdvp/paper_benchmark.py`). The paper compares the
   DQPT rate with ED instead; its formula was not read, so it is not here.
   Result, the same on v3 and `"python"` to the digits shown:

       L   k     maxm   error Z   error X   eps      min beta
       10  0.05   8     4.7e-3    5.8e-3    1.7e-3   0.56   warns
       10  0.05  16     3.3e-6    3.8e-5    9.4e-6   0.56
       10  0.05  32     3.3e-6    3.8e-5    2.6e-7   0.56
       10  0.15   8     1.3e-2    2.8e-2    5.3e-2   0.010  warns
       10  0.15  16     7.1e-5    5.8e-5    6.6e-4   0.009
       10  0.15  32     2.6e-5    5.6e-5    2.3e-5   0.009
       20  0.05  16     v3 vs python 1.6e-9     2.6e-4   0.38
       20  0.05  32     v3 vs python 1.6e-9     6.9e-6   0.38
       20  0.15  16     v3 vs python 1.5e-8     1.3e-2   below 1e-3   warns
       20  0.15  32     v3 vs python 1.8e-8     2.2e-3   below 1e-3   warns

   At L=10 and maxm 16 and 32 the error does not change with maxm, and it
   is smallest against the full-range H (cutting the range at 5 gives
   4.3e-5, at 3 gives 5.2e-4), so it is not the MPO. It is the time step:
   3.8e-5 at dt=0.05 and 1.5e-5 at dt=0.025 on <X>, while eps stays at
   3e-7 to 5e-7. So eps is blind to the time-step error, as argued under
   "The method". At k=0.15 and L=20 the overlap beta falls below 1e-3, the
   gain and loss pull L and R apart, and the drift warns even at maxm=32.
   This is where the paper sees the cusp turn into a broad maximum. The
   paper reports 2 to 4e-5 against ED for the DQPT rate at L=10, the same
   order as our time-step error at dt=0.05, for another quantity.

Later, not in stage 1: the paper's long-range Ising DQPT shift (cusp from
t*|J| = 1.84 to 1.04 at k/|J| = 0.05, L = 20 to 32, chi = 16 to 32), and
the coupled scheme.

## What it does not contain

- No coupled cross-Gram solve, so the two bond bases are truncated
  independently, and beta_b, the smallest singular value of the bond cross
  matrix, is not computed.
- v3's `Chain::tdvp_step` normalized after every real dt, which deletes
  the norm change of a non-Hermitian H. It takes `normalize=` now (-1 the
  old rule and the default, 0 never, 1 always), and this method passes 0.
  Without it the drift on v3 read 1 - beta (0.44 on a 6-site chain) while
  the observable was right.
- The `"python"` step goes through `Chain.tdvp_step`, which decides the
  Hermiticity of the MPO at every step and keeps no environments between
  steps. This is a cost, not an error.
