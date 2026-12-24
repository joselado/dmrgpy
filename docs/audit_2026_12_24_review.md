# Review of the night of 2026-12-24

The night made the `"python"` backend faster, opened combinations that were
refused, and worked on the non-Hermitian routes and on the random sketch.
Three rounds of review followed on the same day: three comparisons of random
models with ED, and eight readers of the diff. Every finding below was reproduced by a script and fixed, if not
said otherwise. The suite was not run on these commits. The numbers that
changed are in `docs/numerical_changes.md`.

## Findings

Tests without a file name are in `tests/test_audit_2026_12_24_readers.py`.

1. **A sum of states of two sectors, by the sketch.** The part outside the
   sector of the first state was dropped, silently up to 1e-2 of the weight.
   **Status**: fixed, `test_sum_of_states_of_two_sectors`.
2. **A returned state lost a small part**, when the evolution ran on charge
   blocks and only an observable was measured. **Status**: fixed,
   `test_returned_state_keeps_a_small_part`.
3. **A dropped part can grow under a non-Hermitian H.** **Status**: fixed with
   a bound of 1e-13, `test_uniform_loss_brings_out_a_small_part`.
4. **A ground state on v3 in a sector of N_f alone, with spins on the chain**,
   stopped 3.6e-4 above the level in 5 of 7 runs, with no warning.
   **Status**: fixed with a noise of at least 1e-5,
   `tests/test_mixed_nf_sector.py::test_both_backends_agree_at_a_larger_size`.
   The excited states take the same noise, without a test of their own.
5. **A `Spinon_Chain` at T>0 averaged over empty and double sites.** ED and
   DMRG agreed with each other, so only the spin chain showed it: -0.053 for
   -0.132 at T=0.5. **Status**: fixed,
   `tests/test_audit_2026_12_24_spinon_thermal.py`.
6. **The distribution of an operator that is a constant in the space** had an
   integral between 0 and 1.6 on DMRG. **Status**: fixed,
   `test_audit_2026_12_24_spinon_thermal.py::test_distribution_of_a_constant`.
7. **A positional `nex` was read as the temperature** by the spectral
   functions of an H that conserves no charge. **Status**: fixed,
   `test_positional_arguments_of_a_spectral_function`.
8. **`get_rdm(i=-1)` stopped the process on v3.** **Status**: fixed,
   `test_density_matrix_of_the_last_site`.
9. **`submode="EX"` in a sector**, for a pair that changes the charge, summed
   over the lowest states of every sector and was up to 0.33 off.
   **Status**: refused, with the name of the route that works.
10. **ED `get_distribution(T>0, scale=None)`** raised, since every eigenstate
    had its own axis. **Status**: fixed.
11. **A false warning on `"python"`** said that a part of a truncated state
    was outside its sector. **Status**: fixed.

12. **Two operators on one site, on `"python"` in a sector.** A term could be
    dropped from a correlator, silently, and pairs that leave the sector were
    accepted. Both came from a commit of the same night (59f0e567).
    **Status**: fixed (52574606, cc838bf7).
13. **Non-Hermitian levels were skipped or too high.** `get_excited_states`
    missed a level in 5 of 11 draws on 6 sites at `maxm=4`, and a real chain
    of 7 sites gave a level 0.02 too high with no warning. **Status**: fixed
    in the cases found (6ec1bc07, fc1c58aa), open for large hoppings, see
    below.
14. **The imaginary-time route failed once at an exceptional point**, when
    LAPACK did not converge on a small matrix. It did not come back in 1226
    solves, so the cause is not known. **Status**: such a matrix is solved
    again after a unitary rotation, and one with NaN is refused (c0156db7).
15. **A ground state that `maxm` truncates had no warning.** **Status**: it
    warns (63119f1d). In 281 solves 84 of the 87 that are more than 3e-6 of
    the scale of H off are flagged.

16. **`get_dos` had two line widths.** ED took the axis of its own band and
    DMRG the one of the whole space, and only ED kept a minimum width, so the
    peaks differed by up to a factor of 2 in height. **Status**: fixed, one
    axis on both,
    `test_density_of_states_has_one_width_on_every_route`.

A third round, on the additions of the afternoon, compared about 3000 more
values with ED, free fermions and rings. It found finding 16 and the infinite
chain below. Its coverage is thin for TD and TDZ, thermal Kondo spectra and
Lindblad chains of electrons, and it had no boson or parafermion.

## Left open

- At a local minimum of a small `maxm` the estimate of the error can be 30
  times too small.
- An infinite chain whose `maxm` cuts the state gives no warning: the
  transverse Ising chain at field 1.05 is 1.8e-3 off in energy at D=2, and a
  superconductor with a cell of 3 is 4.2e-3 off in density at D=8.
- Silent cases that remain in the random tests of the new certificates: one
  of 299 TASK curves (1.7e-2 of its peak), one of 117 `get_dos` curves
  (1.2e-2), and one of 10 Lindblad gaps (3e-2, a slower mode was missed).
- Non-Hermitian levels: with hoppings of 10 a level up to 0.03 too high can
  come back silently, and in a sector at `maxm=6` one of two draws still
  skipped a level, with a warning. One v3 test failed once in 22 rounds and
  was not identified.
- VUMPS on a cell of one or three sites of the Kitaev chain at D=8 stops at a
  mismatch of 1e-9.
- With `submode="EX"` the sum over states says how much weight it misses only
  through its warnings.
- `submode="CVMimag"` is 0.15 to 0.23 off on 4 sites. It warns that its
  analytic continuation is ill conditioned.
- Not covered by the review: ESR on DMRG, Green's functions at T>0 above 20
  states on DMRG, bosons with more than 4 levels in a sector, `julia_live`,
  v2, and the GPU.
