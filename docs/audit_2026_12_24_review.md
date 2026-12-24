# Review of the night of 2026-12-24

The night made the `"python"` backend faster, opened combinations that were
refused, and worked on the non-Hermitian routes and on the random sketch.
Three rounds of review followed on the same day: two comparisons of random
models with ED (more than 500 and more than 1000 cases), and eight readers of
the diff. Every finding below was reproduced by a script and fixed, if not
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

## Left open

- A ground state that `maxm` truncates has several minima and no warning
  (`.claude/rules/audits.md`, "Truncated ground states").
- With `submode="EX"` the sum over states says how much weight it misses only
  through its warnings.
- `submode="CVMimag"` is 0.15 to 0.23 off on 4 sites. It warns that its
  analytic continuation is ill conditioned.
- Not covered by the review: ESR on DMRG, Green's functions at T>0 above 20
  states on DMRG, bosons with more than 4 levels in a sector, `julia_live`,
  v2, and the GPU.
