# Audit, 2026-12-30: three lenses, and the first full suite since 2026-12-18

Commit 49ddf4ef. The full suite without `julia_live` ran on it: 6586 tests passed and 10 failed. Three agents then compared random models and calls with ED, free fermions and exact limits, on v3, `"python"` and ED. A second agent tried to refute each finding with a script and a reference of its own, and repaired what stood. The scripts of the night are not kept. Each finding quotes what they measured.

## Spectra

### 1. `kpm_extrapolate=True` with the hodc kernel gives lines twice as wide as asked, with no warning

severity **medium**, silent, CONFIRMED

**Status**: FIXED (a0eb6ebc), NUMBERS CHANGE. `test_audit_2026_12_30_spectra.py::test_extrapolated_moments_keep_the_width_of_the_line`.

**Where**: `kpmdmrg.dynamical_correlator_moments`, `kpmsector.charged_moments`, `edtk/dynamics.py`, `edtk/thermaldynamics.py`

**Measured**: free fermions on 7 sites, delta 0.12: peak 0.426 for an exact 0.776, 45 percent off, and within 2 percent of the curve of 2 delta. After: 0.761 to 0.764. The hodc kernel is the default of `get_spectral_function` at T > 0 and with `manifold=True`.

**Mechanism**: the call multiplies delta by `kpm_extrapolate_factor` for the number of moments, and the same widened number went on as the width of the kernel.

### 2. ED in a sector loses the part of a pair that keeps the charge, such as the Sz of Sx + Sz

severity **medium**, silent, CONFIRMED

**Status**: FIXED (c9c6c1c6), NUMBERS CHANGE. `test_audit_2026_12_30_spectra.py`, the tests of an operator with a neutral part.

**Where**: `kpmsector._ed_block`, read by `get_dynamical_correlator_moments` and by `submode="EX"` of a non-Hermitian chain

**Measured**: mu_0 of (Sx+Sz, Sx+Sz) 0.0749 for 0.1297 on spins 1/2 and 1. EX with a loss 0.24 to 1.5 of the peak off. After: 3e-15 and 1e-13.

**Mechanism**: the block was built by the routine that returns only the entries that leave the sector.

### 3. `get_spinflip` and `get_orbital_cotunneling` at T > 0 subtract the average of the ground state

severity **medium**, silent, CONFIRMED (found by the second agent of finding 1, checked by the lead)

**Status**: FIXED (9e0d9e2a), NUMBERS CHANGE. `test_audit_2026_12_30_spectra.py::test_spin_flip_at_finite_temperature_has_no_elastic_line`.

**Where**: `atomtk/iets.py::elastic_average`

**Measured**: a Hubbard dimer in a field at T = 0.3: S^z is 0.262 in the thermal state and 0.5 was subtracted, so an elastic line of 0.33 of the peak was left with CVM and 0.51 with KPM. `submode="ED"` was right.

### 4. Small holes of the dispatch

severity **low**

**Status**: FIXED (b1aac201), no curve changes. `dex=` at T > 0 was ignored on DMRG. `info=True` of a spectral function was computed and dropped. A list of pairs without `es=` failed in a sector when two pairs took methods with different grids. `manifold=True` measures the energy from mu = 0 of H, which the docstring says now.

## Infinite chains

### 5. The spectra of an infinite chain step with dt = 0.1 in any units

severity **high**, silent in part, CONFIRMED

**Status**: FIXED (4e435e35, efd13ddf), NUMBERS CHANGE. `test_audit_2026_12_30_infinite.py`.

**Where**: `infinitechain.py`, `td_dynamical_correlator` and `get_spectral_function`

**Measured**: one electron on an empty chain, levels near 40: the whole peak off, now 0.003. An Ising chain in units of 12: 0.37, now 0.0016. In units of order 1 the curve is the same to 5e-15. The warnings that came named the window, never `dt`.

**Mechanism**: a line above pi/dt folds, and the sum over the times is zero beyond that frequency. The sibling of finding 95 of `docs/audit_2026_12_23_hole_hunt.md` on finite chains.

### 6. A site that has a quantity under another name counts as zero in a cell of mixed sites

severity **medium**, silent, CONFIRMED

**Status**: FIXED (51ae8504), NUMBERS CHANGE. `test_audit_2026_12_30_infinite.py`.

**Where**: `infinitechain.py::_sites_with`, read by `get_structure_factor`, `get_string_correlator`, `get_counting_statistics` and `td_dynamical_correlator`

**Measured**: S(q) of "Sx" of an electron and a spin in a singlet was 1/4 at every q, for 0, 0.0758 and 0.5. "N" of a spinless and a spinful site left out the spinful one.

## Time evolution

### 7. A point in the middle of an imaginary-time run is 0.78 off, with no warning

severity **high**, silent, CONFIRMED (left open on 2026-12-28)

**Status**: FIXED (18aa309e), NUMBERS CHANGE. `test_audit_2026_12_30_time.py`. A start without the ground state is warned and not cured.

**Where**: `imaginarytime.py::_GroundShift`

**Measured**: 8 spins with an amplitude of 0.01 on the ground state, tau = 32: 0.78 off at tau = 5, now 1.6e-5. 40 spins: 1.7, now 2.4e-3. The end of the run was right.

**Mechanism**: the shift goes to E0 once the energy moves, and the next long step is taken while dtau (<H>-E0) is still 5 to 9, where the rational factor is not the exponential. Such a step is split now.

### 8. A given `shift` far below E0 gives a wrong state in imaginary time

severity **medium**, silent, CONFIRMED (found by a failure of the full suite)

**Status**: WARNED (ba73609a). `test_imaginary_time_implicit.py::test_state_and_running_shift`.

**Measured**: 8 spins, tau = 30, cutoff 1e-8, 2 below E0: the energy 4.6 too high. The warning came in 8 of 8 wrong runs and in 0 of 24 right ones.

### 9. The truncation error of a start given by the caller grows under a loss

severity **medium**, silent, CONFIRMED (left open on 2026-12-28)

**Status**: FIXED (f848c3fe, c03d9115), NUMBERS CHANGE. `test_audit_2026_12_30_time.py`.

**Measured**: 4 bosons at g = 2 from `get_gs()`: 0.12 off with `converged: True`, now 7.6e-7.

### 10. `"python"` in a sector, with a loss that vanishes in it, leaves the sector

severity **high**, silent, CONFIRMED

**Status**: FIXED (c03d9115), NUMBERS CHANGE. `test_audit_2026_12_30_time.py`.

**Measured**: a loss -3i S^z at S^z = 0: 0.44 off, `submode="TD"` 3 percent off, `"TDZ"` divergent. Now 5e-11. v3 was right.

**Mechanism**: the states are dense there. The rounding outside of the sector grows with the loss, and the test of a Hermitian H looks inside the sector only.

### 11. `TDVP_GSE` on `julia_live` from a product state

severity **medium**, silent but for `info=True`, CONFIRMED (left open on 2026-12-28)

**Status**: FIXED (c5afe58c), NUMBERS CHANGE. `test_audit_2026_12_30_julia.py`.

**Measured**: three Hubbard sites, 1.6e-2 off, now 8e-14.

## Ground states and levels

### 12. `get_excited` under a large penalty in large units skips a level

severity **high**, silent, CONFIRMED

**Status**: FIXED (05f5c311), NUMBERS CHANGE. `test_audit_2026_12_30_core.py`.

**Where**: `algebra/krylov.py::rediagonalize`

**Measured**: 8 spins in units of 1e3 with a penalty of 5e6: the fourth level wrong in 8 of 12 runs. 8 free fermions in units of 1e4: 0.79 off in 6 of 6 runs on v3. After: 0 of 12, below 6e-8.

**Mechanism**: the rounding of the penalty made the small matrix look non-Hermitian, and the general solver returns the levels in no order. H is known to be Hermitian there, so the Hermitian solver is always taken.

### 13. `dmrg_method="CBE"` never says that the bond dimension is too small

severity **medium**, silent, CONFIRMED

**Status**: FIXED (7e63d9f6), warnings only. `test_audit_2026_12_30_core.py`. Open on `julia_live`. A solve stuck at a loose cutoff is finding 19.

**Measured**: on hard models two-site DMRG warned in 24 of 25 solves and CBE in 0 of 25. Now every one of 31 solves with an error above 3e-6 of the scale is warned, and none of 63 below 1e-6 for its truncation.

### 14. After `set_gs()` of a state that is not an eigenstate, `get_excited` gives numbers that are not levels

severity **medium**, silent for one level, CONFIRMED

**Status**: FIXED (3efd43d9), NUMBERS CHANGE. `test_audit_2026_12_30_core.py`.

**Measured**: `get_excited(n=1)` gave -1.4112 for -2.5556. Now a copy of the chain is solved, with a warning, and the chain keeps its state.

### 15. A chain moved from v3 to `"python"` does not pickle before its next solve

severity **low**, loud, CONFIRMED

**Status**: FIXED (faad8b14). `test_audit_2026_12_30_core.py`.

## A fourth lens, over the areas that the others left out

### 16. A Gutzwiller projection that leaves nothing returns a state made of rounding on DMRG

severity **medium**, silent, CONFIRMED

**Status**: FIXED (6c4bef17). `test_audit_2026_12_30_hunt_d.py`.

**Where**: `gaussianmps.py::_gaussian_state_dmrg`

**Measured**: more electrons than orbitals, 32 of 32 calls on v3 and `"python"`, where ED raises. The test was for a norm of exactly zero, and 1e-40 to 3e-30 is left. The new bound is 1e-27. A half-filled open chain of 32 sites keeps 3e-7, so by extrapolation roughly 130 sites could come near the bound.

### 17. `Lindblad_Chain.get_spectrum` in a conserved sector can give a gap of zero

severity **medium**, warned with a wrong reason, CONFIRMED

**Status**: FIXED (6e4de467), NUMBERS CHANGE. `test_audit_2026_12_30_hunt_d.py`. Not run on `julia_live`.

**Where**: `lindblad.py`, `cliksession.py`, `pyitensor/chain.py`

**Measured**: gap 0.00000 for an exact 0.32873, in 1 of about 20 random chains on `"python"` and in none of 13 on v3.

**Mechanism**: every other sector has a steady state too, so weight that leaks into one does not decay. Each step is projected on the sector now.

Open from it: `get_fermionic_parity()` of a state that is not normalized is not divided by <wf|wf>.

## The leads of the night

### 18. The tails of a Lorentzian line are cut at the edge of the KPM window

severity **medium**, silent, CONFIRMED

**Status**: FIXED (a6ccff77), NUMBERS CHANGE. `test_audit_2026_12_30_leads.py`.

**Measured**: A(w) of superconducting chains against BdG, 1.3 to 13 percent of the peak before and 0.7 to 2.5 after, on v3, `"python"` and ED. What is left is the number of moments (`kpm_n_scale=2` gives 6e-4).

**Mechanism**: the hodc kernel was set to zero outside of the window, and its formula holds at every frequency.

### 19. A ground-state solve with a loose cutoff stops in a wrong state

severity **medium**, silent in about a third of the wrong runs, CONFIRMED

**Status**: FIXED (c6694d51), warnings only. `test_audit_2026_12_30_leads.py`. Not on `julia_live`.

**Measured**: spins coupled in far pairs with `cutoff=1e-5` end 0.3 to 1.1 too high. The variance of H separates them, at most 0.04 at a right end and 1.7 or more at a wrong one, with the limit at 0.3. No false alarm in 45 solves of usual models. The default cutoff is not affected.

### 20. Imaginary time from a small overlap is taken over by the truncation

severity **medium**, silent, CONFIRMED

**Status**: FIXED (fb98d8cb), NUMBERS CHANGE. `test_audit_2026_12_30_leads.py`. Not run on `julia_live`.

**Measured**: 7.3e-2 before and 1.3e-4 after on 9 spins, 1.1e-1 and 9.6e-5 on 16, for up to 1.7 times the time there and 2 to 3 times on 40 spins.

Open: on 40 spins there is no exact reference, and a run at `cutoff=1e-26` and `maxm=80` is 2.9 of a range of 38 away from the default one, with no warning. `kpm_extrapolate_factor=4` at T = 0.4 is 12.8 percent off with no warning, on ED too.

## The review of the merged fixes

An independent reader compared the merged branch with the commit before the night, on random
models. The fixes hold but for three points:

- `Sx2`, `Sy2` and `Sz2` raised in `td_dynamical_correlator` at T > 0 in a cell with a spin
  1/2, where the site is a purified one. FIXED (e19486d8), `test_audit_2026_12_30_infinite.py`.
- A start computed at `cutoff` 1e-6 or larger was taken as exact, so a loss gave averages up
  to 0.49 off with no warning (finding 9). FIXED (ee0ab18f), `test_audit_2026_12_30_time.py`.
- With a cutoff of 1e-10 to 1e-8 the estimate of finding 9 was 100 to 500 times too large.
  FIXED for a ground state (ee0ab18f); for an operator applied to one it can still warn on a
  right result at these cutoffs.

Open from it: a mixed infinite cell with a spin 3/2 refuses the squares of the spin (loud).
