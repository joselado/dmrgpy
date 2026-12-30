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
