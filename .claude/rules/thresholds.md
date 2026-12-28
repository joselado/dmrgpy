---
paths:
  - "src/dmrgpy/multioperator.py"
  - "src/dmrgpy/multioperatortk/canonical.py"
  - "src/dmrgpy/nhdmrg.py"
  - "src/dmrgpy/nhlevels.py"
  - "src/dmrgpy/cvm.py"
  - "src/dmrgpy/rootndmrg.py"
  - "src/dmrgpy/kpmdmrg.py"
  - "src/dmrgpy/nrgmps.py"
  - "src/dmrgpy/excited.py"
  - "src/dmrgpy/algebra/**"
  - "src/dmrgpy/pyitensor/mpobuilder.py"
  - "src/dmrgpy/pyitensor/nhdmrg.py"
  - "src/dmrgpy/mpscpp2/mo_terms.h"
  - "src/dmrgpy/mpscpp3/mo_terms.h"
  - "src/dmrgpy/mpscpp2/chain_session.h"
  - "src/dmrgpy/mpscpp3/chain_session.h"
  - "tests/test_audit_2026_09_25_scale.py"
  - "tests/test_audit_2026_09_25b_cvm.py"
  - "tests/test_audit_2026_09_25b_nh.py"
  - "tests/test_audit_2026_09_25b_cpp.py"
  - "tests/test_audit_2026_09_25b_ednum.py"
  - "tests/test_audit_2026_09_25b_mpobuilder.py"
  - "tests/test_audit_2026_11_21_mpo_cutoff.py"
  - "tests/test_audit_2026_11_21_nrg.py"
  - "tests/test_excited_state_variance.py"
  - "tests/test_excited_variance_bound.py"
  - "tests/test_audit_2026_12_23_ed.py"
  - "tests/test_audit_2026_12_23_scaling.py"
  - "tests/test_audit_2026_12_23_certs11.py"
  - "tests/test_audit_2026_12_23_sector12.py"
---

# Thresholds are relative to a scale of the problem

These are durable rules the hole hunts left, with the mechanism and the
numbers, each first in one line and then in full. Each rule names the test
that pins it. Do not undo one without reading its finding in
`docs/audit_*.md` first. The file loads when a file that holds one of these
thresholds is read or edited.

## The rules in one line

Each durable rule of the hole hunts in one line, with the test that
pins it. The rules in full, with the mechanism and the numbers, are
below.

- Every threshold is relative to a scale of the problem it acts on. An
  operator whose largest coefficient is below 1 is brought into [1,2) by a
  power of two and is left byte-identical at 1 or more; do NOT also scale
  inside `Chain::nhdmrg` (`test_audit_2026_09_25_scale.py`,
  `test_audit_2026_09_25b_{cvm,nh,cpp,ednum,mpobuilder}.py`). The fit of
  effective couplings and the product-state bound of a sector follow it too
  (`.claude/rules/session.md`,
  `test_audit_2026_12_23_certs11.py::test_effective_couplings_scale_with_the_hamiltonian`,
  `test_audit_2026_12_23_sector12.py::test_a_solve_that_starts_in_a_wrong_block_reaches_ed`).
- The excited-state check floors its reference variance at 1e-12 S^2, S
  from `groundstate.energy_scale`, factor 100, and every state, the ground
  state included, also warns above 1e-10 S^2 naming maxm and nsweeps; do
  NOT go back to an absolute floor, and do NOT raise the bound to quiet the
  default maxm=30 (`test_excited_state_variance.py`,
  `test_excited_variance_bound.py`).
- A weak term is covered by a cutoff of the MPO build that is one per
  bond; do NOT edit the vendored svdMPO for this
  (`test_audit_2026_11_21_mpo_cutoff.py`).
- The ED device Lanczos stops at eps times the spectral extent of its
  tridiagonal matrix, and the v3 excited-state variance and the
  `"python"` Davidson stop leave out the constant of H; do NOT read a
  scale that carries the constant (`test_audit_2026_12_10_low.py`).
- ARPACK never gets a matrix with a level at zero (`algebra._off_zero`,
  `algebra.hermitian_edge`), and the deflated levels of ED are parked above
  a bound of the spectrum; do NOT call `eigsh` on H itself for an edge
  (`test_audit_2026_12_23_ed.py::test_a_level_at_zero_is_not_lost_by_the_sparse_searches`,
  `::test_levels_above_a_large_gap`).

- The Hermiticity of an MPO is judged on its terms (`StaticOperator.number_of_terms`,
  `mpsalgebra.WRITTEN_OUT_TERMS`), relative to the coefficients. Do NOT go back to
  the absolute 1e-4
  (`test_audit_2026_12_27_lead.py::test_a_weak_loss_of_an_mpo_is_kept`).
- In a sector the Hermiticity of H is judged by the norm of H-H^dagger over the
  whole sector (`StaticOperator.sector_norm2`), against the coefficients of
  H-H^dagger, since the rounding follows these. Do NOT go back to a random state:
  above 24 sites it is one product state, which a loss on one site annihilates.
  `julia_live` has the rule since 2026-12-28
  (`test_audit_2026_12_27_lead.py::test_a_loss_on_one_site_of_a_long_chain_in_a_sector`,
  `test_holes_2026_12_28_julia.py::test_a_loss_on_one_site_in_a_sector`).

## The rules in full

- **Every threshold is relative to a scale of the problem it acts on.**
  Where a rule exists it is: multiply by the power of two that brings a
  largest coefficient below 1 into [1,2), and leave everything
  byte-identical at 1 or more. It covers v2/v3's `to_mpo_unit`/
  `solver_hamiltonian` (`hscale_up_`, read from the merged AutoMPO),
  `pyitensor`'s `to_mpo`, the NH-DMRG entry in `nhdmrg.py` (once, for all
  three session backends, so do NOT also scale inside `Chain::nhdmrg`) and
  ED's deflated eigensolver. The others: `multioperator.clean_threshold` is
  1e-12 relative to the largest coefficient (in `canonical_dict`, to the
  larger of that and the summed signature magnitudes); the `"cg"` of CVM stops relative
  to `||b||` and its early exits read the CG functional; NH-DMRG's Ritz tie
  window is `1e-6*(max Re - min Re) + 100*eps*max|ev|` with `<=`,
  identically in `pyitensor/nhdmrg.py`, in both `arnoldi_select_kbest`
  and `nh_ritz_order`, and in `nhlevels._tie_window` over the Ritz values
  of the imaginary-time projection; the VUMPS Lanczos reference is capped
  by the Hamiltonian's unit; the KPM same-vector shortcut and ROOTN's
  Lanczos breakdown compare against the vectors' own norms
  (`test_audit_2026_09_25_scale.py`,
  `test_audit_2026_09_25b_{cvm,nh,cpp,ednum,mpobuilder}.py`). The NRG
  tail of `nrgmps` has the same number of sites at every band D
  (`max_sites`, `OMEGA_MIN` relative to D), and its hand-over check is
  1e-12 of the largest hopping of the head (`test_audit_2026_11_21_nrg.py`).
  A weak term is covered by a cutoff of the MPO build that is one per bond
  (`mo_terms.h`'s `bond_cutoff_args` on v2/v3, `mpobuilder._bond_cutoff_factor`
  on `"python"`). The cutoff is lowered by m^2, floored at (1e-14)^2. m is
  the smaller of two ratios to the largest coefficient: the strongest
  coefficient crossing the weakest bond, and the weakest multi-site
  coefficient below 1e-5. A term's span starts after the Jordan-Wigner
  strings that cancel in pairs, and an operator with m = 1 is built
  exactly as before. Do NOT edit the vendored svdMPO for this
  (`test_audit_2026_09_25_scale.py`, `test_audit_2026_11_21_mpo_cutoff.py`).
- **The excited-state check has two tests, one warning per state.**
  A state warns when its exact energy variance is above 100 times the
  ground state's of the same solve, the reference floored at 1e-12 S^2,
  S from `groundstate.energy_scale` (`excited.EXCITED_VARIANCE_FACTOR`,
  `EXCITED_VARIANCE_FLOOR`). That ratio is of order 1 when the bond
  dimension or the sweeps are too few for every state alike (0.3 to 45
  at maxm=10 in 4 sweeps), so every state, the ground state included,
  also warns above `EXCITED_VARIANCE_BOUND` = 1e-10 S^2, naming maxm and
  nsweeps with their values. Measured on 2026-12-06 on the Heisenberg,
  t-V and XXZ-in-a-field chains at 12, 24, 40, 60 and 100 sites, v3 and
  `"python"`, three states per solve: converged solves (maxm=64 in 12
  sweeps to 60 sites, maxm=128 in 10 sweeps at 60 and 100) sit at 3e-11
  S^2 and below, and from 24 sites on maxm=20 in 6 sweeps sits at 9e-10
  S^2 and above, maxm=10 in 4 sweeps at 1e-7 and above. The bound is
  set by that separation, and it is on var/S^2, not per site: var/S^2
  separates the two groups by a factor 28, var*L/S^2 by 11. The energy
  error of a state, in units of S, is about L to 3L times its var/S^2
  (6 to 11 times at 12 sites, 105 to 300 times at 100), so a state at
  the bound is off by about 1e-9 of S at 12 sites and 1e-8 to 3e-8
  at 100. maxm=64 at 100 sites warns (1.3e-10 on the XXZ chain, its
  ground state 1.8e-9 of S above maxm=128's), and so did the old default
  maxm=30 in 15 sweeps from 24 sites on (up to 1.1e-8 S^2 at 100 sites,
  energies off by up to 1.5e-6 of S at 100 sites); both are right, and
  the author raised the default maxm to 64 on 2026-12-06 for it. A state next to a close level has a large energy error at a
  small variance, since the error goes as the variance over the gap,
  and can pass both tests (v3, XXZ, 100 sites, maxm=128: 7.4e-11 S^2,
  4e-7 of S high). Do NOT go back to an absolute floor, and do NOT raise
  the bound to quiet the default (`test_excited_state_variance.py`,
  `test_excited_variance_bound.py`).
- **The device Lanczos of ED stops at eps times the spectral extent of
  its projected matrix** (`edtk/device.py`'s `lowest_hermitian`): the
  Ritz residual of every wanted pair at most eps max_j|theta_j|, the
  rounding floor of the residual. ARPACK's stop at tol=0, eps
  max(|theta_i|, eps^(2/3)), cannot be reached for a level at zero: the
  AKLT chain (E0=0, 8 sites) ran all 5000 restarts, about 205 s, before
  its fallback to ARPACK; it takes 14 restarts now (1.4 s), with the
  levels 9e-17 from the host. Do NOT go back to a stop relative to the
  level's own |theta| (2026-12-10 audit,
  `test_audit_2026_12_10_low.py::test_device_lanczos_converges_on_a_level_at_zero`).
- **The v3 variance of an excited-state solve leaves out the constant of
  H.** `Chain::energy_fluctuation`, <H H> - 2E<H> + E^2, has a roundoff
  of order eps E^2, and a constant C in H enters E: at C/S = 470 states
  that match ED read 1.3e-10 to 2e-10 S^2, above the bound. When H is a
  MultiOperator with a constant, `excited._variances_without_constant`
  measures every state again by the same operator set on H - C, built
  from the terms of H without its identity terms, so the variance is
  that of C = 0 (8e-18 S^2 or less at C = 1e4 and 1e5). Var(H+C) =
  Var(H) exactly, so do NOT judge a variance with the constant in it. An
  H set as an MPO keeps the session's number, open (2026-12-10 audit,
  `test_audit_2026_12_10_low.py::test_v3_variance_does_not_see_a_constant_in_h`).
  On `"python"` the constant enters the threshold `VARIANCE_ROUND_TOL`
  instead, so a large one sends the state to the exact apply
  (`test_audit_2026_12_23_scaling.py`).
- **A level at exactly zero energy is lost by ARPACK**, silently: `eigsh`
  on H returned 0.960 as the lowest level where the ground state is at 0,
  and on H - 30 the right one. An integer spin with D Sz^2 and a chain
  whose reference state has energy 0 have such levels. So every search for
  an edge goes through `algebra.hermitian_edge` or `algebra.lowest_states`,
  which shift H first; the Krylov Kondo and ESR routes, the density of
  states and the Gaussian states called `eigsh` on H before 2026-12-23
  (`test_audit_2026_12_23_ed.py`).
