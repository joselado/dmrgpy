---
paths:
  - "src/dmrgpy/thermal.py"
  - "src/dmrgpy/thermalmps.py"
  - "src/dmrgpy/vevtk/metts*.py"
  - "src/dmrgpy/pyitensor/metts.py"
  - "src/dmrgpy/mpsjulialive/metts.py"
  - "src/dmrgpy/mpsjulialive/metts.jl"
  - "tests/test_audit_*thermal*.py"
  - "tests/test_audit_*metts*.py"
  - "tests/test_metts*.py"
  - "tests/test_thermal*.py"
  - "tests/test_audit_2026_12_18b_session.py"
  - "src/dmrgpy/imaginarytime.py"
  - "src/dmrgpy/edtk/eigenblocks.py"
  - "tests/test_audit_2026_12_23_ed.py"
  - "tests/test_audit_2026_12_23_evolve.py"
  - "tests/test_audit_2026_12_23_julia.py"
  - "tests/test_audit_2026_12_23_pytdvp.py"
  - "tests/test_audit_2026_12_23_hunt5b.py"
  - "tests/test_audit_2026_12_23_pychain11.py"
  - "tests/test_audit_2026_12_23_evol12.py"
  - "tests/test_audit_2026_12_23_constant16.py"
  - "tests/test_audit_2026_12_23_carry20.py"
  - "tests/test_audit_2026_12_25_nh.py"
  - "tests/test_audit_2026_12_25_review_imp.py"
  - "tests/test_holes_2026_12_25_dyn.py"
  - "tests/test_audit_2026_12_25_review_two.py"
  - "tests/test_audit_2026_12_25_nreaders.py"
  - "tests/test_audit_2026_12_30_spectra.py"
  - "tests/test_audit_2026_12_30_leads.py"
---

# Finite temperature: purification and METTS

These are durable rules the hole hunts left, with the mechanism and the
numbers, each first in one line and then in full. Each rule names the test
that pins it. Do not undo one without reading its finding in
`docs/audit_*.md` first. The file loads when `thermal.py` or a METTS file is
read or edited.

## The rules in one line

Each durable rule of the hole hunts in one line, with the test that
pins it. The rules in full, with the mechanism and the numbers, are
below.

- Every static reader of a chain goes through `self.vev`, on ED too: the raw ED
  object does not know the projector of a `Spinon_Chain` at T > 0
  (`test_audit_2026_12_24_spinon_thermal.py`).
- At T > 0 the average of an operator is not the conjugate of that of its
  adjoint when H is non-Hermitian, so both are measured
  (`get_magnetization_spinful`,
  `test_audit_2026_12_23_constant16.py::test_thermal_spin_profile_of_a_non_hermitian_chain`).
- The Lehmann sum of ED at T > 0 bins its poles, and the series of a bin is
  cut at rounding, not at a tolerance; do NOT put one there
  (`test_ed_dense_real.py::test_pole_sum_matches_the_term_by_term_sum`).
- `vev(O, T=T)` on DMRG is the purified state of any chain
  (`thermalmps.py`), from `manybodydos._pairs`. In a sector the state is
  projected on it every `PROJECT_EVERY` Taylor steps; do NOT drop that, since
  the rounding outside grows as e^{(E_sector - E_0)/T}, and do NOT take the
  implicit steps there, which have no place for it
  (`test_thermal_dmrg.py::test_sector_that_is_not_the_lowest_at_low_temperature`).
- `get_dynamical_correlator(T=T)` on DMRG runs under H - H^T with the purified
  state as the zero mode (`thermalmps.thermal_correlator`). Do NOT run it
  under H alone, whose spectrum is not that of E_m - E_n
  (`test_thermal_spectrum.py`). On ED in a sector a pair that changes the
  charge goes to `sectorpair._lehmann_ed` or `thermal_ed`, as the table of
  `resolver.py` says, since the chain without the sector
  would average over every sector
  (`test_thermal_spectrum.py::test_sector_average_on_ed_is_the_lehmann_sum`).
- `dex=` at T > 0 is a TypeError on DMRG and ED, before any solve: the Boltzmann
  factors weight the levels
  (`test_audit_2026_12_30_spectra.py::test_dex_is_refused_at_finite_temperature`).
- A caller that adds up correlators keeps the third output of each
  (`thermalmps.spectral_sum`), since `info=True` and `return_poles=True` were
  dropped by a `[1]`.
- `evolve_and_measure(T=T)` evolves the purified state under h on the physical
  sites. The doubled chain carries no sector, so an h or an O that leaves the
  sector of the chain is refused before (`test_thermal_quench.py`).
- The operators of the doubled chain carry their Jordan-Wigner string on the
  physical sites only (`thermalmps.doubled_operator`), so a reader of its site
  arrays puts no string on an ancilla. With one there, the thermal mutual
  information of two free fermions came out 0.0038 for 0.0017
  (`densitymatrix.thermal_dms`,
  `test_thermal_mutual_information.py::test_free_fermions`).
- The band edges of a purification are those of the physical sites
  (`thermal.purified_band_edges`), since H does not act on the ancillas, and its
  start is the product of singlets in closed form (`singlet_product`); do NOT
  solve them on the doubled chain
  (`test_audit_2026_12_23_carry20.py::test_purified_state_of_mixed_spins`).
- `Thermal_Spin_Chain.anneal()` is order-8 Taylor steps at `dtau*W <= 2`
  (`test_audit_2026_09_25b_thermal.py`).
- `Thermal_Spin_Chain.get_gs()` returns its stored state only under
  `thermal.purification_key`, which holds `compress_method`; do NOT go
  back to a short circuit on `computed_gs` alone
  (`test_audit_2026_11_21_thermal.py`, `test_audit_2026_12_18b_session.py`).
- A collapse basis METTS cannot sample with is refused
  (`mettsvev._check_basis`), which refuses every one-site basis of a fermion
  chain (the author's pick); do NOT go back to a list of diagonal names
  (`test_audit_2026_10_23*.py`, `test_audit_2026_11_21_metts.py`). With no
  `basis_ops=` a fermion, boson or clock chain takes the collapse on blocks of
  `mettssector.py` with one charge for every state (`own_collapse`), whose random
  bases mix the parities; do NOT draw them inside a parity
  (`test_holes_2026_12_28_time.py::test_metts_of_fermions_and_bosons`, its boson
  cases in the full suite only; `::test_metts_of_bosons_with_many_levels` runs by
  default).
- The METTS guard finds every Z_m that H keeps of a charge it breaks, on
  any local dimension, by the gcd of the label changes read on pieces of
  H summed over supports (`mettsvev._shift_gcd`); do NOT go back to a
  term-by-term count or to prod_i 2O_i (`test_audit_2026_12_06_metts.py`).
- The METTS guard also finds a symmetry with a weight per site
  (`mettsvev._check_weighted`, `_Lattice`): the label changes of the
  pieces of H and of the collapse generate a lattice, and a Hermite form
  that is not the identity is a conserved U(1) or Z_m that freezes the
  basis; a basis name some sites lack is refused
  (`test_audit_2026_12_06b_metts.py`, `test_audit_2026_12_06_leads2.py`).
- The METTS guard labels the states the collapse samples, one class per
  eigenvector (`mettsvev._collapse_classes`), and accepts a basis that does
  not mix them only when a closure over free sites shows every product
  state connected (`_check_connected`), and refuses it when that needs
  conditional moves; do NOT label classes by distinct eigenvalues only,
  and do NOT read a move piece by piece (`test_audit_2026_12_06c_metts.py`).
- A METTS sample takes a global subspace expansion before each of its
  first two steps when a term of H skips a site, on `"python"`, v3 and
  `julia_live`, and the guard sums a large piece sparsely; do NOT expand a
  nearest-neighbour chain (`test_audit_2026_12_10_metts.py`,
  `test_audit_2026_12_23_julia.py`, the latter in the full suite only).
  Both states of a dynamical sample take it again before their first two
  steps in real time, and a bond padded by `set_pad_bonds` always counts as
  below full
  (`test_audit_2026_12_23_metts9.py::test_magnon_hopping_over_a_site`, the
  `julia_live` case in the full suite only,
  `::test_magnon_hopping_over_a_site_with_padded_bonds`).
- `evolve_imaginary_time` expands its start by default when a term of H
  skips a site, and goes on after the first two steps while a bond is closed
  (`timedependent.StartExpansion`, `.claude/rules/dynamics.md`); an integer
  `gse_order` is taken as given. Do NOT drop the later expansions: from a
  product state a Hubbard chain stays in a wrong subspace, silently.
  METTS still takes two, which is open
  (`test_audit_2026_12_23_evol12.py::test_imaginary_time_of_a_hubbard_chain_from_a_product_state`,
  `::test_imaginary_time_carries_an_electron_along_the_chain`).
- A static METTS chain on `"python"` hands the right environments from step
  to step and reads the energy of the shift and the norm on site 1. It runs
  in float64 only when H, the start and every collapse basis are real, on
  plain TDVP steps; do NOT turn it on for a basis with Sy
  (`metts._real_hamiltonian`,
  `test_audit_2026_12_23_pychain11.py::test_a_metts_sample_equals_the_plain_evolution`,
  `::test_metts_in_real_arithmetic_gives_the_same_samples`).
- `metts_vev` reads a list of one- and two-site operators off one sweep per
  sample (`metts.LocalSweep`, `Chain::metts_local_sweep`), when this folds
  fewer site tensors than one MPO per operator; the rule is the same on
  both backends, so change both together
  (`test_audit_2026_12_23_metts9.py::test_many_operators_equal_one_at_a_time`).
- The factors of the purification anneal are built once per call and not
  per application
  (`test_audit_2026_12_23_metts9.py::test_anneal_is_the_imaginary_time_evolution`).
- A METTS sample, its expansion included, evolves under H minus the energy
  of the state, since a constant in H otherwise stops the local
  exponential or empties the expansion; do NOT hand it H itself
  (`test_audit_2026_12_23_pytdvp.py::test_one_metts_sample_with_a_constant`,
  `::test_expansion_of_a_metts_sample_with_a_constant`,
  `test_audit_2026_12_23_julia.py::test_metts_average_does_not_see_a_constant`).
- METTS refuses a non-Hermitian H on every backend: its samples give the
  average of e^{-H^dagger/2T} A e^{-H/2T}, not the thermal one
  (`test_audit_2026_12_23_pytdvp.py::test_metts_refuses_a_non_hermitian_hamiltonian`).
- A dynamical METTS sample that B annihilates counts as zero and is not
  evolved, the test being relative to the mean square of B, and the others
  evolve at unit norm; do NOT compare with an absolute number
  (`test_audit_2026_12_23_pytdvp.py::test_a_sample_that_the_operator_annihilates_counts_as_zero`).
- A static thermal average on ED is Tr(rho O), with rho built per symmetry
  block (`eigenblocks.full_trace`) and the cap on the largest block; do NOT
  sum over the right eigenvectors of a non-Hermitian H
  (`test_audit_2026_12_23_ed.py::test_thermal_average_of_a_non_hermitian_hamiltonian`,
  `::test_thermal_average_above_the_dense_cap`).
- `submode="KPM"`, `"TD"` and `"ROOTN"` with `nkry=` of ED at T > 0 run on the
  doubled space under H - H^T, as the DMRG ones do (`edtk/thermaldynamics.py`);
  the resolvents are the exact Lehmann sum there. Do NOT build one as an average
  of T = 0 curves over the levels, whose window and time step would follow each
  level (`test_holes_2026_12_26_ed.py::test_ed_submodes_at_finite_temperature`).
- The solves of a purification that do not depend on T are kept per
  Hamiltonian and solver settings, and an MPS start is handed out as a copy
  (`test_audit_2026_12_23_ed.py::test_temperature_sweep_of_one_purified_chain`).
- `evolve_imaginary_time` with shift="ground" warns when `<H>` rises above
  its minimum by 1e-6 of the range of H: the exact evolution only lowers it,
  and on a truncated state the long steps gave 1.7e-3 of error with no sign
  (`test_imaginary_time_implicit.py::test_a_rise_of_the_energy_warns`).
- The cutoff of a step of `evolve_imaginary_time` falls as the square of the
  amplitude that the state holds of the ground state, below 1e-3 and down to 1e-20
  (`imaginarytime._held_cutoff`), and comes back as the ground state grows. Do
  NOT warn from the overlap of the start: it falls with the length of the chain,
  and most of these runs are right
  (`test_audit_2026_12_30_leads.py::test_imaginary_time_from_a_start_far_from_the_ground_state`).
- `evolve_imaginary_time` with shift="ground" follows the lowest level that
  the start shows, not E0 alone; do NOT take long trapezoid steps at E0 for
  a start outside the ground sector
  (`test_audit_2026_12_23_evolve.py::test_imaginary_time_ends_in_the_lowest_level_of_the_start`,
  `::test_imaginary_time_leaves_a_state_with_a_small_admixture`). Once the
  start is found to hold no ground state, this holds for the rest of the
  run; do NOT reset it when `<H>` falls again
  (`test_audit_2026_12_23_hunt5b.py::test_a_late_turn_does_not_bring_back_the_ground_state`).
  The ED reference drops the levels that the start holds only at rounding
  (`::test_ed_imaginary_time_keeps_an_excited_eigenstate`).
- A step of `imaginarytime._GroundShift` is split where dtau (<H>-s) is above
  order/4 (`_steps`), and `_step_error` warns about what is left. Do NOT judge the
  length of a step by the level l alone, which is at E0 already while <H> falls: a
  start with a small overlap was up to 0.4 per site off in the middle of the run,
  with a right end and no warning
  (`test_audit_2026_12_30_time.py::test_free_spins_at_every_imaginary_time`).
- The damped steps of `imaginarytime._GroundShift` are 16/order per panel at
  any `nsteps`, on a line of their own (`begins`, `line`). Do NOT let them
  follow `nsteps`: each one can multiply the rounding on the ground state by
  two, and from `nsteps` = 12 on the run left the sector of the start
  (`test_audit_2026_12_25_nh.py::test_fine_steps_do_not_leave_the_sector_of_the_start`).
- `submode="TASK"` of a thermal correlator is for a temperature below the
  exchange or the hopping; above it the tangent space of the purified state
  misses weight, and `TaskPoleWarning` says so. SECTOR stays refused
  (`test_holes_2026_12_25_dyn.py::test_thermal_spectrum_from_the_resolvent_submodes`).
- TDZ at T > 0 takes half the default angle of T = 0 (`_lines_below`), since
  the lines at negative frequencies grow on the contour, and CVMimag runs
  `CVM_explicit`; do NOT let the continuation run there, it was 0.9 to 1.2 of
  the peak off (`test_holes_2026_12_27_thermal.py::test_the_submodes_of_a_thermal_state`).
- METTS in a sector collapses on blocks of sites in random bases of definite
  charge (`vevtk/mettssector.py`), of the length that `block_length` finds
  ergodic. Do NOT shorten it: with electrons between two spins a block of two
  sites leaves states out of reach, with no sign of it in the error bar. The
  samples are correlated at high T, since a charge moves one block per collapse;
  the error bar counts it (`errors_of`), it was 3 times too small on 5 sites
  (`test_holes_2026_12_27_thermal.py::test_metts_in_a_sector`).
- The KPM of two different operators at T > 0 reads its truncation on the
  doubling identity of the vector that the recursion applies H to
  (`pyitensor.chain.PairGap`), and warns naming `kpmmaxm`
  (`test_holes_2026_12_27_thermal.py::test_kpm_of_a_pair_checks_its_truncation`).
- A `Spinon_Chain` at T > 0 has the states of its thermal chain, and they evolve
  with H in the whole space (`thermalmps.difference_chain`,
  `Spinon_Chain._evolution_chain`)
  (`test_holes_2026_12_27_thermal.py::test_spinons_at_finite_temperature`).
- A start that mixes charge sectors leaks into other sectors at each
  truncation, up to the cutoff, since its Schmidt vectors have no definite
  charge. `evolve_imaginary_time` compares the sectors of the end with those of
  the start (`imaginarytime._SectorWatch`) and warns. A sector counts as held
  only above the cutoff; do NOT lower this to rounding, since the sum that made
  the start is truncated too
  (`test_audit_2026_12_25_review_imp.py::test_a_start_of_two_sectors_is_right_or_warns`).
- A start is declared empty of the ground state only when the growth passes
  `GROUND_GAIN` and <H> stood still for `STOOD_GAIN` of it
  (`imaginarytime._GroundShift`). Do NOT go back to the growth alone, since the
  overlap of any product state falls exponentially with the length
  (`test_audit_2026_12_25_review_imp.py::test_many_free_spins_reach_their_ground_state`).
- That growth is larger when the start holds the ground state with a small
  amplitude that a noise on the ground state does not change
  (`imaginarytime._held_amplitude`): 8 spins with 0.01 each hold it with 1e-16,
  and stopped 0.25 per site too high. Do NOT take the bare overlap, which is the
  error of the solve for a start that a symmetry keeps away, and which warns when
  the ground state comes in at the end
  (`test_holes_2026_12_28_time.py::test_imaginary_time_from_a_small_admixture_on_every_site`,
  `::test_a_symmetry_that_the_truncation_breaks_is_warned`).
- Imaginary time of a non-Hermitian H warns when the lowest level grew at the
  end from less than 1e-4 in the start while the state stood on another level
  (`imaginarytime._check_lowest_level`), read with the left state of the lowest
  level. Do NOT warn on the growth alone: a start that holds this level only
  weakly, as a product state of a long chain, passes it too
  (`test_audit_2026_12_27_time.py::test_a_level_that_the_start_does_not_hold`).
- The sector watch of imaginary time judges a weight below the cutoff against
  the sector next to it (`imaginarytime._held_sectors`), since the charge
  distribution of a long chain ends far below the cutoff and a field moves it
  as a whole
  (`test_audit_2026_12_25_review_two.py::test_a_long_chain_that_a_field_polarizes_does_not_warn`).
- The default step of METTS is 0.05 over the largest coefficient of the
  simplified H (`imaginarytime.metts_step`), so that <H>/J does not depend on
  the units. Do NOT read it off the stored H, whose terms are halved by
  (H+H^dagger)/2
  (`test_audit_2026_12_25_nreaders.py::test_metts_does_not_depend_on_the_units_of_h`).

- In a sector where H is Hermitian and outside of it is not, a pair that keeps the
  charge takes (H+H^dagger)/2 on the doubled chain, which has no sector, and the KPM
  of a pair that leaves it takes the non-Hermitian one
  (`test_audit_2026_12_27_lead.py::test_thermal_kpm_with_a_loss_outside_of_the_sector`).

## The rules in full

- **`Thermal_Spin_Chain.anneal()` is order-8 Taylor steps** of
  `exp(-dtau(H-E_mid))` at `dtau*W <= 2`, about `2*beta*W` factor
  applications (`test_audit_2026_09_25b_thermal.py`).
- **`Thermal_Spin_Chain.get_gs()` returns its stored state only under the
  key it was purified under** (`thermal.purification_key`: T, the
  `anneal_*` settings, `mode`, the backend, `groundstate.solver_key` and,
  since the 2026-12-18b hunt, `compress_method`, which every factor of the
  Taylor anneal reads), read before any solve. Do NOT go back to a short circuit on `computed_gs`
  alone, or to a setter on T alone (`test_audit_2026_11_21_thermal.py`).
- **A collapse basis METTS cannot sample with is refused** by both calls on
  every backend (`mettsvev._check_basis`): a non-Hermitian name, or names
  all commuting on each site with a charge or parity H conserves, which
  refuses every fermion chain (the author's pick). Do NOT go back to a list
  of diagonal names (`test_audit_2026_10_23*.py`, `test_audit_2026_11_21_metts.py`).
- **The guard finds every Z_m that H keeps of a charge it breaks**, on any
  local dimension (`mettsvev._shift_gcd`): with the eigenvalues of each
  charge counted in integer steps, m is the gcd of the changes H makes,
  read on the sum of each group of terms with one support, so a change
  that cancels between terms (S+^3 written with Sx and Sy) is not
  counted. Spin 1 with E(Sx^2-Sy^2) and ("Sz",), spin 1 and the
  ferrimagnet XXZ with ("Sx",), bosons with a pair term and ("N",) (m=2)
  and spin 3/2 with S+^3+S-^3 and ("Sz",) (m=3) froze at +-1 in the
  symmetry before. On a chain with no fermion sites the same test decides
  the U(1) case exactly, which replaced the random witness there (11 s on
  30 spins 1 on "python", killed at 6 GB on 100), except where
  products too dense to sum sparsely share one support above 256 states
  (see the rules on `_check_connected` and on `_SparsePiece`). Do NOT
  go back to a term-by-term shift count, and do NOT test the parity only
  as prod_i 2O_i (`test_audit_2026_12_06_metts.py`).
- **The guard also finds a symmetry with a weight of its own on each
  site** (`mettsvev._check_weighted`, `_Lattice`): a product over the
  sites of a function of the eigenvalue of a basis name, or of a sector
  charge, on each site. Each site and eigenvalue gets an integer label,
  and the label changes of the pieces of H and of the collapse in every
  basis name generate a lattice. A conserved U that every basis name
  commutes with exists exactly when the Hermite form of that lattice is
  not the identity, a missing pivot for a U(1) and a pivot above 1 for
  a Z_m. ("Sz",) froze at +-1 on a spin coupled to a transverse-field
  Ising chain by Sz_0 Sz_1 only (it keeps Sz_0) and on an Ising chain
  with Sx Sx Sx triples (it keeps 4Sz_1Sz_2 and 8Sz_0Sz_2Sz_3), on
  "python" and v3. The collapse moves go in first, so the default basis
  fills the lattice without reading H. Do NOT test the charges only as
  uniform sums over the sites (`test_audit_2026_12_06b_metts.py`).
- **The guard reads the states the collapse samples, and refuses a
  basis it cannot show connected** (`mettsvev._collapse_classes`,
  `_check_connected`). The classes are the eigenvectors `eigh` gives
  for each name, one by one inside a degenerate eigenvalue, joined
  where two names overlap: ("Proj0",) on a Z3 clock chain collapses on
  the number states and froze in sum_k N_k mod 3 (<Prod Tau + h.c.> = 2
  or -1 at stderr 0 for 0.2910). When the names do not mix the classes
  of a site, only H moves the samples, and a kinetic constraint
  fragments the product states with no symmetry prod_k u_k: ("Sz",) on
  the PXP chain gave <H> = -0.305, -1.956, -1.903 by seed for -1.6748.
  Such a basis is accepted only when a closure over free sites shows
  every product state connected: a site is free when the moves of H
  that change it, with free sites only, connect its classes for every
  class of its other neighbours (two sites that one move changes are
  tried together when no single site is free), a move being the sum of
  every piece that changes exactly those sites, so that P Sx P is seen as
  conditional. This refusal is sufficient and not necessary, and it is
  the one refusal not backed by a symmetry. A basis connected only
  through conditional moves is refused as well, with its own message
  ("conditional moves"), since it can mix slowly: an East chain with
  ("Sz",) kept <Sz_4> = -0.5 at stderr 0 over 60 samples for -0.131. It
  was accepted with a RuntimeWarning until the author's pick of
  2026-12-06; do NOT go back to the warning. Every refusal names a
  basis that mixes the sites: ("Sz","Sx") on spins and ("N","X") on
  bosons, with the quadrature X = A + Adag that v3, "python",
  julia_live and ED define on a boson site, with P = i(Adag - A) (v2 is
  frozen and has neither; `test_boson_quadrature.py`). A move is nonzero
  relative to the largest coefficient of H, never to the pieces alone, which can
  cancel to rounding ((Sx+iSy)^2 on spin 1/2). The default basis has one
  class per site and never reads H. A product term on a support above
  `_DENSE_SUPPORT` is split sparsely into traceless pieces
  (`_product_pieces`), so the exact test reaches it (0.1 s against 15
  to 35 s of random witness at 20 all-pairs spins); two products on one
  such support are summed sparsely since 2026-12-10 (see the rule on
  `_SparsePiece`), and only a group too dense for that keeps the
  witness. Do NOT
  label the classes by distinct eigenvalues only, and do NOT read a
  move piece by piece in `_check_connected`
  (`test_audit_2026_12_06c_metts.py`).
- **A METTS sample takes a global subspace expansion before each of its
  first two steps when a term of H skips a site**
  (`mettsvev.expansion_order`, `pyitensor/metts.py`'s
  `imaginary_time_evolve` and `GSE_STEPS`, v3's
  `metts_imaginary_evolve`). Each sample starts from a product state,
  and the two-site update of TDVP, or of the implicit route, sees a
  term only through the two sites it updates: a term that reaches
  beyond two neighbours (S_0.S_2, the closing bond of a ring, a
  contiguous Sx_0 Sx_1 Sx_2) acts on the product state as a mean field
  and never opens the bonds it crosses. The METTS Markov chain built
  exactly from the library's own evolution gave <H> 20.7% high on a
  spin-1/2 star, 18.7% on a spin-1 star and 1.4% on a Heisenberg ring
  of 4 sites, on "python" and v3, and the implicit route as much. One
  expansion of Krylov order 3 closes the rings and the spin-1/2 star
  but leaves 1.3e-3 on the spin-1 star with TDVP and 2.7e-2 with the
  implicit steps, whose first step on the logarithmic grid is short;
  order 4 or 5 once does not help the implicit route, a second
  expansion before the second step closes both (below 1e-5 and 2.4e-4, the
  latter the route's own error). The expansion takes its own cutoff,
  1e-8 (`GSE_CUTOFF`, the `tdvp_gse_cutoff` default), on both backends:
  at the chain's 1e-12 v3's `addBasis()` kept directions of rounding
  size at the chain ends, where a bond already holds the whole space,
  and the second expansion changed the state (fidelity 0.95, the spin-1
  star 1.6e-3 low); do NOT pass `cutoff_` there. The order is read off
  the supports of the terms: max(site) - min(site) > 1 in any term takes it, a chain
  with only one-site and neighbour terms does not, and so keeps the
  numbers of the plain evolution bit for bit. Do NOT decide it from the
  bond dimension of H, do NOT count only two-site terms that skip a
  site, do NOT go back to one expansion, and do NOT drop it on the
  implicit route (`test_audit_2026_12_10_metts.py`, with the exact chain
  of every product state).
- **A traceless piece of H on a support above `_DENSE_SUPPORT` is summed
  sparsely** (`mettsvev._SparsePiece`), so the guard reads its moves
  exactly: the hopping of bosons with 17 states per site (two products
  on 289 states) was read product by product, its move was dropped, and
  ("N",) on a Bose-Hubbard chain was refused as a kinetic constraint
  after 26.7 s of random witness at 6 sites. Only products whose sparse
  sum could pass `_SPARSE_NNZ` entries stay in `large`. A refusal of
  `_check_connected` after a move it did not read (above `_MAX_CONTEXT`
  states, or a product too dense to sum) says that it cannot show the
  basis connected and names the cap, never a kinetic constraint
  (`test_audit_2026_12_10_metts.py`).
- **The real-time leg of METTS takes the expansion too.** The magnon of
  S-_0 on two interleaved chains (coupling i, i+2) never left its site:
  |C(t)| stayed at 1.0000 for 0.4247, 0.74 off, silent, and is 1.2e-5 off
  with both states expanded. The Krylov vectors are those of H minus the
  energy of each state, but the step runs under the same H for both
  states, since a different constant for each would put a phase into C(t).
  Under `set_pad_bonds` every bond has the pad width, which says nothing
  about its rank, so there the expansion always runs
  (`test_audit_2026_12_23_metts9.py`).
- **A METTS sample evolves under H - E.** The local exponential stops on
  an error goal, and with a constant C in H the factor exp(-tau C) makes
  the vector smaller than that goal. On 6 spins at T = 1 a sample at
  C = 800 stayed at its start (<H> - C = -1.25 for -2.03) on `"python"`,
  and v3 was off from C = 400. `"python"` has a goal relative to the
  result now (`tdvp._krylov_verdict`); v3's `applyExp` and KrylovKit in
  Julia are absolute, so there only the subtraction helps
  (`test_audit_2026_12_23_pytdvp.py`).
- **The thermal average of a non-Hermitian H on ED is a trace.** A sum of
  <R_n|O|R_n> over right eigenvectors gave <N_0> = 0.758 for 0.458 on a
  6-site chain, 0.30 off, silent. Note that vev at T = 0 is still
  <R|O|R> with the normalized right ground state, while the trace goes to
  <L|O|R>/<L|R> as T goes to 0, so the two do not join: a question for the
  author (`test_audit_2026_12_23_ed.py`).
- **The shift of the imaginary time.** The trapezoid step at E0 does not
  damp a level far above E0, so a start in another charge sector did not
  end in the lowest level of its sector: at tau = 1000 it returned +1.97
  for -3.05 on 6 fermions. `imaginarytime._GroundShift` moves to the level
  where <H> stands still, and goes on with damped steps, so that a lower
  level with a small weight in the start still grows. A plain trapezoid
  step at the upper level is wrong too, since E0 meets the pole at
  dtau (E1 - E0) = 2 (`test_audit_2026_12_23_evolve.py`). That the start
  holds no ground state is a property of the start. The flag was dropped
  when `<H>` moved again, and a spin that turned at a late time gave the
  ground state the weight it had only by rounding: -3.1 for 0.9 at
  tau = 115.2 (`test_audit_2026_12_23_hunt5b.py`).
