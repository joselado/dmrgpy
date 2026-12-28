# DMRGPY Roadmap: Backend Capability Matrix

DMRGPY exposes the same Python API (`Many_Body_Chain` and friends) over
several interchangeable computational backends, selected via
`itensor_version=`. This document tracks **what each backend can
actually do today** and where the gaps are. See `CLAUDE.md` for the
architectural background (`mode.py` dispatch, the `cpp_handle` pattern,
etc.) — this file is a feature-by-feature status board, not a design doc.

## The three backends this roadmap covers

- **ITensor v3 (`itensor_version=3`, the default)** — in-process pybind11
  extension (`mpscpp3/`) over a vendored copy of real ITensor v3 (C++).
  Fastest backend for most iterative methods once compiled; needs a C++
  toolchain + LAPACK/BLAS (`python install.py`).
- **pyitensor (`itensor_version="python"`)** — a from-scratch, pure
  Python/NumPy/SciPy reimplementation of the same ITensor v3 API subset
  (`pyitensor/`). Zero compiler dependency, always available. Slower than
  compiled ITensor per-operation, but is where most *new* algorithms in
  this codebase land first (easier to prototype/debug than C++), and has
  actually overtaken `itensor_version=3` for several iterative workloads
  after the kernel/contraction-order optimization pass (see
  `pyitensor/kernels.py`).
- **Julia (`itensor_version="julia_live"`)** — a live, in-process Julia
  session (`mpsjulialive/`, via `juliacall`) driving real ITensors.jl. Its
  own parallel, hand-written set of modules mirroring the top-level ones
  — a feature only exists here if someone has explicitly ported it; there
  is no automatic fallback into this backend for anything.

Two other backends exist but are out of scope for this roadmap's main
matrix: **ITensor v2** (`itensor_version=2`, the original/legacy compiled
backend — same session API as v3 but missing everything built on v3's
`TDVP/` module: no TDVP, no TEBD, no generalized eigenproblem, no
NH-DMRG, no METTS; `submode="SECTOR"`, `submode="TASK"` and
`tevol_method="TDVP_CBE"` are not there either and raise
`NotImplementedError`) and **ED** (`mode="ED"` or the automatic fallback in
`mode.py` when a requested C++ extension isn't compiled) — exact
diagonalization, always available, the correctness reference every other
backend is checked against, but exponential in system size.

Legend: ✅ implemented and wired into the public API · 🟡 implemented but
restricted (see note) · ❌ not implemented (raises `NotImplementedError`
or is simply absent) · — not meaningful for this backend/method combo.

The status cells of the six tables below are those of
`src/dmrgpy/capabilities.py`. Each row starts with a hidden tag,
`<!-- cap:key -->`, that joins it to its row there. To change a status,
change it in both places: `tests/test_capabilities.py` fails when they
differ, and `tests/test_capability_conformance.py` runs a small
calculation for each cell that has a probe. The notes are written by hand.
A row marked "(experimental)" warns once per process with
`ExperimentalWarning` when it is called: its validation tests (ED on two
models and a second MPS backend at a larger size) are not written down
yet.

## 1. Ground state / core DMRG

| Capability | v3 | pyitensor | Julia | Notes |
|---|---|---|---|---|
| <!-- cap:gs.energy --> Ground-state energy/wavefunction (`gs_energy`/`get_gs`) | ✅ | ✅ | ✅ | All three run real two-site DMRG. v3's two-site `dmrg()` fails for chains with <3 sites — worked around by falling back to ED automatically (`mode.py`), not a v3-native fix. |
| <!-- cap:gs.cbe --> Controlled bond expansion ground state (`dmrg_method="CBE"`) | ✅ | ✅ | ✅ | One-site DMRG with the shrewd-selection expansion: `pyitensor/cbe.py`, `mpscpp3/cbe.h`, `mpsjulialive/cbe.jl`. Excited states, a non-Hermitian H and a conserved sector on v3 take another update, with a warning. On Julia it is about 7x slower than two-site `dmrg()` at 24 sites. |
| <!-- cap:excited.penalty --> Excited states, overlap-penalty method | ✅ | ✅ | ✅ | Julia has its own implementation (`mpsjulialive/excited.py`), not a shared code path. |
| <!-- cap:excited.non_hermitian --> Excited states, non-Hermitian (Arnoldi/IRAM, `arpacktk`) | ✅ | ✅ | ✅ | Backend-agnostic — built only on generic `MultiOperator * MPS` application, so it rides on whichever backend supplies that. |
| <!-- cap:gap.charge --> Charge gap E0(N+d) - E0(N) of a fermion chain (`get_charge_gap`) | ✅ | ✅ | ✅ | `gap.py`: a penalty on N without a sector, the shifted sector (Nf+d, and every Sz that d electrons reach) when the chain holds one. A target outside 0..nmax or a d that is not an integer raises before any solve. Checked against ED restricted to the sectors on spinless, native spinful and interleaved spinful chains (`tests/test_audit_2026_12_06_misc.py`) and "python" against v3 at 14 sites (`tests/test_audit_2026_12_06_leads2.py`). Julia against ED with a complex hopping, on an interleaved spinful chain and in an (Nf, Sz) sector (2026-12-26). |
| <!-- cap:krylov.spectrum --> Krylov spectrum, CLIK-MPS (`get_krylov_spectrum`, arXiv:2509.07709) | ✅ | ✅ | ✅ | `pyitensor/clik.py` is the reference; v3 and Julia run the same driver (`cliksession.py`) on their own MPS operations, Julia on `mpsjulialive/clik.py` and `clik.jl` since 2026-11-15. Julia takes random and product starts, also in a conserved sector, and the traceless branch of a Lindbladian; `Lindblad_Chain` puts its doubled chain on `"python"`. The random starts differ between backends, so the unconverged levels do too (`tests/test_krylov_spectrum.py`). |
| <!-- cap:generalized.hermitian --> Generalized eigenvalue DMRG (Lagrange-multiplier trick, Hermitian) | ✅ | ✅ | ✅ | Julia via `mpsjulialive/generalized.jl`'s `get_gs_generalized` (same algorithm against ITensorMPS.jl's own `dmrg()`/`Sweeps`/`add()`). `groundstate.gs_energy_generalized` still raises for `itensor_version=2`. The value is certified as the smallest one by a second cold solve on the three backends (`chain.generalized_certificate`). `mode="ED"`, and v3 below 3 sites, take a dense generalized solve. |
| <!-- cap:nh.dmrg --> Non-Hermitian DMRG (biorthogonal, complex energies) | ✅ | ✅ | ✅ | Julia is the one backend that isn't a port of ITensorNHDMRG.jl — it runs the package itself (`mpsjulialive/nhdmrg.jl`), from an unchanged copy of its `src/` in `mpsjulialive/ITensorNHDMRG/` since 2026-11-15, because its compat entry refuses ITensorMPS 0.4, with two corrections on top: its left vector solves the *transpose* equation (needs a conjugation), and its left solve isn't anchored to the right solve's eigenvalue, so a conjugate pair tied for the smallest real part needs an `exp(i*theta)*H` tie-break (anchored on the untied run's own eigenvalue, since the rotation can otherwise re-target a different one). Since 2026-12-26 `gs_energy` reaches it through `nhdmrg()`, with the certificate and the repeated starts of the other backends. Both are invisible on a complex-*symmetric* H — see `tests/test_nh_dmrg.py::nh_asymmetric_hopping_chain`. |
| <!-- cap:nh.levels --> Non-Hermitian levels of smallest real part by imaginary time (`get_nh_levels`, default of `gs_energy` for a non-Hermitian H) | ✅ | ✅ | ✅ | `nhlevels.py`: implicit log-grid steps with H itself, Rayleigh-Ritz on the last 24 states with a residual per Ritz pair, left state from the steps under H^dagger; returns every distinct level of a real-part-degenerate set (PT-symmetric XX chain up to 16 sites, where NH-DMRG stalls from 14). Falls back to NH-DMRG when its pair fails the certificate. Julia runs the same driver since 2026-12-26 on `mpsjulialive/evolver.jl`, a port of `pyitensor/implicitevol.py`, through the operations of `mpsjulialive/session.py`; its ITensorNHDMRG.jl solve is `nh_gs_method="nhdmrg"` and the fallback. `mode="ED"` gives every level of a small chain, and a chain too short for the sweeps goes there. |
| <!-- cap:nh.filter --> (experimental) Non-Hermitian ground state by a Chebyshev filter on an ellipse (`nh_gs_method="filter"`) | ✅ | ✅ | 🟡 | `nhfilter.py`: a restarted block Chebyshev filter on an ellipse with free complex foci, drawn from the Ritz values of a sketched Arnoldi, each step one sketched sum (on v3 a sketched apply and a sketched sum), then a Rayleigh-Ritz with sketched residuals; left state conj(psir) when H^T = H, else the filter under H^dagger. Falls back to the imaginary-time route when its pair fails the certificate. Julia runs it on a copy of the chain on `"python"`, with a warning (`mpsjulialive/twin.py`). |
| <!-- cap:generalized.non_hermitian --> Non-Hermitian generalized eigenproblem | ✅ | ✅ | ✅ | Same story as above, one level up (`gs_energy_generalized_nhdmrg`; `mpsjulialive/generalized.jl`'s `get_gs_generalized_nhdmrg` wraps the same outer loop around real ITensorNHDMRG.jl sweeps). v2 still excluded. `mode="ED"` solves the dense pencil, and a chain of one site goes there. |
| <!-- cap:sector --> Conserved sectors (`set_conserved_sector(Nf=..)`/`(Sz=..)`, `promote_to_dense`, `promote_mps`) | ✅ | ✅ | ✅ | Julia uses ITensors.jl QN site indices (`mpsjulialive/sector.py`, `sites_qn.jl`), so the confinement is structural as on v3 and needs no penalty. QN sites exist for spinless fermions (with Sz too where they are the up and down modes of `Spinful_Fermionic_Chain` or `Mixed_Spin_Fermion_Chain`, `tests/test_interleaved_sz_sector.py`), `Electron`, every spin up to S=5/2 (since 2026-11-15 for S=3/2, 2 and 5/2, through the Sz-graded spaces of `sites_custom.jl`) and bosons. Parafermions have only the charge modulo n of the next row. The charge bookkeeping and the in-sector start state are pyitensor's (`pyitensor/sector.py`), so an operator that breaks the sector raises the same `ValueError`. Checked against ED restricted to the sector in `tests/test_sector_conservation.py` and `tests/test_sector_promotion.py`. |
| <!-- cap:sector.modular --> Sectors of a charge conserved modulo n only (`set_conserved_sector(Pf=0)`, `(Nf=6,Ps=1)`, `(T=2)`) | ✅ | ✅ | ✅ | The fermion parity `Pf` of a chain with pairing, alone or with `Sz`, the clock charge `T` of a parafermion chain, the parity `Ps` of the spins and of the up electrons, the parity `Pb` of the excitations of a chain with bosons, and their number `Nexc` on a chain of spins and bosons, in any combination, also with `mode="ED"`. ITensor's own `Pf` and `T` quantum numbers on v3, a graded storage with charges modulo n on `"python"`. Every reader of a sector takes them (excited states, correlators of a pair that changes the parity, T>0). Julia: ITensors.jl quantum numbers with a modulus (`sites_qn.jl`). Against dense matrices restricted to the charge and, at 20 sites, against BdG in `tests/test_holes_2026_12_26_sector.py`. |
| <!-- cap:gs.keywords --> `gs_energy` keywords (`maxde=`, `reconverge=True`, `wf0=`, the `restart=False` warm start) | ✅ | ✅ | ✅ | Julia runs the same `maxde=` doubling loop as `gs_energy_single`, keeps the stored state under `maxde=`, and `stored_answer_holds` uses the session backends' rule. `set_hamiltonian(H, restart=False)` makes the stored state the next solve's start; `restart()` is still a cold start. Only a cold solve marks `e0` as the KPM lower band edge. See `tests/test_audit_2026_09_25b_session.py`. |
| <!-- cap:gs.bond_ramp --> Bond-dimension ramp (`bond_ramp`, `bond_ramp_start`) | ✅ | ✅ | ✅ | Julia's `get_gs.jl::make_sweeps_ramped` is the sweep-by-sweep counterpart of pyitensor's `_make_sweeps_ramped`, warm-start floor included (`tests/test_bond_dimension_ramp.py`). |
| <!-- cap:algebra.applyinverse --> `applyinverse` (`A^-1|wf>`) | ✅ | ✅ | ✅ | Julia: `mpsjulialive/bicgstab.jl`, a line-by-line port of pyitensor's `_bicstab`, with sums compressed by SVD rather than by `summps`. `inverse_solver="sweep"` (two-site sweeps with local GMRES, `pyitensor/implicit.py`'s `linear_solve`), the default on `"python"` without a conserved sector for an operator not proven Hermitian, runs on `"python"` and `julia_live` (`mpsjulialive/implicit.jl`, KrylovKit GMRES, since 2026-11-15) with the same default rule on both; on Julia BiCGSTAB diverged on a 14-site resolvent (residual 1e63 in 320 s) where the sweeps reached 9e-4 in 11 s. v3 has the same sweeps since 2026-12-02 (`Chain::apply_inverse_sweep`), asked for by name; its default stays BiCGSTAB. Since 2026-12-02 the sweeps return the start (the right-hand side) only when it meets the tolerance. |
| <!-- cap:algebra.exponential --> `exponential` (`exp(h)|wf>`) | ✅ | ✅ | ✅ | v2, v3 and `"python"`: factorized order-8 Taylor steps, their number set by the bandwidth (`mpsalgebra.exponential_dmrg`). Julia: `nt0` second-order Taylor steps in `mpsalgebra.jl`, built exactly and compressed at a relative cutoff of 1e-28. |
| <!-- cap:chain.copy --> `clone()`/`copy()` of a chain | ✅ | ✅ | ✅ | A Julia clone shares the chain's Julia site indices, so states of the clone and of the original contract with each other (`submode="SECTOR"`, `bandwidth()`). |
| <!-- cap:gaussian.state --> Gaussian states as MPS (`get_gaussian_state`: Slater determinants and BdG ground states, Fishman-White circuit, arXiv:1504.07701), optional Gutzwiller projection | ✅ | ✅ | ✅ | `gaussianmps.py`: one NumPy kernel of two-site gates (Givens and Bogoliubov rotations) on the site arrays for all three backends; `mode="ED"` builds the Slater determinant directly and a BdG state as the ground state of its parent Hamiltonian, as the reference. In a conserved sector the state is built on its sites, and the native spinful chain takes it with two modes merged per site (both tested on v3, `"python"` and ED, not on `julia_live`). |
| <!-- cap:gaussian.basis --> Gaussian basis of an impurity model (`get_gaussian_basis`: bath rotated by the Fishman-White circuit of the U=0 state, the impurity fixed, arXiv:2212.09798) | ✅ | ✅ | ✅ | `gaussianbasis.py`: the rotation is a rewrite of the MultiOperator, so every backend and ED take the rotated Hamiltonian as it is; tested on v3, `"python"` and ED, `julia_live` in the same test. On a 32-orbital Anderson impurity on a uniform bath `maxm=16` is 1e-4 off, against 5e-3 in the site basis at `maxm=64`; the MPO is 34 against 6. A bath between two fixed orbitals is not supported. `set_gaussian_basis` keeps the basis on the chain (so `get_kondo_screening` measures the original bath), `natural_basis` rebuilds it from the correlation matrix of a solved state (natural orbitals), and `anderson_chain(basis="gaussian")` builds a Wilson-chain impurity in it, with the reference level ed+U(2L-1)/2; measurements in `docs/gaussian_basis_comparison/README.md`. Baths with pairing are item 9 below. |
| <!-- cap:infinite.idmrg --> iDMRG (infinite chain, ground state) | ✅ | ✅ | ✅ | `infinitechain.py` hard-restricts to `itensor_version in ("python", 3, "julia_live")` at construction time; v2 has no port at all. Both `gs_method` values are now on v3 too: `"idmrg"` (`Chain::idmrg_ground_state`) and `"vumps"` (`Chain::vumps_ground_state`, C++ port of `pyitensor/vumps.py` — dense LAPACK-based linear algebra, not ITensor tensor-network objects, see that method's own doc comment for why; the default on BOTH backends since 2026-08-08). Cross-checked directly against `itensor_version="python"`'s own VUMPS at `D=1,2,3` on TFIM and Heisenberg (n_uc=1 and 2), matching to ~1e-10 or tighter — see `tests/test_vumps_v3.py`. Julia since 2026-11-08: `gs_method="vumps"` only, `n_uc<=2` with nearest-cell couplings, a dense-array port of `pyitensor/vumps.py` in `mpsjulialive/vumps.jl` (KrylovKit). Its state is copied to the `VUMPSResult` of `pyitensor/vumps.py`, so every reader of `"python"` works on it. `gs_method="idmrg"`, longer reach and `n_uc>2` are solved by `"python"`, with a warning. |
| <!-- cap:infinite.vev --> iDMRG vev / two-point correlator | ✅ | ✅ | ✅ | Both backends cover both `gs_method`s. pyitensor: `"idmrg"` (`idmrg.py`, dominant-right-fixed-point eigenproblem on the gauge-consistent cell of `IDMRGResult`) and `"vumps"` (`vumps.py`, exact contraction on the mixed-gauge `{AC, AR}`, following arXiv:1810.07006 Eq.(34)/(37)-(39)). v3: `"vumps"` through `Chain::vumps_onsite_expectation`/`vumps_two_point_correlator` (a C++ port of the same AC/AR formula, falling through to the `vms_*` pair for the sequential solver) and `"idmrg"` through `Chain::idmrg_onsite_expectation`/`idmrg_two_point_correlator` (dense arrays on the extracted cell `idmrg_cell_`, `ic_*` helpers). `Infinite_Many_Body_Chain.vev`/`correlator` dispatch to all four combinations. Cross-checked against `itensor_version="python"` in `tests/test_vumps_correlator_v3.py`, `tests/test_idmrg_correlator_v3.py` and `tests/test_infinite_chain.py::test_itensor_version3_matches_python_backend`. Julia: the readers of `"python"` on the state of its own VUMPS. |
| <!-- cap:infinite.entanglement --> Magnetization, density, entanglement spectrum and entropy of a cut, correlation length of an infinite chain | ✅ | ✅ | ✅ | `get_magnetization`, `get_density`, `get_entanglement_spectrum`, `get_bond_entropy`, `get_correlation_length` of `Infinite_Many_Body_Chain`, for both `gs_method`s: the Schmidt weights come from C (or AC for a cut inside the grouped site) and the correlation length from the second eigenvalue of the transfer matrix. |
| <!-- cap:infinite.structure_factor --> Static structure factor, reduced density matrix and counting statistics of several sites of an infinite chain (`get_structure_factor`, `get_rdm`, `get_counting_statistics`), at T=0 and T>0 | ✅ | ✅ | ✅ | `pyitensor/itebd.py` on the state of either solver or on the thermal state: the sum over all distances of the connected correlator, with the Jordan-Wigner string of fermionic operators, so `"C"` gives the occupation of the momenta. |
| <!-- cap:infinite.pair_entropy --> Entropy of one and two sites, mutual information and string correlator of an infinite chain (`get_site_entropy`, `get_pair_entropy`, `get_mutual_information`, `get_string_correlator`), at T=0 and T>0 | ✅ | ✅ | ✅ | `itebd.pair_density_matrix` traces out the sites between the two, with F on them for the elements that change the parity of each site. The string is `exp(i angle O)` of any Hermitian operator O of the sites. |
| <!-- cap:infinite.filling --> Filling of an infinite chain (`set_filling`), at T=0 and T>0 | ✅ | ✅ | ✅ | The chemical potential for a given number of particles per site, by Brent's method over solves. |
| <!-- cap:infinite.non_hermitian --> Ground state of a non-Hermitian infinite chain (`gs_energy`, static readers, entanglement, quench) | ✅ | ✅ | ✅ | The right state of lowest real part, by an evolution in imaginary time from a random state (`itebd.lowest_state`), for both `gs_method`s. Averages are `<R\|O\|R>`. Excitations, window correlators, the iMPS algebra and T>0 refuse a non-Hermitian H. |
| <!-- cap:infinite.thermal --> Thermal averages of an infinite chain (`vev(op, T=)`, `correlator(..., T=)`, `get_magnetization(T=)`, `get_density(T=)`, `get_correlation_length(T=)`, `get_free_energy(T)`) | ✅ | ✅ | ✅ | `pyitensor/itebd.py`: the purified identity, each block of sites with a copy as ancilla, cooled to T by fourth-order gates in imaginary time, at bond dimension `maxm`; any finite reach and any number of sites per term, for any size of the cell. A coupling far beyond the neighbors goes by swaps, so its cost grows linearly with its reach (a term on three or more distant sites needs them on two blocks of at most 64 states). The same NumPy kernel on both backends, with no use of the ground state. |
| <!-- cap:infinite.excitations --> iDMRG excitation ansatz (quasiparticle, tangent-space) | ✅ | ✅ | ✅ | `pyitensor/idmrg_excitations.py` on both backends, from a VUMPS state (under `gs_method="idmrg"` an internal copy is solved by VUMPS, with a warning). Since 2026-12-23 a v3 chain hands its own ground state to these kernels (`Chain::vumps_get_snapshot`). A fermionic chain has two parity sectors, the odd one with the Jordan-Wigner string (`tests/test_audit_2026_12_23_infexc.py`). `Chain::vumps_excitation_energies`, the C++ port with the same dense-array approach as `vumps_ground_state`, stays as a dense reference for chains without fermions, and the rest of this note is about it. Cross-checked directly against `itensor_version="python"` across a full momentum scan at `D=1,2,3` on TFIM (n_uc=1) and Heisenberg (n_uc=2), matching to ~1e-10 (TFIM, gapped) or ~1e-4..1e-7 (Heisenberg, gapless/critical — both backends land on slightly different local optima of the same non-convex restart search, not a discrepancy in the algorithm itself) — see `tests/test_vumps_excitations_v3.py`. Any `D>=1` is supported, matching pyitensor. Both of the solver improvements the pure-Python implementation carries are on v3 too since 2026-09-22 (item 10 below): the channel resolvents are built once per momentum and kept with their LU factorization rather than rebuilt inside every application of `H_eff(k)`, and `H_eff(k)` is solved by Lanczos on its action above `vumps_h_eff_dense_max_` instead of being assembled. A 3-momentum scan at `D=16` on TFIM went from 164.1 s to 1.8 s and at `D=10` on the `n_uc=2` Heisenberg cell from 15.6 s to 1.2 s, the latter on a state that came out the same either way, its dispersion agreeing to 1.2e-11. Couplings of any finite reach since 2026-12-24 (`tests/test_infinite_long_range_excitations.py`). |
| <!-- cap:infinite.spectral_weights --> iDMRG excitation spectral weights / `S(k,w)` | ✅ | ✅ | ✅ | `Infinite_Many_Body_Chain.spectral_weights`/`dynamical_structure_factor` (`pyitensor/idmrg_excitations.py`'s `spectral_weights`/`_spectral_source_vector`) give each quasiparticle branch's exact delta-peak residue `|<k,a|O(k)|Psi>|^2`, i.e. a momentum-resolved dynamical structure factor directly in the thermodynamic limit — no finite window, unlike `kpm_finite`/`td_dynamical_correlator`. `return_total=True` adds the branch-complete total, which is exactly the connected static structure factor (a one-site operator applied to a uniform MPS lies exactly in the tangent space), so `weights.sum()/total` measures how much of the response the single-mode picture carries. A v3 chain runs the same kernels on its own ground state since 2026-12-23, and on a fermionic chain an even operator gives the branches of even parity and `"C"`/`"Cdag"` the single-particle ones. The C++ port `Chain::vumps_spectral_weights` (`gs_method="vumps"`, `n_uc<=2`) stays as a reference without fermions: `vx_lanczos_lowest` now hands back its converged eigenvectors (and the dense branch the `zheev` ones), and the mixed-transfer source vector and the two deflated resolvents are dense-array ports of `_spectral_source_vector`/`_spectral_resolvent`; `vumps_excitation_energies` is untouched. The two backends agree to 9e-13 in energies, multiplet sums and totals on the dimerized Heisenberg cell at D=4, and to ~1e-11 on the TFIM at D=1 to 3 (set by the two ground states, not by the port). Validated four ways: the exact product-state limit, the static sum rule against an independent real-space `correlator` sum, the f-sum rule, and — sharpest — the S=1 **AKLT** point, whose ground state is exactly a D=2 MPS, where the closed-form structure factor and Arovas-Auerbach-Haldane's single-mode dispersion (PRL 60, 531 (1988), which the first moment must reproduce exactly) both come out to ~5e-15, and the SU(2) triplet/quintuplet split with its ΔS selection rule emerges rather than being imposed. On the pure Haldane chain the k=π gap converges monotonically to the literature 0.4104789 while the sum rule holds identically at every D. See `tests/test_infinite_chain_spectral.py`, `tests/test_infinite_chain_spectral_v3.py` (the same checks on v3 plus the cross-check against `"python"`), `examples/idmrg/dynamical_structure_factor_tfim/main.py` and `examples/idmrg/haldane_structure_factor/main.py`. |
| <!-- cap:infinite.local_gap --> iDMRG local excitation gap (deflation-based, `D`-capable) | ✅ | ✅ | ✅ | `local_excitation_gap(window=0)` runs on both backends (`idmrg.py::local_excitation_gap` and its C++ port `Chain::idmrg_local_excitation_gap`, `gs_method="idmrg"`). `window>0` (`local_excitation_gap_windowed`) runs on the last superblock of either backend (`Chain::idmrg_superblock`), for a cell of 1 or 2 sites. A VUMPS state of any cell takes the same block between the environments of its mixed gauge (`idmrg_window.local_gap`). |
| <!-- cap:infinite.dynamical_correlator --> iDMRG dynamical correlator (finite-window KPM reduction) | ✅ | ✅ | ✅ | `infinitechain.py::kpm_finite` builds its open-boundary window chain on the backend of the infinite chain (`itensor_version=3` on v3, `"python"` otherwise) and runs the ordinary finite KPM on it. Window spectra of the two backends agree in `tests/test_infinite_chain_algebra_v3.py`. |
| <!-- cap:infinite.window_dynamics --> iDMRG real-time window dynamics (IBC-style TDVP, `td_dynamical_correlator`) | ✅ | ✅ | ✅ | A VUMPS state of any cell and a thermal state (`T=`) run the kernels of `idmrg_window.py` on both backends since 2026-12-26 (`MixedGaugeState`). For an iDMRG state both are wired (`idmrg_window.py` for pyitensor, `mpscpp3/chain_session.h`'s `td_dynamical_correlator_window` for v3); Phase 2+ generic sweep machinery beyond the current window construction is still pyitensor-only groundwork (`idmrg_window.py`'s own Phase 0-1 notes). **Fermionic (parity-odd) operator pairs are supported since 2026-08-29** on both backends — the Jordan-Wigner string is threaded across the window on the ket before the evolution and across the bra at measurement, pinned by the exact `S(x,t=0) == correlator(...)` identity and by the free-fermion Green function `<c†_x(t) c_0>` at `t>0` (`tests/test_idmrg_window_fermionic.py`, `examples/idmrg/fermionic_dynamical_correlator/main.py`); an odd-total-parity pair raises. Since 2026-12-23 the perturbed branch evolves with the parity-conjugated left environment, and the last tensor carries the Schmidt matrix of the right bond: the fermionic Green function, which was off linearly in t (3.4e-2 at t=0.4), is exact to 3e-8 (`tests/test_audit_2026_12_23_window.py`). **Four pre-existing bugs were found and fixed on the way**, all operator-independent. (1) The bra applied `A` where the contraction's own conjugation needs `A†` (silently `<A†_x ... B_0>`, invisible for Hermitian names). (2) Every `S(x,t)` carried a spurious global factor, because the window Hamiltonian's energy baseline is measured with the window's boundary legs *traced* while correlators close them with the transfer-matrix fixed points — now cancelled on **both** backends by co-evolving an unperturbed vacuum window and dividing by its `<ψ|ψ(t)>` through the identical contraction (the dimerized-XX free-fermion residual went from ~0.07, previously blamed on iDMRG convergence, to ~1e-5; v3's own `exp(+i*eshift*t)` estimate of the same factor, and with it the whole `eshift` measurement, is gone). (3) v3's window tiled the raw per-micro-step `idmrg_U_` factors instead of the gauge-consistent cell every other v3 static observable uses, missing the t=0 identity by up to 1.7e-1 even on a spin chain, on a model whose energy density the two backends agree on to 6.7e-11 — shape and finiteness looked fine throughout, which is how it survived; it now tiles the *raw* (un-re-gauged) cell `idmrg_cell_raw_`, whose outer legs are literally the environment caps, with the closures moved onto that cell's own left/right transfer fixed points plus a ground-state calibration denominator. (4) A latent index-stride bug in `idmrg_close_array_chain` indexed the bra's left axis with the bra's *right* extent — silent for as long as every tiled tensor was square, and wrong the moment it is not (a dimerized spinless chain at `maxm=20` converges to a (18,20)/(20,18) cell, where it put `S(x,0)` at 0.83 against an exact 0.51). Both backends are now exact on the t=0 identity to ~1e-15 and agree on `S(x,t)`; see `examples/idmrg/td_dynamical_correlator_python_VS_v3/main.py`, which evaluates it at *every* `x` — comparing at `x=0` alone, the one point a gauge error cannot touch, is what let (3) survive in the first place. |
| <!-- cap:infinite.spectral_function --> One-particle spectral function `A(k,w)` of an infinite chain (`get_spectral_function`), at T=0 and T>0 | ✅ | ✅ | ✅ | The sum of the window correlators of an added and of a removed particle over the sites of the cell, unfolded on the momentum per site. |
| <!-- cap:infinite.cat_state --> Superposition of the ordered states of an infinite chain (`summps`) | ✅ | ✅ | ✅ | In the thermodynamic limit no local operator joins two different states, so the average in a superposition is the weighted mean over them. `summps(other, weights=)` of two states of the same norm keeps both as the blocks of a block-diagonal cell (`pyitensor/branches.py`), for both `gs_method`s, and every reader and a quench work on it. The same module finds the ordered states in the superposition that iDMRG gives in an ordered phase. |
| <!-- cap:infinite.imps_sum --> VUMPS `imps_sum` (norm-mismatch direct sum), ported to `itensor_version=3` | ✅ | ✅ | ✅ | `Chain::vumps_imps_sum` (`mpscpp3/chain_session.h`) is a dense-array port of `pyitensor/vumps.py`'s own `imps_sum` (block-diagonal direct sum of `this` Chain's own converged snapshot `AL` with a second, externally-supplied `AL_b`, re-canonicalized/truncated via the new `vx_canonicalize_n1` — the n_uc=1 specialization of `idmrg._canonicalize_periodic`, VUMPS always groups down to one supersite — then completed to the full mixed gauge via `vumps_complete_mixed_gauge`), reliably throwing for two ordinary equally-normalized states exactly like pyitensor's own degeneracy check. It is now reached through the public `Infinite_Many_Body_Chain.summps` on `itensor_version=3` with `gs_method="vumps"` (grouped cells only, the same scope and errors as `"python"`), which loads the result into a fresh Chain with `Chain::vumps_load_uniform_state` so `vev`/`correlator` read it; `gs_method="idmrg"` on v3 has no iMPS algebra, since its cell cannot be exported or loaded back. Cross-checked directly against `itensor_version="python"`'s own `vumps.imps_sum` at the exact D=1 field-polarized point and at genuinely entangled D=2,3 TFIM (dominant-branch `vev`/`correlator` matching to ~1e-6) — see `tests/test_infinite_chain_algebra_v3.py::test_summps_dominant_branch`. With `gs_method="idmrg"` v3 runs the Python kernels on its exported cell (`Chain::idmrg_load_cell`) since 2026-12-24. |
| <!-- cap:infinite.apply_mpo --> VUMPS `apply_mpo` (bounded periodic-MPO application), ported to `itensor_version=3` | ✅ | ✅ | ✅ | `Chain::vumps_apply_mpo` (`mpscpp3/chain_session.h`) is a dense-array port of `pyitensor/vumps.py`'s own `apply_mpo` (grow `this` Chain's own converged `AL` by a caller-supplied bounded MPO via the new `vx_grow_by_mpo_n1`, reusing `vumps_group_automaton` unmodified to group a multi-site `W_bulk` — the same grouping routine VUMPS's own Hamiltonian automaton uses, since the grouping contraction itself is agnostic to what it's grouping — then `vx_canonicalize_n1`/`vumps_complete_mixed_gauge`, shared with `vumps_imps_sum` immediately above). It is now reached through the public `Infinite_Many_Body_Chain.apply_operator` (and `overlap`) on `itensor_version=3` with `gs_method="vumps"`, grouped cells only, with the same bounded-operator restriction and `.eta` as pyitensor; `gs_method="idmrg"` on v3 raises NotImplementedError. Cross-checked directly against `itensor_version="python"`'s own `vumps.apply_mpo`: the exact D=1 field-polarized Pauli-X flip, unitary invariants (`<Sz>` flip, `<Sz(0)Sz(r)>` unchanged, `eta~1`) at genuinely entangled D=2,3 TFIM, and a genuinely bond-growing `chi_W>1` two-site gate tiled once per an n_uc=2 unit cell — see `tests/test_vumps_apply_mpo_v3.py` and `examples/idmrg/vumps_apply_mpo_v3_VS_python/main.py`. With `gs_method="idmrg"` v3 runs the Python kernels on its exported cell (`Chain::idmrg_load_cell`) since 2026-12-24. |

## 2. Expectation values, static correlators, entanglement

| Capability | v3 | pyitensor | Julia | Notes |
|---|---|---|---|---|
| <!-- cap:vev --> `vev` (operator expectation value) | ✅ | ✅ | ✅ | Julia takes `wf=`, `npow=` and `T=` with the semantics of `vev.py`'s `multi_vev` (the last factor an exact `<a|M|b>`), and `T>0` by the purified state (`thermalmps.py`). |
| <!-- cap:gs.fluctuation --> `gs_energy_fluctuation` / energy variance | ✅ | ✅ | ✅ | v3 and `"python"` contract the chain's own H as two layers of the session's MPO (`groundstate.session_energy_variance`). At the rounding of E^2, for another operator and on Julia it is `vev.energy_variance`, the norm of (H-<H>) applied to the state with the `maxm` cap lifted. |
| <!-- cap:algebra.mps --> Chain-level MPS algebra (`overlap`, `aMb`, `applyoperator`, `summps`, `random_state(orthogonal=..)`) | ✅ | ✅ | ✅ | Julia states are recognized by `wavefunction_mode` through their `jlmps` attribute; `aMb` is the exact `inner(a',M,b)`. |
| <!-- cap:algebra.mps_sum --> A sum of states kept uncontracted (`mps_sum`, `mpssum.MPSSum`) | ✅ | ✅ | ✅ | Overlaps, matrix elements and expectation values from the pairs of states, nothing truncated to `maxm`; `contract()` gives one MPS. The norm and every quadratic quantity carry an estimate of the digits lost to cancelling coefficients and fall back to `contract(method="exact")` above `tol`, on `"python"`, v3 outside a sector, Julia (also in a sector) and ED. |
| <!-- cap:algebra.mpo --> MPO algebra (`toMPO`: `M*N`, `M+N`, scalars, `get_dagger()`, `trace()`) | ✅ | ✅ | ✅ | Julia: `mpsjulialive/mpo_ops.jl`, the operator being a `StaticOperator` like the others since 2026-12-26, so that it carries its recipe, moves to another chain and serves as the Hamiltonian; the product cut at `mpomaxm`. `M*N` is the operator product with `N` acting first on every backend, as for `MultiOperator` and `mode="ED"` (before 2026-11-08 v2, v3 and pyitensor gave `N*M`); `tests/test_julia_live_mpo_algebra.py` pins it on all four. |
| <!-- cap:correlator.two_point --> Two-point static correlators | ✅ | ✅ | ✅ | On `"python"` the profiles and two-point loops (`get_magnetization`, `get_density`, `get_density_fluctuation`, `get_correlator`, the fermion and boson loops, `get_kondo_cloud`) go through one sweep of the state since 2026-11-15 (`correlator.sweep_vevs` over `pyitensor/chain.py`'s `sweep_measure`, the algorithm of ITensorMPS.jl's `expect` and `correlation_matrix`) whenever every term sits on one or two sites, or on one or two orbitals of an interleaved spinful chain: on 40 sites 6.05 s against 0.15 s for `get_magnetization`, 2.2 s against 0.05 to 0.14 s for the others, equal to the per-term `vev` loop to 1e-14. A fermion-odd one-site term, a term on three sites or orbitals and, in a sector, a term that breaks it alone keep the loop; `correlator.ONE_SWEEP = False` restores it everywhere. On v3 the same loops go through a NumPy sweep over the exported site arrays since 2026-12-06 (`v3sweep.py`, the conventions of `sweep_measure`, a sector state made dense first): at 100 sites and maxm=128, 13.6 s against 0.39 s for `get_magnetization` and 4.5 s against 0.28 s for a row of `get_correlator`, equal to the per-term loop to 1e-14. The parafermion sites and a name the pyitensor site type lacks keep the loop on v3. |
| <!-- cap:correlator.matrix --> All-pairs correlation matrix (native accelerated) | ✅ | ✅ | ✅ | pyitensor's session `correlation_matrix` is one environment walk per site since 2026-11-15 (`correlation_matrix_sweep`, the algorithm of ITensorMPS.jl's `correlation_matrix`): equal to the per-pair MPO loop it replaced (`correlation_matrix_per_pair`) to 2e-15, 39x faster at 32 sites (0.21 s against 8.22 s) and 17x faster than `dmmode="fast"` (3.53 s); by the author's pick it is the default on `"python"` for chains of spinless fermion sites without `operators=`, and so is Julia's `correlation_matrix` there (0.09 s against 14 s for `"fast"` at 32 sites); on v3 `dmmode="full"` is the same walk in C++ since 2026-11-15 (`Chain::correlation_matrix_sweep`, quantum numbers included), the default there too: 0.37 s at 64 sites against 19 s for `"fast"` and 30 s for the per-pair AutoMPO loop, still reachable as the session's `correlation_matrix`, equal to it to 5e-15; elsewhere the default on `"python"` and v3 is one sweep of the state for operators of one or two sites, or of one or two orbitals of an interleaved spinful chain (`correlation_matrix_pairs`), and `"fast"` where that does not serve. Julia's `dmmode="full"` is ITensorMPS's `correlation_matrix(psi,"Cdag","C")` (`mpsjulialive/correlations.jl`), on chains of spinless fermions only; elsewhere the default is the same sweep as on v3, on the site arrays of the state (`v3sweep.JuliaSweep`). |
| <!-- cap:correlator.four_point.explicit --> Four-point correlator, `ctmode="explicit"` (backend-agnostic loop) | ✅ | ✅ | ✅ | Always correct, always available, slowest — the universal fallback. |
| <!-- cap:correlator.two_particle_dm --> Two-particle density matrix of a fermion chain (`get_two_particle_density_matrix`) | ✅ | ✅ | ✅ | <c_i^dag c_j^dag c_l c_k> for the pairs i<j, k<l, read off the four-point tensor for the C of the chain, one expectation value per entry for other operators. Checked against ED through its diagonal <n_i n_j> and its trace. Julia against ED on spinless and interleaved spinful chains (2026-12-26). |
| <!-- cap:correlator.four_point.full --> Four-point correlator, `ctmode="full"` (native AutoMPO per-tuple, incl. spinful-native sites) | ✅ | ✅ | ✅ | v2 also has this. Julia (`gs_extra.jl::four_correlation_tensor`, one exact MPO per tuple) runs on chains of spinless fermions, and since 2026-11-15 on native spinful sites too (`four_correlation_tensor_spinful`, the 2n flat modes, as v3's), equal to `ctmode="explicit"` to 1e-10. The default on Julia is `ctmode="batched"` on the site arrays of the state, as on v3. |
| <!-- cap:correlator.four_point.sweep --> Four-point correlator, `ctmode="sweep"` (single-sweep, environment-reuse, ITensorCorrelators.jl-style) | ✅ | ✅ | ✅ | On v3 and `"python"` it is the fallback and the reference: the default there is `ctmode="batched"` (`pyitensor/fourpoint.py`), on chains whose sites are all spinless or all native spinful. Julia: `mpsjulialive/fourpoint.jl`, spinless and interleaved spinful fermions, the default `ctmode` there. |
| <!-- cap:state.disk --> A state on disk (`wf.save`, `save_state`, `load_state`) | ✅ | ✅ | ✅ | `statefile.py`: the site arrays of the MPS in one `.npz` file with the site list of the chain, through `mps_site_arrays`/`mps_from_site_arrays` on v3 and `"python"` and `mpsjulialive/arrays.jl` on Julia. A file of one backend loads on the other two, equal to 2e-14 in every observable on spin, fermion, native spinful and boson chains (`tests/test_state_file.py`). A state solved in a conserved sector is written as its dense form; it loads dense, and `set_gs` takes it back into a sector. ED states are saved as their vector. v2 raises. |
| <!-- cap:state.interop --> A state of another backend, chain or storage (`import_mps`, and every method that takes a state) | ✅ | ✅ | ✅ | `mpsinterop.py`: a state of v3, `"python"` or `julia_live`, of another chain with the same sites, or of a conserved sector or dense sites is converted exactly where it enters (overlap, sums, `vev(wf=)`, `set_gs`, `A*wf`, ...), and a backend switch starts the new backend's solve from the ground state. A sum of a sector state and a dense one is dense; a dense state enters a sector by a sweep of block SVDs, and a weight outside the sector above 1e-6 of its norm squared raises (`project=True` projects). Checked against ED and the dense vectors in `tests/test_mps_interop.py`. v2 has no array bridge and raises. |
| <!-- cap:entropy.bond --> Bond entanglement entropy / reduced density matrix | ✅ | ✅ | ✅ | Backend-agnostic dispatch (`entanglement.py` has no `itensor_version` branching at all — every backend's session exposes the same primitive). |
| <!-- cap:topology --> Topological invariants (Berry phase, etc.) | ✅ | ✅ | ✅ | Built purely on `get_gs()` + MPS overlap — generic across every backend. |
| <!-- cap:algebra.elementwise --> Elementwise (Hadamard) products of MPS, participation entropies (`hadamard_product`, `elementwise_map`, `get_participation_entropy`, arXiv:2602.17974) | ✅ | ✅ | ✅ | Recursive sketched interpolation in `pyitensor/rsi.py`, one array kernel for both backends: the states go out through `mps_site_arrays` and come back through `mps_from_site_arrays` (new on v3), and on Julia through `mpsjulialive/arrays.jl`'s `mps_site_arrays`/`mps_from_site_arrays`. `method="direct"` is the exact Kronecker product compressed by SVD. Exact at full bond dimension, and the probability `|psi|^2` of a 10-site Heisenberg ground state reaches 5e-14 at maxm=64 on the three backends (`tests/test_rsi_hadamard.py`). Also in a conserved sector; v2 raises. |

## 3. Time evolution

| Capability | v3 | pyitensor | Julia | Notes |
|---|---|---|---|---|
| <!-- cap:evolution.tdvp --> Real-time evolution, TDVP (two-site) | ✅ | ✅ | ✅ | Julia has its own implementation (`mpsjulialive/timedependent.py` + `tdvp.jl`), and now honors `self.tevol_method` rather than ignoring it — see the TDVP_GSE row; anything outside `("TDVP","TDVP_GSE")` raises there instead of silently running plain TDVP. The local exponentiator is chosen by `chain.is_hermitian(h)`: Lanczos for a Hermitian H, Arnoldi otherwise. The Hamiltonian of `evolve_and_measure` may be a function `h(t)`, with every integrator, on Julia too, one step at a time. `info=True` returns the certificate of the run on the three backends. |
| <!-- cap:evolution.tdvp_gse --> Real-time evolution, TDVP + global subspace expansion (`tevol_method="TDVP_GSE"`) | ✅ | ✅ | ✅ | `tdvp_gse_krylov_order` means the same Krylov dimension on the three backends since 2026-11-15, when Julia stopped adding one vector more (`docs/numerical_changes.md`). Julia needs no port: ITensorMPS.jl ships both pieces (`expand(psi,H; alg="global_krylov")`, citing the same Yang-White paper, and `tdvp(...; nsite=1)`), so `mpsjulialive/tdvp.jl` only wires them into the same expand-then-step structure. It handles a bond-dimension-1 (product-state) start fine — see `examples/time_evolution/tdvp_gse_julia_VS_ED_time_evolution` — and so does v3 since the 2026-09-24 third pass fixed its edge truncation (`docs/audit_2026_09_24c_hole_hunt.md`, finding 14). |
| <!-- cap:evolution.tdvp_cbe --> Real-time evolution, one-site TDVP with controlled bond expansion (`tevol_method="TDVP_CBE"`) | ✅ | ✅ | ✅ | Julia in `mpsjulialive/cbe.jl` (KrylovKit Arnoldi for both half sweeps, so complex time steps work), wired into `evolve_and_measure`, `submode="TD"` and TDZ. |
| <!-- cap:evolution.tebd --> Real-time evolution, TEBD (2nd-order Trotter gates) | ✅ | ✅ | ✅ | v2 has no TDVP module at all so was never a candidate. Julia's `mpsjulialive/tebd.jl` builds each bond's gate from ITensor outer products (`op(name,s)`, no dense-matrix kron/reshape) and exponentiates via ITensors.jl's own tensor `exp()` (the same ITensor-native mechanism as `mpscpp3/tebd.h`'s `BondGate`, unlike pyitensor's manual `scipy.linalg.expm`). Unlike the other two backends, it resolves Jordan-Wigner from scratch off the *raw* `"C"/"Cdag"` term list (`mpo.py`'s `text_mpo()`), not `MultiOperator.to_terms()`'s pre-dressed `"A"/"Adag"/"F"` form — real ITensors.jl's builtin `"Fermion"` site type only defines `op("C",..)`/`op("Cdag",..)`/`op("F",..)`, not dmrgpy's own `"A"/"Adag"` names. A coupling beyond first neighbors goes to TDVP with a warning. |
| <!-- cap:evolution.mpo_taylor --> Real-time evolution, MPO-Taylor (`tevol_method="MPO"`, the pre-TDVP legacy path) | ✅ | — | — | The only option for v2; still selectable on v3 by explicitly setting `tevol_method="MPO"`. |
| <!-- cap:evolution.complex_time --> Complex-time evolution / TDZ damping (arXiv:2311.10909) | ✅ | ✅ | ✅ | Julia needed exactly one new primitive (`advance_complex_time_step`); the rest of `tdz.py` is backend-agnostic MPS/MPO algebra. |
| <!-- cap:evolution.biorthogonal --> Biorthogonal real-time evolution after a non-Hermitian quench, the left-right matrix element of O over the left-right overlap (`evolve_and_measure_biorthogonal`, arXiv:2609.15099) | ✅ | ✅ | ✅ | The independent scheme: R under H and the ket L under H^dagger, each by two-site TDVP with its own truncation; the drift of the conserved left-right overlap is the certificate and warns above 1e-3. The coupled cross-Gram scheme is not built. Julia since 2026-12-27, by the two-site steps of `tdvp.jl`. Plan and checks in `docs/biorthogonal_tdvp_plan.md`. |
| <!-- cap:evolution.infinite --> Global quench of an infinite chain (`Infinite_Many_Body_Chain.evolve_and_measure`), also from a thermal state and under a non-Hermitian H | ✅ | ✅ | ✅ | iTEBD in `pyitensor/itebd.py` on the ground state of either backend and either `gs_method`: a period of blocks of sites, exact gates in a fourth-order splitting, Hastings' update. The couplings can have any finite reach, up to 64 states on the sites that one reaches over, for any size of the cell. `info=True` gives the dropped weight, the energy drift, the entropy and the return rate. |
| <!-- cap:evolution.lindblad --> Time evolution of a density matrix under a Lindblad master equation (`Lindblad_Chain.evolve_and_measure`) | ✅ | ✅ | ✅ | Two-site TDVP of the vectorized density matrix on the doubled chain (`lindblad.py`), with a global subspace expansion before each step, since a bond of the chain is a coupling of second neighbors there; the trace is the certificate. The start is a pure state, an operator, or the thermal state of the chain (`T=`, through its purified state). `mode="ED"` evolves the dense matrix. A `julia_live` chain puts its doubled chain on `"python"`. |
| <!-- cap:evolution.lindblad_correlator --> Two-time correlators of an open chain (`Lindblad_Chain.two_time_correlator`) and the spectrum of its steady state (`Lindblad_Chain.get_dynamical_correlator`) | ✅ | ✅ | ✅ | Quantum regression: the evolution of B rho by the same steps. An odd operator of a fermion chain takes the odd jumps with a minus sign (`lindblad.odd_signs`). The trace of B rho can vanish, so a second run at 2/3 of `maxm` is the certificate where a bond is full. `mode="ED"` uses the sparse generator, and its resolvent for the spectrum. |

## 4. Dynamical correlators (`get_dynamical_correlator(submode=...)`)

| submode | v3 | pyitensor | Julia | Notes |
|---|---|---|---|---|
| <!-- cap:dynamical.kpm --> `KPM` (Kernel Polynomial Method, Chebyshev) | ✅ | ✅ | ✅ | Julia takes the shared dispatch of `dynamics.py`/`kpmdmrg.py`; only its moments are its own (`mpsjulialive/dynamics.py::kpm_moments` + `kpm.jl`), so `get_dynamical_correlator_moments` and `get_distribution` work there too. In a conserved sector a pair that changes the charge (`C`/`Cdag`, `S+`/`S-`, `Sx` split into both) runs each channel in the sector it reaches, on every backend and ED (`kpmsector.py`, `tests/test_kpm_sector_charged.py`). |
| <!-- cap:spectrum.many_body_dos --> (experimental) Many-body density of states (`get_dos`, `manybodydos.py`) | ✅ | ✅ | ✅ | KPM on one fixed Chebyshev axis. On a spin chain the default is the exact trace by purification, one recursion on a doubled chain from a product of site-ancilla pairs; other chains average over random MPS by default. A random MPS is unbiased on average (each site is drawn with a rotation-invariant law), so the errors are the spread over the draws (returned, warned naming `nsamples`) and the truncation of the Chebyshev vectors at `kpmmaxm`, a bias the doubling check certifies. In a conserved sector the trace is the purified one, from the pairs projected on the sector. The same code on Julia. Checked against ED, free fermions and v3 against `"python"` in `tests/test_many_body_dos.py`. |
| <!-- cap:dynamical.kpm_energy_truncate --> (experimental) `KPM` energy truncation (Holzner Sec. III-B) | ✅ | ✅ | 🟡 | About the cost of plain KPM on v3 at 20 sites, with no gain in accuracy at the same `maxm`, so it is not a default. Julia runs it on a copy of the chain on `"python"`, with a warning. |
| <!-- cap:dynamical.kpm_non_hermitian --> Non-Hermitian KPM (NHKPM.jl-ported coupled recursion) | ✅ | ✅ | ✅ | The result is the density per area of the complex plane, whose integral is the static left-right average of AB. `submode="KPM"` takes it whenever the Hamiltonian is non-Hermitian, on ED too; without a submode such a chain takes the resolvent (`submode="CVM"`), with a warning. Julia's recursion is `mpsjulialive/nhkpm.jl`, on the left state the NH solve keeps (`nh_left_wf`). |
| <!-- cap:dynamical.cvm --> `CVM` (correction-vector resolvent) | ✅ | ✅ | ✅ | The three backends take the direct sweeps of `CVM_explicit` by default (`cvm_solver="direct"`), Julia since 2026-12-26 and also in a conserved sector. A sector on the other two, compiled operators and v2 take the global conjugate gradient (`cvm_solver="cg"`). |
| <!-- cap:dynamical.cvm_variational --> (experimental) `CVM` variational solver (`cvm_solver="variational"`, Jeckelmann dynamical DMRG, A=B^dagger) | ✅ | ✅ | ✅ | Two-site sweep minimizing `<x|M|x>-2Re<b|x>` with `M=(H-E0-omega)^2+eta^2`. On v3 and `"python"` M is an operator set (`mpscpp3/operator_set.h`, `pyitensor/mposet.py`): two layers of the uncompressed H, H and a number, never compressed, so it stays positive at any size; `b` is applied exactly. Experimental because near a pole its weight is a lower bound that converges slowly in `cvm_maxm`, by the construction of the functional (8%, 31% and 46% low on 12, 14 and 16 sites of a Kondo chain at `cvm_maxm=32`, whatever `cvm_local_maxiter`). It reports the weight its truncations lose (`truncation_loss`, 0.99 to 1.55 times the true error below 0.2) and warns naming `cvm_maxm` above `cvm_weight_tol`; `CVM_explicit` is the working route, and the default of `CVM`. On Julia the environments carry two layers of the MPO of H-E0-omega (`mpsjulialive/ddmrg.jl`), the same operator, with the same certificates except the operator check. v2 uses the global CG. Cross-checked against `"python"` and ED in `tests/test_ddmrg_v3.py` and `tests/test_ddmrg_operator_set.py`. |
| <!-- cap:dynamical.cvm_explicit --> `CVM_explicit`, `CVMimag` (analytic continuation variant) | ✅ | ✅ | ✅ | `CVM_explicit` solves the resolvent (z-H) y = b, b the operator B applied exactly to the ground state, by two-site sweeps at `cvm_maxm`, one solve per frequency for a Hermitian H and an adjoint pair or a pair of a real model (complex conjugation), with a certificate per frequency (100 times the discarded weight of the last sweep, and the change between sweeps; warnings name `cvm_maxm` and `inverse_nsweeps`); `cvmexplicit.py`, `pyitensor/resolvent.py`, `Chain::resolvent_correlator`. A conserved sector on `"python"` and v3 falls back to `applyinverse` with a warning. Julia since 2026-12-26 by its own port (`mpsjulialive/resolvent.jl`, on the sweep of `implicit.jl`), with the same certificate, also inside a conserved sector; its local solves are GMRES. `get_gr` runs on it too. `CVMimag` continues 20 resolvent values solved to 1e-10 by the same sweeps, for any pair (a second continuation for a pair that is not adjoint); the continuation is ill conditioned (0.004 to 0.09 of the peak on 6 sites at delta=0.05, and biased by its grid at 40 delta at larger delta and on longer chains: 0.16 of the peak off on 8 sites at delta=0.1 with exact inputs, 0.2 to 0.3 from the sweeps, and 0.7 to 7 on 10 sites at delta=0.05). It warns on two certificates: the leave-one-out spread, and the bias, the distance to the continuation through a second grid of 20 points at 20 delta, which doubles the solves. |
| <!-- cap:dynamical.tdz --> `TDZ` (complex-time evolution correlator) | ✅ | ✅ | ✅ | |
| <!-- cap:dynamical.td --> `TD` (real-time evolution correlator) | ✅ | ✅ | ✅ | Dispatches through `timedependent.py`, which has its own Julia branch. |
| <!-- cap:dynamical.rootn --> `ROOTN` (root-N Krylov correction-vector) | ✅ | ✅ | ✅ | Backend-agnostic MPS algebra (`rootndmrg.py`), reached on Julia through the shared dispatch. The Krylov dimension grows by default until converged and warns naming `nkry`; one pass per frequency for an adjoint pair or a real problem. The per-bond-sweep shortcut is confirmed impossible on both C++ and pyitensor (needs real multi-target state-averaging). |
| <!-- cap:dynamical.sector --> `SECTOR` (Lehmann sum over per-sector eigenstates, `get_spectral_function`, `get_spin_spectral_function`) | ✅ | ✅ | ✅ | Julia solves the sectors on a clone that shares the caller's dense site set, and assembles the poles with the Julia MPS's own `dot`/`aMb`. Checked against the restricted ED Lehmann sum and the spin sum rules in `tests/test_sector_spectral_function.py`. |
| <!-- cap:dynamical.task --> `TASK` (tangent-space Krylov poles, arXiv:2510.07279) | ✅ | ✅ | ✅ | Julia exports the ground-state MPS and the MPO site tensors as arrays (`mpsjulialive/arrays.jl`) and runs `pyitensor/task.py` on them, as v3 does; `pad_bonds`, `expand_bonds` and `missing_weight` are the same code. |
| <!-- cap:kondo.third_order --> Third-order Kondo spectrum, DMRG route (`get_kondo_spectrum(order=3, mode="DMRG")`) | ✅ | ✅ | ✅ | Julia's two-time construction calls `tdvp.jl`'s `tdvp_step`; the default `submode` is `"TASK"` on all three. Checked against ED in `tests/test_kondo_spectrum_dmrgtwotime.py` and `tests/test_kondo_spectrum_task.py`. |
| <!-- cap:stm.nrg --> (experimental) STM spectrum by NRG with a DMRG head (`ysr.get_stm_spectrum(submode="NRG")`, `nrgspectral.py`, `nrgmps.py`) | ✅ | ✅ | 🟡 | The complete-basis NRG with the full density matrix, from the exact first shell of up to about six spins (`head="exact"`; also a spin S > 1/2 with its anisotropy, an Anderson level, and two Wilson chains, one per spin on the metal, or two spins on one metal, `ysrtk/metalnrg.py`) or from the bond basis of a DMRG state (`head="dmrg"`), with TASK on the head above the hand-over; any T for the exact route. Checked against ED and against each other in `tests/test_nrgspectral.py`, `tests/test_nrgmps.py` and `tests/test_holes_2026_12_25_imp.py`; `docs/new_methods/kondo_nrg_mps/`. On Julia the DMRG head is solved on `"python"`, with a warning. |
| <!-- cap:stm.nrg_cluster --> (experimental) A fermionic many-body cluster as the impurity of the NRG (`nrgspectral.fermion_impurity_shell`, `impurity_poles`, `impurity_didv`, and `ysr.get_impurity_thermodynamics` for a chain of `ysr`) | — | — | — | Pure NumPy, no MPS backend: the eigenstates of the cluster, cut by an energy window that keeps whole multiplets, are the first shell, and the Wilson chain is added to the hybridizing orbital. Checked against dense ED on a spin cluster, an Anderson level and Hubbard clusters in `tests/test_impurity_cluster_nrg.py`. Two baths on two orbitals (`v2=`, `Gamma` a pair), each with its own Wilson chain, interleaved in steps of two sites: checked against ED of the cluster with both chains and against one bath in its exact limits in `tests/test_impurity_cluster_nrg_two_bath.py`; host only, no device. Three baths on three orbitals (`v3=`, `Gamma` a triple, `n` a length per chain), always interleaved: checked against ED of the cluster with the three chains, two baths at Gamma3 = 0, one bath per uncoupled orbital and the single-particle problem at U = 0 in `tests/test_impurity_cluster_nrg_three_bath.py`. A spin impurity with one or two Kondo channels and a tip on any spin (`channel_poles`, `channel_thermo`): one channel is the abelian `chain_poles` bit for bit (tested in a field), two are checked against ED and the two-channel Kondo fixed point in `tests/test_nrg_spin_channels.py`; `docs/new_methods/impurity_cluster_nrg/`. The same route on spin multiplets at zero field, `nrgsu2.impurity_poles`, gives the same poles 5 to 6 times faster, with 6 to 8 times less time in eigh, on a cluster of 4096 states at keep 3000 to 6000; `impurity_poles` and `impurity_didv` take it by default when the cluster has the spin symmetry, with one bath or two (`su2="auto"`), and the abelian route otherwise (`tests/test_nrgsu2.py`, `tests/test_nrgsu2_two_bath.py`, `docs/new_methods/su2_nrg/`). Two contacts on one metal (`sharedbath.shared_bath_poles`, `shared_bath_didv`) are two independent channels, even and odd, for equal couplings: checked against two baths at F = 0, one bath at F = 1, the single-particle problem and the continuum at U = 0 in `tests/test_shared_bath_nrg.py`, `docs/new_methods/shared_bath_nrg/`. |
| <!-- cap:stm.nrg_pairing --> (experimental) STM spectrum with a superconducting bath by the exact NRG, Routes A and B (`ysr.get_stm_spectrum(submode="NRG")` on a chain with a gap, `nrgpairing.pairing_spectrum`, `cluster_pairing_poles`, `ysr.get_anomalous_spectrum`) | — | — | — | Pure NumPy, no MPS backend. At particle-hole symmetry a staggered rotation turns the uniform pairing into a staggered onsite energy, and the NRG of a normal chain runs on it, on spin multiplets at zero field; the physical spectrum is a half sum of two spectra of the rotated frame. Serves Kondo spins, a symmetric Anderson level and bipartite clusters on a flat band. Checked against dense ED of the physical model with the pairing written out (spins, a level with the vertex d^dag + q f^dag_0, a two-orbital cluster, at T = 0 and T > 0) in `tests/test_nrg_pairing.py` and `tests/test_nrg_pairing_cluster.py`, multiplets against the abelian labels in `tests/test_nrg_pairing_su2.py`, the subgap energy against ED sector solves and the parity crossing against DMRG (`docs/nrg_pairing_delta_c.py`). Route B, for an asymmetric band, potential scattering or a level at any eps_d, runs through `nrgpairing.routeb_poles`, `routeb_anderson_poles` and `pairing_spectrum(route=)` with the labels (Q mod 2, 2Sz), on spin multiplets (Q mod 2, 2S) at zero field, checked against dense ED of the physical model, against Route A on the flat band and against its abelian labels (`tests/test_nrg_pairing_routeb.py`); `ysr.get_stm_spectrum(submode="NRG")` takes it on a lead given by hand (`spin_chain_on_metal(wilson=)`), checked against ED (`tests/test_nrg_pairing_stm.py`, `docs/nrg_pairing_plan.md`), and for a spin above 1/2 with `Dz`, an Anderson level, two leads and two spins on one superconductor (`tests/test_holes_2026_12_26_imp.py`). |
| <!-- cap:stm.nrg_spin --> (experimental) The spectral function of a spin by the exact NRG (`nrgspectral.spin_spectrum` for a spin cluster, `impurity_spin_spectrum` for a fermionic cluster, `ysr.get_spin_spectrum` for a chain of `ysr`) | — | — | — | Pure NumPy, no MPS backend. S^z and S^+ of the spin keep the fermion parity, so the spectrum is that of the commutator, chi''(w)/pi, with its two halves, the correlation functions S(w), kept apart by the full density matrix. Checked against dense ED in a field and at T > 0, on spin multiplets (rank 1) against the abelian route, and against the static susceptibility in a local field and the Korringa-Shiba relation of the Anderson level in `tests/test_nrg_spin_spectrum.py`. The cross spectra of two spins and the structure factor S(q, w) of the cluster (`spin_correlations`, `structure_factor`, `impurity_spin_spectrum(cross=True)`): checked against dense ED, the spin of two orbitals as the sum of their spins, and the conserved total spin of a cluster decoupled from the metal in `tests/test_nrg_spin_correlations.py`. |
| <!-- cap:stm.nrg_charge --> (experimental) The spectral function of a charge pseudospin by the exact NRG (`nrgspectral.impurity_charge_spectrum` for a fermionic cluster) | — | — | — | Pure NumPy, no MPS backend. eta^z = (n - 1)/2 and the pair operator c^dag_up c^dag_dn keep the fermion parity, so the spectrum is that of the commutator, with its two halves kept apart, as for a spin; on spin multiplets they are operators of rank 0. Checked against dense ED in a field and at T > 0, on multiplets against the abelian route, against the particle-hole map that takes the pseudospin of a level at U < 0 to the spin of a level at -U in a field, and against the response of the charge to the level energy in `tests/test_nrg_charge_spectrum.py`. |
| <!-- cap:stm.nrg_orbital --> (experimental) The spectral function of an orbital pseudospin by the exact NRG (`nrgspectral.impurity_orbital_spectrum` for a fermionic cluster) | — | — | — | Pure NumPy, no MPS backend. tau^z = (n_a - n_b)/2 and tau^+ = sum_s c^dag_as c_bs of two orbitals keep the charge and the total spin, so the spectrum is that of the commutator, with its two halves, as for a spin; on spin multiplets they are operators of rank 0. Checked against dense ED, against the total spin of two degenerate orbitals on two baths at the SU(4) point, and against the isothermal susceptibility of a cluster decoupled from the metal in `tests/test_nrg_orbital_spectrum.py`. |
| <!-- cap:stm.nrg_junction --> (experimental) A Josephson junction by the exact NRG: a fermion cluster whose orbitals couple to up to three superconducting leads, each with its own gap and phase (`nrgpairing.junction_poles`, `junction_spectrum`, `josephson_current`) | — | — | — | Pure NumPy, no MPS backend. Route B with a complex pairing Delta_c f^dag_up f^dag_dn + h.c. on the sites of lead c, on the labels (Q mod 2, 2Sz) and on spin multiplets at zero field. The start shell holds the cluster and the first site of each lead, so the current of lead c is the expectation value of the bond (i tD_c/2) sum_s (d^dag_cs f_c0s - h.c.), dF/dphi_c by the full density matrix at T = 0 and T > 0. Checked against dense ED of the physical model with complex pairings (a level and a dimer on two leads, a level on three, the current as dF/dphi of the exact free energy), against the BdG matrix of a free level on the same chains (Andreev levels, weights, current), the gauge identities of the phases and the pi junction of a doublet level (`tests/test_nrg_junction.py`). Defaults Lambda 4, the interleaved step and keep 1600, since two leads converge slowly in keep at Lambda 2 and in the pair step on twisted meshes; three leads converge slowly in keep (a free level 2 to 9% off at keep 1600), which the keep check of `josephson_current` reports. |
| <!-- cap:stm.nrg_cluster_mps --> (experimental) The same cluster with an MPS head (`nrgclustermps.cluster_poles`, `cluster_didv`) | ✅ | ✅ | 🟡 | The cluster and the first Wilson sites are solved by DMRG in (Nf, 2Sz) sectors, and the bond basis of the ground state at a Wilson site starts the NRG tail, with TASK on the head above that scale. The weight of the joined poles is checked against its sum rule (`joined_weight`). Needs sectors, so v3 and pyitensor; on julia_live the head is solved on `"python"`, with a warning. Checked against the exact-shell route on two clusters in `tests/test_nrgclustermps.py` and `tests/test_nrgclustermps_api.py`; no comparison of v3 with pyitensor at a larger size yet. |
| <!-- cap:esr.spectrum --> (experimental) ESR-STM spectrum (`get_esr_spectrum`, `esrstm.py`, `esrtk/`) | ✅ | ✅ | ✅ | The rate equation between eigenstates with Korringa relaxation and a DC plus homodyne readout of the tip-site spin; `mode="DMRG"` reads the `nstates` lowest eigenstates (`get_excited_states`, `aMb`, `energy_variance`), on Julia one contraction per pair and operator. Checked against ED, the Bloch formula, `lindblad.py` and a Floquet reference in `tests/test_esr_stm.py`; `docs/esr_stm_plan.md`. |
| <!-- cap:dynamical.ex --> `EX` (exact spectral decomposition over excited states) | ✅ | ✅ | ✅ | Non-Hermitian-capable; entirely backend-agnostic (`self.get_excited_states()` + generic MPS algebra). |
| <!-- cap:dynamical.maxent --> `maxent` (max-entropy positive-definite reconstruction) | ✅ | ✅ | ✅ | Same — backend-agnostic post-processing over `power_vev` moments. |

## 5. Finite-temperature methods

| Capability | v3 | pyitensor | Julia | Notes |
|---|---|---|---|---|
| <!-- cap:thermal.purification --> Ancilla purification + imaginary-time annealing (`thermal.py`) | ✅ | ✅ | ✅ | Backend-agnostic — just wraps a doubled-site `Spin_Chain` and calls its generic `get_gs`/evolve methods. `anneal_method="implicit"` (the implicit steps of `evolve_imaginary_time`) runs on v3, `"python"` and `julia_live`, like those steps, and is taken by default on v3 only, at T <= 0.05 J where it needs a quarter of the Taylor count or less. |
| <!-- cap:thermal.ed_sum --> Exact Boltzmann sum over ED excited states (`thermalvev.py`) | — | — | — | ED-only by construction (needs the full spectrum); not a DMRG-backend feature. |
| <!-- cap:thermal.vev --> Thermal average of any chain on DMRG, `vev(O, T=T)` (`thermalmps.py`) | ✅ | ✅ | ✅ | Purification from the exact identity on a doubled chain, for every site type, and in a conserved sector (the canonical average, with the state projected on the sector during the evolution). Julia runs the same code on `mpsjulialive/implicit.jl` (2026-12-26). It warns when the bond dimension of the purified state limits it. Against ED on six kinds of chain and against the Fermi function at 16 sites in `tests/test_thermal_dmrg.py`. |
| <!-- cap:thermal.dynamical --> Dynamical correlator at T>0 of any chain on DMRG, `get_dynamical_correlator(T=T)` (`thermalmps.py`) | ✅ | ✅ | ✅ | The correlator of the purified state under H - H^T, with H^T on the ancillas, by the submodes KPM, TASK, TD, TDZ, CVM, CVM_explicit and ROOTN, and by EX over the lowest states. CVMimag runs CVM_explicit there, with a warning. A non-Hermitian H takes CVM, CVM_explicit and KPM on v3 and `"python"`, with the left states as bras (`tests/test_holes_2026_12_27_nonherm.py`). In a conserved sector the average is the one of the sector, also for a pair that changes the charge. The same submodes on Julia. Against the ED thermal sum, and against free fermions, in `tests/test_thermal_spectrum.py`. |
| <!-- cap:thermal.metts_vev --> METTS thermal average (`metts_vev`) | ✅ | ✅ | ✅ | Needs imaginary-time TDVP, so v2 (no `TDVP/`) is excluded. Julia's `mpsjulialive/metts.jl` is a value-level port of pyitensor/metts.py's algorithm (per-site eigendecomposition + sequential-sampling collapse, both via plain Julia arrays rather than ITensor-level primitives) that reuses `tdvp.jl`'s `tdvp_step` for the imaginary-time evolution, under H minus the energy when H holds a large constant, and expands each sample with `start_expand` when a term of H skips a site. A non-Hermitian H is refused on every backend. `njobs>1` runs independent Markov chains in worker processes on v3 (`vevtk/mettsjobs.py`, the chain pickles) and `"python"`; `julia_live` raises. In a conserved sector it is the canonical average, for fermion chains too, on v3 and `"python"` (`vevtk/mettssector.py`); `julia_live` raises. |
| <!-- cap:thermal.metts_dynamical --> METTS dynamical correlator (finite-T real-time correlator) | ✅ | ✅ | ✅ | Julia's `mpsjulialive/metts.jl`'s `metts_dynamical_correlator` reuses the same METTS Markov chain and `tdvp.jl`'s `tdvp_step` (now with a real `dt`, generalizing the same `-im*dt` convention `metts_vev` already exploits with an imaginary one) with each sample evolved at unit norm, and a sample that the operator annihilates counted as zero. `tdvp_cutoff`/`tdvp_maxdim` are wired through here too on every backend; `njobs>1` and a conserved sector run on v3 and `"python"`, and `julia_live` raises. |
| <!-- cap:imaginary_time.implicit --> Imaginary-time evolution by implicit steps on a logarithmic grid (`evolve_imaginary_time`, arXiv:2606.02930) | ✅ | ✅ | ✅ | `imaginarytime.py` builds the grid (panels doubling in length, `nsteps` each) and the factors of a step: the implicit trapezoid rule, or the s-stage Gauss-Legendre rule as the product of its s Pade factors. Each factor is a two-site linear solve with local GMRES, `pyitensor/implicit.py` and its port `Chain::implicit_step`; no MPO for `1+b(H-s)` and no right-hand-side MPS are built. The two backends agree to every printed digit on a 10-site Heisenberg chain, and with no truncation both reproduce the exact rational propagator to 1e-13 (`tests/test_imaginary_time_implicit.py`). METTS (`metts_vev`, `metts_dynamical_correlator`) takes these steps by default whenever they are fewer than its TDVP steps (`itime=None`, 8 steps per panel, below T of about 0.12 in units of the largest coupling, at the time-step error of the TDVP default). Julia since 2026-11-15: `mpsjulialive/implicit.jl`, a port of `pyitensor/implicit.py` with the environments written on ITensors and KrylovKit's GMRES for the local solve, exact against the rational propagator to 1e-10 at no truncation and equal to `"python"` to 1e-7; its METTS (`metts.jl`'s `metts_evolve`) follows the same `itime=None` rule as the other two backends since the author's pick of 2026-11-15 (10 sites at T=0.05: 10 s against 521 s by TDVP, the energy equal to 1e-5), and `anneal_method=None` keeps Taylor. Warm, a 5-unit evolution of 8 sites with no truncation takes 1.5 s on Julia against 2.4 s on `"python"`; the first call compiles for about 25 s. A non-Hermitian H takes the polynomial steps of `exponential()` on the same grid (v3 and `"python"`), at a cost that grows as tau. |

## 6. Physical models (Hilbert-space coverage)

Model coverage is largely backend-independent — `spinchain.py`,
`fermionchain.py`, `spinfermionchain.py`, `bosonchain.py`,
`parafermionchain.py` all build their operators as backend-agnostic
`MultiOperator`s, so any new model works with any backend that supports
the *method* being called on it (per the tables above). The
model-specific rows:

| Capability | v3 | pyitensor | Julia | Notes |
|---|---|---|---|---|
| <!-- cap:sites.spinful_native --> Native spinful-fermion sites (`Spinful_Fermionic_Chain_Native`, real `ElectronSite`) | ✅ | ✅ | ✅ | A genuine per-site `Cup/Cdn/Cdagup/Cdagdn` site type: v3's `HubbardSite`, pyitensor's `ElectronSite` (`pyitensor/sites/fermion.py`) and ITensors.jl's `"Electron"` site, basis `Emp, Up, Dn, UpDn`. Julia gets the raw names and ITensorMPS threads the Jordan-Wigner strings, up before down on a site. Slower for iterative GS/TDVP/KPM than the interleaved `Spinful_Fermionic_Chain`, faster for the 4-point tensor — a real perf tradeoff, not a strict upgrade, so both representations stay available. |
| <!-- cap:sites.higher --> Higher spins (S=3/2, 2, 5/2), Z2/Z3/Z4 parafermions, bosons of any `maxnb` | ✅ | ✅ | ✅ | Julia builds every site code of `pyitensor/sites/siteset.py`; `mpsjulialive/sites_custom.jl` defines what ITensors.jl does not ship (the higher spins, the clock `Sig`/`Tau`, the boson projectors, `Sp/Sm/ISy`). An unknown code raises naming it. See `tests/test_julia_live_site_types.py`, `tests/test_boson_chain.py`, `tests/test_parafermion_chain.py`. |
| <!-- cap:sites.mixed --> Mixed spin-fermion chain (`Mixed_Spin_Fermion_Chain`) | ✅ | ✅ | ✅ | v2 is refused (it aborts on a string crossing a spin site). On Julia ITensorMPS puts an `F` on every site a fermionic term crosses, and `sites_custom.jl` makes `F` the identity on spin sites. Boson sites (`"B4"`) are on v3, `"python"` and ED. On Julia a chain with both kinds takes `Sz` or `Nf` with `Sz` as its sector. |
| <!-- cap:sites.parity_odd --> Parity-odd fermion operators as MPOs (a bare `C_i`, Green's functions) | ✅ | ✅ | ✅ | Julia's OpSum refuses parity-odd fermionic terms, so `mpsjulialive/mpo.py::get_MPO` sends them in the Jordan-Wigner form of `MultiOperator.to_terms()`, with `A/Adag/F` defined as plain local matrices in `fermion_ops.jl`. Parity-even operators keep the raw names. |

## What's missing, roughly ranked by how load-bearing it'd be

1. **Julia: what is still missing.** The finite-chain surface of
   `julia_live` is now close to v3 and pyitensor (the rows above). What
   it still lacks:
   - **Routes on a copy of the chain on `"python"`, with a warning:** the
     solves of an infinite chain outside its VUMPS (`gs_method="idmrg"`,
     `n_uc>2`, a longer reach), the filter of a non-Hermitian ground state,
     the Holzner KPM energy truncation (`kpm_energy_truncate`) and the DMRG
     head of the NRG. `Lindblad_Chain` puts its doubled chain on
     `"python"` too.
   - **Site-type limits:** `dmmode="full"` covers spinless fermions only
     (on v3 and pyitensor too, since `Cdag`/`C` are not defined on native
     spinful sites), and `ctmode="full"` spinless and native spinful
     fermions. Conserved sectors cover every site type and charge the
     other backends grade. Since 2026-12-23 S=3/2 and S=5/2 have S+/S- on every
     backend but v2, so an XY coupling on them works in a sector.
2. **Julia: real time and finite temperature.** Done. TDVP, TDVP_GSE,
   TEBD (`mpsjulialive/tebd.jl`, Jordan-Wigner threaded off the raw
   `"C"/"Cdag"` term list, gates exponentiated by ITensors.jl's own
   `exp()`), TDZ and METTS (`metts_vev` and `metts_dynamical_correlator`,
   `mpsjulialive/metts.jl`) all run there. TEBD on v2 was never a
   candidate, since v2 has no TDVP module at all.
3. **v3/pyitensor: a fast four-point tensor for native-spinful sites.**
   Done. The default on `Spinful_Fermionic_Chain_Native` is
   `ctmode="batched"` on `"python"` and on v3, and `ctmode="sweep"` keeps
   to spinless and interleaved spinful chains.
4. **iDMRG excitation ansatz beyond `D=1`.** Now implemented — see
   `pyitensor/idmrg_excitations.py`'s own module docstring ("History"
   section) for the full account of what it took: after eight
   investigation passes patching the old, single-uniform-gauge-tensor
   diagram list (documented in that module's own git history and
   `docs/idmrg_excitation_mpskit_port_plan.md`) failed to fix `D>1`, the
   ansatz was rewritten from scratch on top of a VUMPS ground state's own
   mixed-gauge `{AL,AR,C,GL,GR}`, mirroring MPSKit.jl's actual
   architecture (channel-resolved `GBL(k)`/`GBR(k)`, a 3-term `H_eff(k)`)
   rather than its published equations alone. This also surfaced and
   fixed two further, previously-undiscovered bugs: a real, pre-existing
   missing-conjugate sign bug in `vumps.py` itself (`_solve_left_
   environment`/`_solve_right_environment`/`_energy_density_and_source_
   from_left`/`_right`, invisible at `D=1` where the relevant fixed point
   is always real — this also measurably improves `gs_method="vumps"`'s
   own `D>1` ground-state convergence reliability, previously documented
   as a known, unresolved robustness gap in `vumps.py`'s own "Convergence
   robustness" section), and the correct excitation-energy renormalization
   constant (`H_AC`'s own eigenvalue `lambda_AC`, not the ground state's
   physical energy density `e_cell`). The `D=2` transverse-field Ising
   dispersion now matches an independently-converged MPSKit.jl result to
   6 significant figures, and `H_eff(k)` is Hermitian to machine precision
   at `D=1`, `2` and `3` — see `examples/idmrg/excitation_gap_tfim/
   main.py`. **Update:** both `vumps_ground_state` and this excitation
   ansatz are now also ported to `itensor_version=3` (`Chain::
   vumps_ground_state`/`Chain::vumps_excitation_energies`,
   `mpscpp3/chain_session.h`) — see item 7 below.
5. **iDMRG cat-state superpositions.** No backend supports summing two
   *physically distinct, equally-normalized* symmetry-broken iDMRG ground
   states; needs new correlator machinery from scratch. (Summing two
   states with a genuine per-site norm mismatch is supported, on both
   pyitensor ground-state representations — `idmrg.imps_sum` and, since
   2026-08-08, `vumps.imps_sum` — see item 7's own row in the matrix
   above.)
6. **v2 (legacy) parity.** Deliberately not being chased — v2 predates
   `TDVP/` entirely and is kept as a frozen legacy backend (bug fixes
   only), not a target for new features. It has no conserved sectors:
   `mode.py` refuses a sector solve on it.
7. **iDMRG VUMPS ground state + excitation ansatz, ported to
   `itensor_version=3`.** `Chain::vumps_ground_state`/
   `Chain::vumps_excitation_energies` (`mpscpp3/chain_session.h`) close
   the gap items 1 and 4's own table rows used to flag (v3 previously had
   neither `gs_method="vumps"` nor the tangent-space excitation ansatz at
   all). Unlike `Chain::idmrg_ground_state` (built from genuine ITensor
   tensor-network objects, mirroring pyitensor's own `IDMRGResult`
   line-for-line), this port is deliberately built from plain dense
   row-major `std::vector<Cplx>` arrays closed over LAPACK
   (`itensor::zgeev_wrapper`/`zheev_wrapper`/`zgesv_wrapper`/
   `zgesvd_wrapper`) rather than ITensor `Index`/`ITensor` objects — see
   `chain_session.h`'s own comment on `VumpsResult` for why: `D` and
   `d_g` (the grouped supersite's own physical dimension) are always
   small in this feature's scope (`n_uc<=2`, reach<=1 bonds), so exact
   dense linear algebra is both simpler and far less risky than
   re-deriving VUMPS's/the excitation ansatz's already extremely subtle
   fixed-point and gauge bookkeeping (see item 4 above — eight
   independent investigation passes were needed to get this right in
   pure Python the first time) against ITensor v3's `Index`/`IndexSet`
   machinery a second time. One deliberate simplification relative to
   pyitensor's own `vumps_ground_state` driver: the D-ramp/multi-restart
   strategy is ported, but not the "spend extra attempts to beat an
   already-known smaller-D energy" safety-net budget (see
   `Chain::vumps_ground_state`'s own comment) — a caller doing
   quantitative work at a harder/larger `D` should still call it several
   times independently and keep the lowest reported `e0`, exactly as
   pyitensor's own docstring already recommends.

   Validated directly against `itensor_version="python"`'s own
   already-MPSKit.jl-validated implementation (not just internal
   self-consistency, per this project's own literature-check standing
   feedback): ground-state energy density matches to ~1e-10 or tighter at
   `D=1,2,3` on TFIM (`n_uc=1`) and the uniform Heisenberg chain
   (`n_uc=2`); the excitation dispersion matches across a full momentum
   scan to the same tolerance on the gapped TFIM case, and to ~1e-4..1e-7
   on the gapless/critical Heisenberg case (both backends' non-convex
   restart searches can land on slightly different local optima there —
   not a discrepancy in the ported algorithm itself). See
   `tests/test_vumps_v3.py`/`tests/test_vumps_excitations_v3.py` and
   `examples/idmrg/vumps_excitation_v3_VS_python/main.py`.

   **A genuine, previously-undetected bug this audit also found and
   fixed in the ALREADY-SHIPPED `Chain::idmrg_ground_state`** (not new
   code this item added): `idmrg_build_row` was putting a site's own
   onsite/field-operator term on the automaton's `F,F` self-loop transition
   instead of the direct `S,F` transition — exactly the bug
   `pyitensor/idmrg.py`'s own `_build_periodic_mpo` docstring documents
   finding and fixing on the Python side (see that docstring's own two
   confirmed reproducers: a bare-field Hamiltonian with no bond terms
   silently drops the field entirely, since `W` stays block-diagonal
   between `{S}` and `{F,pending...}`; a Hamiltonian with both bond and
   field terms instead diverges exponentially in the number of macro-
   iterations, since every further-absorbed site while `F` is already hot
   re-adds the onsite content on top of an already-summed total). This
   was never caught by the existing test suite because no
   `itensor_version=3` `idmrg_ground_state` test exercises an onsite/field
   term (every `tests/test_infinite_chain.py` v3 case is a pure
   Heisenberg/XXX-style bond-only Hamiltonian) — confirmed directly while
   building this item's own VUMPS test cases (a TFIM Hamiltonian, which
   does have a field term, is the very first thing this port was
   validated against). Fixed at the shared root cause (`idmrg_build_row`,
   used by both `idmrg_ground_state` and the new `vumps_ground_state`),
   not patched per call site.

8. **iDMRG VUMPS static correlators, ported to `itensor_version=3`.**
   `Chain::vumps_onsite_expectation`/`Chain::vumps_two_point_correlator`
   (`mpscpp3/chain_session.h`) close the correlator half of the gap item
   7 above left open (that item ported the ground-state solver and the
   excitation ansatz, but explicitly not `vev`/`correlator`). At the time,
   `gs_method="idmrg"` still had no correlator support at all on this
   backend; item 9 below closes that half too. Same deliberate architecture as item 7's own
   port: a line-for-line dense-array translation of `pyitensor/vumps.py`'s
   `onsite_expectation`/`two_point_correlator` (`AC`'s exact normalization
   and `AR`'s exact right-orthonormality mean neither the left nor the
   right closure needs an eigensolve), plus one new private helper,
   `Chain::vumps_embed_group_operator` (the C++ analogue of
   `_embed_group_operator`'s `np.kron`-based embedding, reusing the same
   per-sublattice dense operator matrices `idmrg_op_dense` already
   provides for `idmrg_ground_state`'s own automaton construction).
   `Infinite_Many_Body_Chain.vev`/`correlator` now route to it whenever
   `itensor_version=3` and `self.gs_method=="vumps"`. Validated directly
   against `itensor_version="python"`'s own VUMPS correlators: the same
   exact `D=1` closed-form cases both backends already had (a
   field-polarized product state, a decoupled Heisenberg singlet dimer),
   plus a direct cross-check against `itensor_version="python"` on TFIM
   at `D=2,3`, matching to ~1e-14 or tighter across the ground-state
   energy, `vev`, and a multi-`r` correlator scan — see
   `tests/test_vumps_correlator_v3.py` and
   `examples/idmrg/vumps_correlator_v3_VS_python/main.py`.
9. **Gaussian basis: what is left for later** (the author's pick of
   2026-11-22). Two items, not started:
   - **Baths with pairing.** `get_gaussian_basis` takes a
     number-conserving reference only, so a superconducting bath (the
     BCS Wilson chains of `ysr.py`) cannot be rotated. It needs the
     Bogoliubov circuit of `get_gaussian_state(delta=)` with the gates on
     the impurity dropped, and a `rotate` that maps C and Cdag into each
     other.
   - **Native strings on the real-time routes.** On v3 only the
     ground-state route sends a long-range fermion Hamiltonian with its
     `C`/`Cdag` names (`groundstate.native_strings`); TDVP, the quenches
     and every other MPO build keep the explicit strings, so a rotated
     Hamiltonian is slow to build there. The TEBD route splits H into
     bonds and cannot take it.

   - **A Gaussian bath with a few correlated orbitals** (2026-12-14):
     the bath rotated to natural orbitals, a small interacting problem
     solved by ED or DMRG, the rest a Slater determinant, and the
     spectral function by a projection or an NRG tail. Plan, phases and
     references in `docs/gaussian_nrg_plan.md`, not started.

10. **Ideas not started, carried over from the first to-do list.**
   - **Multipartite entanglement.** No backend has a measure beyond the
     bipartite entropies of section 2.
   - **A hybrid dynamical correlator:** a coarse KPM or TD run to locate
     the weight, then CVM, INV or EX to refine it. The plan is
     `docs/hybrid_dynamical_correlator_plan.md`, not implemented.
   - **Real-time evolution:** `TDVP_GSE` freezing the bond dimension after
     `tdvp_gse_sweeps` steps, the absolute thresholds of the v3 Krylov
     exponentiator, and the other open leads ranked in
     `docs/time_evolution_improvement_plan.md`.
   - **Methods of NRG Ljubljana and of Zitko's other codes** (2026-12-19):
     the zp mesh for any density of states and two spins on one metal
     (done that day), adaptive broadening and pairing in the exact NRG
     (built 2026-12-20 and 21, `docs/adaptive_broadening_plan.md` and
     `docs/nrg_pairing_plan.md`; left: the anomalous function with E and
     the MPS head with a gap), a Richardson island with a charging
     energy, the self-energy estimator, the quasiparticle expansion and
     matrix Wilson chains. What each gives, its source and license,
     and its test are in `docs/nrg_ljubljana_methods_plan.md`.

## Pointers for extending a backend

- **v3 (C++)**: add/extend a method on `Chain` in
  `src/dmrgpy/mpscpp3/chain_session.h`, expose it through
  `src/dmrgpy/mpscpp3/bindings.cc`, then wire the Python-side dispatch
  (usually a `self.itensor_version==3` branch next to the existing
  `"python"`/`"julia_live"` ones in the relevant top-level module).
- **pyitensor**: add the method to the relevant `pyitensor/*.py` module
  (`dmrg.py`, `tdvp.py`, `idmrg.py`, `metts.py`, `nhdmrg.py`, ...) and to
  `pyitensor/chain.py`'s `Chain` class, which is the thing every
  top-level dispatch module actually calls into for `itensor_version=
  "python"`.
- **Julia**: add a mirrored module under `src/dmrgpy/mpsjulialive/`
  (see `dynamics.py`/`timedependent.py` for the pattern of "reuse
  backend-agnostic MPS/MPO algebra wherever possible, write a Julia
  primitive only for the one piece that genuinely needs it"), then add
  an `itensor_version=="julia_live"` branch at the relevant top-level
  dispatch point. A `.jl` file holding the actual algorithm goes next to
  it and gets appended to `juliasession.py`'s `initialize()` file list
  (order only matters up to first *use*, since Julia resolves globals at
  call time). `generalized.jl`+`generalized.py` / `nhdmrg.jl`+`nhdmrg.py`
  are the most recent worked example of the whole shape, including the
  case where the Julia ecosystem already has the algorithm and the work
  is reconciling *its* conventions with dmrgpy's rather than porting
  anything.

9. **iDMRG growing-algorithm static correlators and local gap, ported to
   `itensor_version=3`.** `Chain::idmrg_onsite_expectation`/
   `Chain::idmrg_two_point_correlator`/`Chain::idmrg_local_excitation_gap`
   (`mpscpp3/chain_session.h`) close the last piece item 8 above left
   open, and with it the whole `gs_method="idmrg"` half of the v3 iDMRG
   surface. They rest on three prerequisites from `pyitensor/idmrg.py`
   that the original C++ port never got and that this item ported first:
   McCulloch's wavefunction prediction as each micro-step's Krylov start
   (`idmrg_wavefunction_prediction`), extraction of the gauge-consistent
   unit cell from a single micro-step's theta (`idmrg_theta_cell` +
   `ic_canonicalize_cell`), and the per-site energy baseline subtracted
   from both growing environments (`idmrg_subtract_energy_baseline`) —
   the unit cell in particular is a hard prerequisite, since tiling the
   raw per-micro-step factors instead leaves the energy correct while
   getting correlators wrong by orders of magnitude (and, on the XX
   chain, by a sign). The observables themselves are a dense-array
   translation of `idmrg.py`'s transfer-matrix machinery (`ic_*`, same
   architecture as items 7/8's `vx_*`), with two performance departures
   that do not change any returned number: the measurement-independent
   fixed points are cached per ground-state run instead of resolved per
   call, and an operator string is applied to the fixed point site by
   site (O(chi^3 d)) instead of composed as transfer matrices (O(chi^6)).
   `td_dynamical_correlator_window`'s own connected-background
   subtraction was switched onto the same cell-based expectation value,
   fixing a latent gauge bug there. Validated against exact closed-form
   values (a field-polarized product state; the `<H_uc> = n_uc*e0`
   translational-invariance identity, which is what actually guards the
   gauge), against `itensor_version="python"` on gapped spin and
   fermionic chains including Jordan-Wigner-strung correlators, and on
   the local gap — see `tests/test_idmrg_correlator_v3.py`,
   `tests/test_infinite_chain.py::test_itensor_version3_matches_python_backend`
   (which now compares the converged *state*, not just `e0`), and
   `examples/idmrg/idmrg_correlator_python_VS_v3/main.py`. Still
   `"python"`-only: `local_excitation_gap(window>0)` (a prototype, not
   stable API) and the iMPS algebra over `IDMRGResult`
   (`imps_overlap`/`apply_mpo`/`imps_sum`), exposed as
   `overlap`/`apply_operator`/`summps` for `gs_method="idmrg"` on
   `"python"` only. On v3 the same three public methods run for
   `gs_method="vumps"` (`tests/test_infinite_chain_algebra_v3.py`).

10. **The excitation ansatz's solver improvements, mirrored on
   `itensor_version=3`.** Done, both halves, on 2026-09-22. Since
   2026-12-23 the public readers of a v3 chain run the Python kernels on
   the v3 ground state (row "iDMRG excitation ansatz" of the table), and
   the C++ functions below stay as a reference.
   `pyitensor/idmrg_excitations.py` caches the momentum-dependent channel
   resolvents per momentum instead of rebuilding them inside every
   `_h_eff_action` call (they depend only on `k` and the
   momentum-independent environment, never on the excitation tensor `B`),
   and solves `H_eff(k)` by Lanczos on its action rather than by assembling
   it once the eigenproblem exceeds `_DENSE_EIG_MAX`;
   `mpscpp3/chain_session.h` now has both.
   `Chain::vumps_exc_resolvents` holds the two resolvents of the momentum
   most recently asked for, and `Chain::vx_resolvent_build`/
   `vx_resolvent_solve` keep that map's LU factorization, so the hundreds
   of solves one eigensolve asks for share one factorization instead of
   rebuilding and refactorizing a `D^2`-by-`D^2` map per application (the
   factorization is hand-rolled, `vx_lu_factor`/`vx_lu_solve`: ITensor
   wraps `zgesv` only, which factors and solves in one call and keeps its
   pivots to itself). `Chain::vx_lanczos_lowest` then solves `H_eff(k)` on
   its action above `vumps_h_eff_dense_max_`, falling back to the dense
   path whenever it cannot vouch for what it found. Measured over a
   3-momentum scan, threads pinned to one core, before against after: a
   `D=16` TFIM chain went from 164.1 s to 1.8 s and an `n_uc=2`
   Heisenberg chain at `D=10` from 15.6 s to 1.2 s, the resolvent cache
   carrying 164.1 s to 10.3 s and 15.6 s to 5.4 s of that and the Lanczos
   solver the rest. Forcing the two solvers against each other on one
   converged state, which is the only way to price the second half by
   itself, it is 5.3x at `dim=256` and 6.0x at `dim=432`. Numbers are
   unchanged: dense against forced Lanczos on the same state agrees to
   4.6e-11 over `D=2,3,4` at `n=1,2,3` on both models, the new build
   differs from the pre-change one by at most 1.3e-10 on TFIM at
   `D=1,2,3` against that build's own run-to-run scatter of 1.2e-10, and
   the agreement with `itensor_version="python"` over the same scan is
   2.7e-10, the figure the pre-change build gave too. At `D=16` the
   converged state itself moves by ~3e-5 from run to run, so that point
   prices the change and does not check it.
   Two things there are worth knowing before touching it. The threshold is
   64, not the 256 `_DENSE_EIG_MAX` uses, because the crossover is not
   transferable between the two backends and was measured again here: one
   application of `H_eff(k)` solves four channel resolvents, so Lanczos
   already wins at `dim=36`, the smallest size tried (see the measurement
   table at `vumps_h_eff_dense_max_`), and 64 is above that while keeping
   every model the port was validated on, `dim<=48`, on the exact dense
   path. And a single-vector Lanczos cannot return a degenerate eigenvalue
   twice, which the `n_uc=2` Heisenberg cell does away from `k=0`: asked
   for the lowest three at `k=0.37`, `D=2`, it returned three distinct
   eigenvalues where two of them should have been the same one, an error
   of 1.0, with every returned value a genuine eigenpair that no residual
   test rejects. `vx_lanczos_lowest` therefore runs one deflated Lanczos
   per eigenvalue, each from its own generic start vector, and
   `tests/test_vumps_excitations_v3.py` pins the pair of solvers against
   each other on exactly that model. The `"python"` side, which asked
   ARPACK for all `n` pairs at once from one constant start vector, was
   recorded here as not exposed, on a measurement at `D=2` (dimension
   12) that could not discriminate, since there the Krylov basis is the
   whole space. It was exposed above its dense threshold: on the same
   cell at `maxm=10` (dimension 300) the single call was wrong in 7 of 16
   calls over four momenta and `n=1` to 4, dropping one copy of a
   degenerate level. Since the 2026-09-24 audit
   (`docs/audit_2026_09_24_hole_hunt.md`, finding 15) it runs one deflated
   Lanczos per value for `n>=2`, a port of `vx_lanczos_lowest`, and is 0
   of 16 wrong there, so the deflation was a fix owed to both backends.
   See `docs/idmrg_improvement_plan.md`, which also ranks what else is
   worth doing on infinite chains.

After adding a capability to a backend, update this file's matrix and,
if it's a new physics-facing method, its page under `docs/guide/` per
`CLAUDE.md`'s documentation policy.
