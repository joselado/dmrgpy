# Inventory of the dmrgpy user guide, for the rewrite

Pages in the order of the `nav` of `mkdocs.yml`. Line numbers are those of
`docs/guide/<page>.md` in the working tree of 2026-12-14 (uncommitted edits
included; `finite-temperature.md` is deleted and replaced by
`thermal-averages.md`, `purification.md`, `metts.md`). A section runs from its
header to the line before the next header of the same or higher level, or to
the end of the file; a page that has no `##` header is split into blocks.

Labels: PHYSICS (a quantity, its formula, what measures it, the call that
computes it), NUMERICS (accuracy or cost: sweeps, bond dimension, solver,
method choice, starts), REFERENCE (API detail, backend caveats, conventions,
internals, error behaviour, keyword catalogues, history, timings).

Inside PHYSICS sections, "Detail" lists the REFERENCE or NUMERICS passages,
with a verdict: KEEP (needed for a number to be right), CUT, or MOVE (to the
page named).

Figure blocks (`![...]` + caption + `??? example` with the two snippets) are
counted with the section they sit in; the `??? example` block itself is always
9 lines and is not content.

Some table rows carry two labels (for example "PHYSICS + NUMERICS"). The single label of each line range, used for the totals of the Summary, is in the appendix "Label map". On pages 1 to 12 a flagged passage is quoted by its first words; on pages 13 to 29 most flagged passages are anchored by their line range, with a paraphrase.

The line numbers hold only for the uncommitted working tree of 2026-12-14.

---

## 1. index.md (Home), 113 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-15 | 15 | (title, intro) | what is dmrgpy, what does the guide contain | REFERENCE |
| 16-27 | 12 | Installation | how do I install it, which backend do I get | REFERENCE |
| 28-64 | 37 | A first calculation | what is the ground-state energy of a Heisenberg chain; teaser figure S(q,w) | PHYSICS |
| 65-89 | 25 | Backends | which DMRG code runs, what is `ExperimentalWarning` | REFERENCE |
| 90-113 | 24 | Contents of the guide | where is each topic | REFERENCE |

A first calculation, detail:
- 44-45 "Every chain class has the same methods, and most of them accept `mode="ED"`": KEEP (one sentence, sets up ED as the check).
- 47-64 S(q,w) figure: PHYSICS teaser; uses a page four sections later (dynamical correlators). KEEP as teaser, but it is the only figure of the Home page and its code is not explained there.

Notes:
- Defines `sc`, `h`, `n=12` (Heisenberg), the same model ground-state.md redefines with n=20.
- Backends (65-89) is a catalogue of `itensor_version` values plus the `ExperimentalWarning` silencing recipe (79-88). REFERENCE; the warning recipe is an internal of the capability gate.
- Contents (90-113) follows the working-tree nav (it lists starting states, Impurities and STM, Open and non-Hermitian systems). It is a second table of contents next to the MkDocs menu, so it is REFERENCE.

---

## 2. models.md (Getting started / Models and Hilbert spaces), 101 lines

The page has no `##` header. Blocks:

| Lines | n | Block | Question it answers | Label |
|---|---|---|---|---|
| 1-6 | 6 | intro | what is a chain: a product of local Hilbert spaces | PHYSICS |
| 8-18 | 11 | table of chain classes | which local spaces and operators exist | REFERENCE (catalogue, needed) |
| 20-25 | 6 | spin and pairing of a spinful fermion | what are S^z, S^+, Delta_i in terms of c | REFERENCE (convention; KEEP, Delta_i = c_up c_dn /2 changes numbers) |
| 27-33 | 7 | Spinful vs Native, Mixed for Kondo lattice | which spinful class to choose | REFERENCE |
| 35-62 | 28 | Mixed_Spin_Fermion_Chain on ED, Jordan-Wigner over fermion sites, example, sectors only on ED, no SECTOR submode | how are spins and electrons combined, with which signs | REFERENCE (convention + backend caveats) |
| 64-74 | 11 | note "Backends" | which class runs where | REFERENCE |
| 76-88 | 13 | class-specific methods | which methods exist only on some classes | REFERENCE (catalogue with forward links) |
| 90-101 | 12 | constructor keywords | how are settings passed | REFERENCE / NUMERICS |

Detail and prerequisites:
- 38-44 Jordan-Wigner formula of the mixed chain: convention, KEEP for a reader of the Kondo-lattice pages, MOVE to the mixed-chain place (Spin chains on a metal or a model page).
- 46-54 code example with `mc.SS`, `get_dagger()`, `set_hamiltonian`, `gs_energy`: uses operators.md (next page) and ground-state.md (later).
- 56-60 "conserved sectors ... set `mc.mode = "ED"` before `set_conserved_sector` ... `submode="SECTOR"` is not available there; use `"KPM"`, `"TD"` or `"CVM"`": REFERENCE, CUT or MOVE; needs sectors (ground-state.md 167) and correlator submodes (dynamical-correlators.md, correlator-methods.md) that come far later.
- 61-62 and 33: example paths. REFERENCE.
- 67-74 note repeats 56-60 (line 71-72 is the same caveat a second time).
- 79-87: forward links to kondo.md, entanglement.md, topology.md; `get_kondo_spectrum` appears before any physics context.
- 90-101: `maxm=60, nsweeps=20` used before they are defined (ground-state.md 31-39, solver.md 14-17). "A keyword that is not a setting ... raises an error" (99-101): REFERENCE, CUT.
- Duplicates: 90-101 constructor keywords = solver.md 39-40.

---

## 3. operators.md (Getting started / Hamiltonians and operators), 168 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-29 | 29 | (intro) | how do I write H as a sum of products of local operators | PHYSICS |
| 31-51 | 21 | Shortcuts | how do I write a Heisenberg bond, a long-range coupling, a fermion H | PHYSICS (H construction) |
| 53-69 | 17 | Operators | how do I simplify, test Hermiticity, build an MPO, take a trace, get a dense matrix | REFERENCE |
| 71-119 | 49 | States and operators | which operations act on states (overlap, apply, inverse, exponential, sums, elementwise products) | REFERENCE |
| 121-168 | 48 | Sums of states kept as a list | how to work with a superposition of MPS without truncating it | REFERENCE / NUMERICS |

Intro (1-29), detail:
- 19-26 "Any sum of products of local operators is allowed ... The Cookbook gives ...": PHYSICS, KEEP (short catalogue of terms).
- 26-27 "`h.get_dagger()` returns h^dagger": KEEP (needed to write a Hermitian hopping).
- 27-29 "It is best to write H in units where its largest coefficient is of order 1: a few routes, such as real-time evolution, use absolute thresholds": NUMERICS, KEEP as one sentence or MOVE to real-time.md; it refers to internals.

Shortcuts (31-51), detail:
- 36-39 `generate_bilinear`: KEEP (any-range coupling).
- 43-51 defines `fc` = `Fermionic_Chain(4)` with t=1, V=2; this `fc` is the one later pages silently assume (ground-state.md 117, correlators.md 12).

Operators (53-69): all REFERENCE.
- 55-60 `simplify`, `is_hermitian` one-sided answer, `sc.is_hermitian(A)` numerical check: internals of the canonical form. CUT or MOVE to an API page.
- 62-66 `toMPO`, MPO algebra, `(Sz[0]*Hmpo*Hmpo).trace()` moments: REFERENCE. MOVE.
- 67-69 `get_full_matrix`: REFERENCE, small; could stay as one line.

States and operators (71-119): all REFERENCE.
- 79-94 table of 16 rows (overlap, aMb, applyoperator, applyinverse, exponential, summps, mps_sum, scale_mps, trace, inverse_trace, operator_norm, is_zero_operator, dot/norm, normalize, get_conjugate, hadamard_product, elementwise_map): uses `wf = sc.get_gs()` (74), which is introduced on the next page.
- 96-98 "A state remembers the backend ... Give `mode="ED"` to `overlap` and `aMb`": REFERENCE, KEEP somewhere (wrong numbers otherwise).
- 98-108 `exponential` needs Hermitian/anti-Hermitian; `applyinverse` solver choice (sweeps on python for non-Hermitian A, BiCGSTAB otherwise, `inverse_solver`, `inverse_nsweeps`): REFERENCE internals; mentions the resolvent z-H, non-Hermitian A, conserved sector. CUT or MOVE to an advanced/API page.
- 110-119 elementwise products by recursive sketched interpolation (arXiv:2602.17974), `method="direct"`, fermion sign caveat: REFERENCE; the only user is the participation entropy (entanglement.md 116). MOVE there or to an API page.

Sums of states kept as a list (121-168): REFERENCE/NUMERICS.
- 137-145 code uses `sc.get_excited_states(n=3)` (excited-states.md, three pages later), `h`, and an undefined `s2`.
- 147-150 "On 10 spins with `maxm=8` the contracted state has lost about 1e-5": measurement, CUT.
- 152-157 cancellation loss estimate and fallback to the exact sum: internals.
- 159-168 keyword catalogue (`coefs`, `tol`, `info=True`, `contract(method=...)` with backend-specific names and exception types): REFERENCE, CUT or MOVE.

This page is what the author means by "getting started gives too many details about operators": 116 of its 168 lines (53-168) are REFERENCE.

---

## 4. ground-state.md (Ground state / Ground state), 241 lines, the approved model

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-13 | 13 | (intro) | defines `sc`, `h`, `n=20` Heisenberg chain | PHYSICS (setup) |
| 15-68 | 54 | Ground-state energy | what is E0 and how accurate is it in maxm | PHYSICS |
| 70-108 | 39 | Expectation values | what is <O> in the ground state or in another state | PHYSICS |
| 110-146 | 37 | Static correlators | how do two-point correlations decay, what is S(q) | PHYSICS |
| 148-165 | 18 | Energy fluctuation | how close is the state to an eigenstate, is maxm enough | NUMERICS (accuracy check) |
| 167-241 | 75 | Fixed particle number or fixed magnetization | what is the ground state at fixed N or S^z, the charge gap, the magnetization curve | PHYSICS |

Ground-state energy (15-68), detail:
- 27-29 "DMRG finds this minimum within MPS of bond dimension `sc.maxm` ... upper bound": KEEP.
- 31-33 `sc.maxm`: KEEP.
- 34-39 `sc.nsweeps`, the convergence warning, "`sc.gs_certificate` holds the numbers": KEEP the warning, CUT `gs_certificate` (36-37).
- 40-42 `sc.dmrg_method = "CBE"`: NUMERICS, MOVE to solver.md (already there, 45-80).
- 43-44 `gs_energy(maxde=1e-4)`: NUMERICS, KEEP or MOVE to solver.
- 45-46 `mode="ED"`: KEEP.
- 48-50 "The chain stores the ground state. A second call ... returns it without solving again": REFERENCE, duplicate of solver.md 40-43. KEEP one copy.
- 52-68 convergence figure (energy error and delta E vs maxm): NUMERICS figure, KEEP (it is the accuracy statement).

Expectation values (70-108), detail:
- 80 `sc.vev(h, npow=2)`: KEEP.
- 83-87 "With `wf=` ... does not have to be normalized, and a zero state raises `ValueError`": KEEP `wf=`, CUT the ValueError clause (85).
- 86-94 an ED vector as `wf=`: KEEP (it is the check against ED).
- 96-108 profile methods (`get_density`, `get_density_fluctuation`, `get_onsite_pairing`, `get_magnetization`): REFERENCE catalogue, KEEP short.
- 104-108 array shapes 3 x n against n x 3, and "In a conserved S^z sector <S^x>, <S^y> are exactly zero ... returned as zeros": REFERENCE; shape KEEP (a wrong index gives a wrong number), the sector clause CUT (sectors come at line 167).

Static correlators (110-146), detail:
- 117 `cdc = fc.vev(...)` "on a fermionic chain fc": `fc` is not defined on this page (prerequisite: operators.md 43-51).
- 120-123 S(q), neutron and X-ray diffraction, link forward to dynamical-correlators.md: KEEP.
- 125-146 figure (spin-1/2 power law, spin-1 Haldane exponential, xi=6.03): PHYSICS. 133-136 "end sites are spin 1/2 ... ground state is unique": KEEP.

Energy fluctuation (148-165): NUMERICS, all KEEP. It is the accuracy check that `maxde` (43-44) and the figure (52-68) use; it is placed after its first use (39, 44).

Fixed particle number or fixed magnetization (167-241), detail:
- 177 "`fc` is a `Fermionic_Chain` and `hc` a `Spinful_Fermionic_Chain_Native`": `fc` and `hc` not built on the page.
- 186-188 "`Sz` is given in units of 1/2 ... `Nb` for bosons. Parafermion chains have none": KEEP (Sz=2 means S^z=1 changes numbers).
- 190-191 addition spectrum, charge gap E0(N+1)+E0(N-1)-2E0(N): PHYSICS; duplicate of excited-states.md 136-161.
- 192-196 "the size limit is on the dimension of the sector ... two fermions on 30 sites ... faster with DMRG, by about 4 times at n=60": timing, CUT the factor; KEEP the ED sector remark in one clause.
- 198-219 magnetization-curve figure, free-fermion check "within 3e-10": PHYSICS, KEEP (the 3e-10 could go).
- 221-236 operators that change the charge raise; `promote_to_dense()`; `fc.wf0` (internal attribute) in 230; photoemission weight Z_i: REFERENCE with one physics line. KEEP the photoemission weight idea, MOVE the mechanics (promote) to a reference place; `fc.wf0` should be `fc.get_gs()`.
- 238-241 note "Backends": REFERENCE; names METTS and infinite chains, which come 13 and 20 pages later.

Prerequisites: `fc` and `hc` (117, 177); METTS and infinite chains (240-241); dynamical correlators (122-123).

Concepts placed here that a reader meets correctly: maxm, nsweeps, ED. This page has no non-Hermitian material; the non-Hermitian material of the "Ground state" nav group is on solver.md and excited-states.md.

---

## 5. solver.md (Ground state / Controlling the solver), 102 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-7 | 7 | (intro) | what this page controls | REFERENCE |
| 9-43 | 35 | Sweep schedule | how many sweeps, which bond dimension, noise, cutoff, bond ramp | NUMERICS |
| 45-80 | 36 | One-site updates with bond expansion | how to solve a chain of large local dimension cheaply (CBE) | NUMERICS |
| 82-102 | 21 | Several chains | how to copy a chain; lowest eigenvalue of any operator; bandwidth | REFERENCE |

Detail:
- 14-17 `maxm`, `nsweeps`: duplicate of ground-state.md 31-39.
- 18-25 `cutoff`, `noise`: NUMERICS, KEEP (noise is the fix for a stuck solve).
- 26-35 `bond_ramp`, `bond_ramp_start`, `bond_ramp_fraction`, and 32-35 "A first solve in a conserved sector on `itensor_version=3` runs every sweep at `maxm`": internals, CUT 32-35, shorten the ramp to one line.
- 36-37 `verbose`: KEEP.
- 39-43 constructor keywords, caching, `restart()`: REFERENCE; duplicates models.md 90-101 and ground-state.md 48-50.
- 51-53 citation of Gleis, Li, von Delft: KEEP (method credit).
- 70-71 CBE in a sector on python: REFERENCE.
- 73-78 note "Backends": "the excited-state search and the non-Hermitian ground state" raise (77-78): non-Hermitian material in the Ground state group, before non-hermitian.md.
- 89-98 `lowest_eigenvalue`, `bandwidth`; 97-98 links to KPM rescaling (correlator-methods.md, later): REFERENCE.
- 100-102 note: REFERENCE.

---

## 6. starting-states.md (Ground state / Starting states), 198 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-5 | 5 | (intro) | what this page covers | REFERENCE |
| 7-63 | 57 | Starting from a given state | how to start a solve from a chosen state, follow a branch in a scan, measure a trial state | NUMERICS (with PHYSICS 41-57) |
| 65-102 | 38 | Saving a state to a file | how to save a state and read it in a later run | REFERENCE |
| 104-198 | 95 | Free-fermion states | what is the MPS of a Slater determinant or a BdG ground state, and its Gutzwiller projection | PHYSICS |

Starting from a given state (7-63), detail:
- 9-10 random start on v3, python, julia_live: REFERENCE.
- 15-25 scan with `wf0=`, `reconverge=True`: NUMERICS, KEEP.
- 27-39 when a warm start helps and when it is wrong (level crossing of a conserved quantity); "on 16 sites, by 0.1 to 0.2 with 2 or 3 sweeps, and still by 0.03 after 15 sweeps" (37-39): KEEP the rule, CUT the measured numbers; "It does not make the solve faster in the cases we tried" (30-32) is a timing remark, CUT.
- 41-57 `set_initial_wf`, `set_gs`: variational energy of a trial state (Neel energy -(n-1)/4): PHYSICS, KEEP.
- 59-63 `random_mps()`, `get_gs(best=True, n=3)`: NUMERICS, KEEP.

Saving a state to a file (65-102): REFERENCE throughout.
- 85-88 "The KPM dynamical correlator is the exception ... solves once more for the lower edge": internals, CUT; uses KPM before it is defined.
- 90-94 keyword list: REFERENCE.
- 96-102 note: REFERENCE (conserved sector, ED sector, v2).

Free-fermion states (104-198), detail:
- 106-129 Slater determinant from h and nf, Hubbard start: PHYSICS, KEEP. Redefines `n=8`, `fc`, `h` (now a matrix, not an operator: `h` means two different things on two pages).
- 131-135 "The start does not fix the particle number": KEEP.
- 137-143 "up to an error of roughly the square root of `eigval_cutoff`: on a 40-site chain ... 2.6e-5 ... 1.4e-6 ... a test of the MPS machinery": NUMERICS measurements, CUT the numbers and the "test of the machinery" sentence; KEEP the rule "error ~ sqrt(eigval_cutoff)".
- 143-146 Gutzwiller: PHYSICS, KEEP.
- 148-174 BdG Gaussian state, Kitaev chain, Majorana end modes: PHYSICS, KEEP. 172-174 degenerate-ground-state warning: KEEP one clause.
- 176-194 keyword catalogue: `h=`, `nf=`, `delta=`, `cm=` KEEP; `eigval_cutoff` KEEP short; `maxblocksize` (189-190) CUT; `maxm=`, `cutoff=` (191-192) CUT or shorten; `mode="ED"` KEEP.
- 196-198 example paths: REFERENCE.

Prerequisites: `sc`, `h`, `n` of ground-state.md (18, 22); BdG and Kitaev chain appear here for the first time, before topology.md (parity) and superconductors.md; the correlation matrix Lambda appears here before entanglement.md 147.

Duplication: correlation matrix <c^dag_i c_j> (137) = entanglement.md 147-184; the Gaussian-state keywords (176-194) = kondo-screening.md 599-615 (`get_gaussian_basis`). superconductors.md does not use the `delta=` pairing matrix of `get_gaussian_state`; its BCS bath is a Wilson chain with onsite pairing.

---

## 7. excited-states.md (Ground state / Excited states and gaps), 322 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-5 | 5 | (intro) | lists excited states, gaps, degeneracy, non-Hermitian and generalized problems, effective H | REFERENCE |
| 7-77 | 71 | Low-lying spectrum | what are E1, E2, ... and the gap; Haldane gap and edge states | PHYSICS |
| 79-134 | 56 | Ground-state degeneracy | how many states are degenerate with E0, and which are the symmetry-broken states | PHYSICS |
| 136-161 | 26 | Gap to another particle number | what does it cost to add or remove particles | PHYSICS |
| 163-166 | 4 | Non-Hermitian Hamiltonians | (pointer only) | REFERENCE |
| 168-214 | 47 | Spectrum from time evolution | how to get several eigenvalues at once from imaginary-time snapshots (also non-Hermitian, Lindbladian) | NUMERICS |
| 216-240 | 25 | Generalized eigenvalue problem | what is the lowest lambda of H psi = lambda A psi | PHYSICS (niche) |
| 242-322 | 81 | Effective low-energy Hamiltonians | what spin model describes the low-energy manifold (des Cloizeaux) | PHYSICS |

Intro (1-5): line 4 "non-Hermitian and generalized eigenproblems" puts non-Hermitian material in the Ground state group.

Low-lying spectrum (7-77), detail:
- 18-23 multiplets appear once per state, degenerate ground state gives gap zero: KEEP.
- 25-29 penalty method and the variance warning: KEEP in one sentence ("check a warned state with more sweeps, maxm, or ED").
- 29-32 "A state whose variance is above 1e-10 of the squared energy scale of H also warns": threshold internals, CUT.
- 34-36 `n`; "With `mode="ED"`, an `n` larger than the dimension ... raises `ValueError`": CUT the error clause.
- 37-38 `scale` (penalty weight in units of the bandwidth): NUMERICS, CUT or MOVE.
- 39-40 `purify=True`: NUMERICS, KEEP short.
- 47 `s1` "an open spin-1 Heisenberg chain": not built.
- 51-77 Haldane figure from sector energies: PHYSICS, KEEP; uses sectors (ground-state.md 167, earlier: fine).

Ground-state degeneracy (79-134), detail:
- 86-93 the counting formula g: KEEP.
- 95-109 the window w = tol*s, s per site, invariance, w/2 and 2w, 1/L of a critical chain, split degeneracy, variance floor naming maxm, nmax=32: REFERENCE internals, CUT all but "choose `tol` relative to the splitting; a count far from an integer warns".
- 109-110 `mode="ED"`: KEEP.
- 110-112 "For a non-Hermitian H the count is over the real parts ... `dmode="complex"`": non-Hermitian material, MOVE to non-hermitian.md.
- 114-117 `get_gs_manifold`, nmax again: KEEP the call, CUT nmax.
- 117-118 "Here `sc` is an Ising chain": `sc` changes meaning inside the page.
- 120-132 Ising manifold, cat states, off-diagonal magnetization: PHYSICS, KEEP.
- 133-134 link forward to correlator-methods.md (degenerate ground states): prerequisite.

Gap to another particle number (136-161), detail:
- 141-149 H_lambda penalty, doubling lambda up to 4 times the scale, raises: internals, CUT (keep the definition of Delta(d)).
- 155-158 which classes, `d` integer, ValueError: REFERENCE, CUT.
- 158-161 with a sector it solves the sector of N+d: REFERENCE, KEEP one clause.
- Duplication: ground-state.md 190-191 (charge gap from sectors).
- `fc` not defined on this page.

Non-Hermitian Hamiltonians (163-166): pointer to non-hermitian.md. Out of place: non-Hermitian in the Ground state group.

Spectrum from time evolution (168-214), detail:
- 170-178 the method: snapshots of imaginary-time evolution along two contours, diagonalization in their span, arXiv:2509.07709, "where G is a Lindbladian": NUMERICS (it is a solver), with non-Hermitian and Lindblad material before open-systems.md and non-hermitian.md.
- 181 rebuilds `sc` with `itensor_version="python"`.
- 188-192 "res[k] ... is not an error bar: on small chains the true error was 3 to 40 times larger ... agrees with gs_energy() to 1e-5": measurements, CUT the numbers, KEEP "res is not an error bar".
- 192-194 upper bound, two copies of a degenerate level: KEEP.
- 196-209 keyword catalogue (`G`, `nk`, `dt`, `alpha`, `gram_tol`, `exact_residuals`, `mode`): REFERENCE, KEEP nk and dt only.
- 210-214 note "Backends": REFERENCE.
- Prerequisite: imaginary-time evolution (metts.md), Lindbladian (open-systems.md).

Generalized eigenvalue problem (216-240), detail:
- 228-232 "A non-Hermitian H is also accepted ... Not available on v2 ... raises if A is not Hermitian": non-Hermitian material and error behaviour, CUT or MOVE.
- 234-240 the chain stores the generalized eigenstate, `fc.e0`, `fc.lam_generalized`, call `restart()`: REFERENCE, KEEP the warning (later results use this state, a wrong number otherwise).
- 236-237 "with left and right states for a non-Hermitian H": non-Hermitian, MOVE.
- No physics motivation is given for this section (what A is in practice).

Effective low-energy Hamiltonians (242-322), detail:
- 244-272 model space, Loewdin, des Cloizeaux, Hubbard dimer, 4t^2/U: PHYSICS, KEEP.
- 262-263 `fc` described in a comment, with the penalty 20*(N-2)^2.
- 274-278 which function returns what: KEEP short.
- 280-296 keyword catalogue: `n` KEEP, `projector` KEEP (it changes J by 40%), `operators` KEEP short, `tol` CUT, `method` single/full (293-295) CUT or MOVE, `mode` KEEP.
- 301-322 figure: PHYSICS, KEEP.

---

## 8. mean-field.md (Ground state / Mean-field decoupling), 76 lines

No `##` header. Blocks:

| Lines | n | Block | Question it answers | Label |
|---|---|---|---|---|
| 1-32 | 32 | Weiss-field decoupling with a fraction p kept exactly, code, energy constant | what is the self-consistent mean-field magnetization of a spin model | PHYSICS |
| 33-44 | 12 | keyword list | how to converge the self-consistent loop | NUMERICS |
| 46-71 | 26 | figure: Neel order vs p | how does mean-field order disappear as more exchange is kept exactly | PHYSICS |
| 73-76 | 4 | `decompose_spin_hamiltonian` | how to read J and fields from H | REFERENCE |

Detail:
- 28-32 the constant in H_MF so the exchange is not counted twice: KEEP (number).
- 36-38 `m0` staggered for an antiferromagnet: KEEP.
- 39-43 `mix`, `maxerror`, `maxite`, `mixmode` broyden: NUMERICS, shorten.
- 55-58 squares are <H> of the original H, not `gs_energy()`: KEEP.
- Prerequisite: `sc` of ground-state.md (17).

---

## 9. correlators.md (Ground-state properties / Correlators and distributions), 97 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-8 | 8 | (intro) | what is beyond the two-point correlator; pointers | REFERENCE |
| 10-35 | 26 | Four-point correlators | what are <c^dag c c^dag c> and the two-particle density matrix | PHYSICS |
| 37-97 | 61 | Operator distributions | what is the full distribution P(x) of an operator in the ground state (full counting statistics) | PHYSICS |

Four-point correlators (10-35), detail:
- 12 `fc` not defined on the page.
- 21-24 "`ctmode` chooses the method (`"batched"`, `"sweep"`, `"fold"`, `"full"`, `"explicit"`) ...": REFERENCE, CUT.
- 24-26 single four-point correlator via `vev`: KEEP.
- 33-34 import from `dmrgpy.entropytk.correlationentropy`: internal module path, REFERENCE (needed to call it; a public name would be better).

Operator distributions (37-97), detail:
- 48-49 "computed with the kernel polynomial method, as the dynamical correlators": forward reference to dynamical-correlators.md and KPM.
- 57-60 "`delta` ... not calibrated as a broadening, so compare distributions computed with the same `delta`": KEEP (needed to read the curves).
- 60-62 `get_distribution_moments` returns raw Chebyshev moments, no ED: REFERENCE, CUT.
- 62-65 maximum-entropy reconstruction: PHYSICS/NUMERICS, KEEP short or CUT.
- 67-90 figure (Ising magnetization distribution): PHYSICS, KEEP.
- 92-97 "The many-body density of states ... is not a distribution of this kind ... no method for rho(E)": REFERENCE, CUT or one sentence.
- Prerequisite: `sc`, `n` (ground-state.md).

---

## 10. entanglement.md (Ground-state properties / Entanglement), 206 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-5 | 5 | (intro) | defines `wf = sc.get_gs()` | PHYSICS (setup) |
| 7-27 | 21 | Entanglement entropy of a cut | how entangled are the two halves; area law vs log | PHYSICS |
| 29-43 | 15 | Reduced density matrix | what is the state of one site | PHYSICS |
| 45-52 | 8 | Entropy of one site or two sites | how entangled is a site or a pair with the rest | PHYSICS |
| 54-66 | 13 | Mutual information | which sites are correlated | PHYSICS |
| 68-114 | 47 | Central charge | which CFT describes the critical chain | PHYSICS |
| 116-145 | 30 | Participation entropy | how much does the state spread over the computational basis (snapshots) | PHYSICS |
| 147-206 | 60 | Single-particle correlation matrix | how far is the state from a Slater determinant; natural orbitals | PHYSICS |

Detail:
- 26-27 and 42-43 "not available with `mode="ED"`" (twice): REFERENCE, KEEP one clause each or merge.
- 26 "chi >~ e^S": NUMERICS, KEEP (ties entanglement to maxm).
- 50-52 availability (spin-1/2 and spinless only) and the ED calling form `sc.get_site_entropy(wf, i)`: REFERENCE, KEEP short.
- 84-89 the even-odd term and slow convergence of the fit (0.54 at L=20, 0.74 at L=40, -0.63 at 8 sites): NUMERICS, KEEP the rule (needed for a right c), CUT most numbers.
- 126-130 "by recursive sketched interpolation (Meng, Khoo, Li and Stoudenmire, arXiv:2602.17974), whose cost grows as chi^3, against chi^4": REFERENCE/cost, CUT or one clause.
- 137-141 `q`, `maxm` (KEEP: p needs more than psi), `mode="ED"`.
- 143-145 example agreement to 1e-7: CUT.
- 172-174 pointer to correlators.md: KEEP.
- 176-177 `T` at finite temperature with exact eigenstates: REFERENCE, KEEP short (temperature not yet introduced; thermal pages come later).
- 178-180 `operators`: KEEP short.
- 181-184 `dmmode` ("fast", "full", "explicit", "simple"): REFERENCE, CUT.
- Prerequisites: `sc`, `wf` (ground-state.md); `fc` (161 "fc is a fermionic chain with its Hamiltonian set").
- Duplication: the correlation matrix and natural orbitals reappear in starting-states.md 137 (Lambda) and in kondo-screening.md 617-637 (`natural_basis()`, the natural orbitals of the interacting state as an impurity basis).

---

## 11. topology.md (Ground-state properties / Topological invariants), 100 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-2 | 2 | (title) | (no intro) | - |
| 3-52 | 50 | Many-body Berry phase | which dimerized phase is the chain in (quantized Berry phase of a twist) | PHYSICS |
| 54-68 | 15 | Single-particle Berry phase | what is the Zak phase of a Bloch Hamiltonian | PHYSICS (single-particle tool) |
| 70-100 | 31 | Fermion parity | is the ground state even or odd; where does the parity switch | PHYSICS |

Detail:
- 16 `h_of(phi)` assumed, not given; the figure code holds it.
- 31-52 the figure has three panels and the caption of the middle and right ones is in another section (92-100): the reader of Berry phase sees parity panels before parity is introduced.
- 54-68 the single-particle Zak phase works on a Bloch matrix, not on a chain: a post-processing tool (duplication of purpose with post-processing.md).
- 86 `fpmode="iterative"`: REFERENCE, CUT.
- 76-80 Kitaev chain, magnetic impurity in a superconductor: forward to superconductors.md; Kitaev chain already met in starting-states.md 148-174.
- Prerequisite: `fc`.

---

## 12. fidelity.md (Ground-state properties / Fidelity susceptibility), 72 lines

No `##` header. Blocks:

| Lines | n | Block | Question it answers | Label |
|---|---|---|---|---|
| 1-19 | 19 | definition, perturbative formula, code | how fast does the ground state change with a parameter; where is the critical point | PHYSICS |
| 21-36 | 16 | estimators and keywords | which estimator, which finite-difference step | NUMERICS |
| 38-62 | 25 | figure + the degenerate-ordered-side caveat | how does the peak grow and move with n | PHYSICS (56-62 NUMERICS) |
| 64-72 | 9 | figure code | - | - |

Detail:
- 15-16 defines `h0`, `h1`; `n` and `sc` assumed.
- 21-28 default `fmode="derivative"` is not the formula shown; degenerate handling: NUMERICS, KEEP (the number differs from the formula).
- 29-36 `dl`, `n`, `delta`, `mode`: NUMERICS, KEEP `dl`, shorten the rest.
- 56-62 the open chain splitting below `delta` near lambda=0.75, DMRG cannot separate the states: NUMERICS, KEEP one sentence.

---

## 13. dynamical-correlators.md (Dynamics / Dynamical correlators), 263 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-6 | 6 | (intro) | what this page computes | PHYSICS (setup) |
| 8-61 | 54 | The quantity | what is S_AB(omega), the Lehmann density, its sum rule and its broadening | PHYSICS |
| 63-132 | 70 | Dynamical spin structure factor | what do inelastic neutron scattering and spin-flip STM measure; two-spinon continuum | PHYSICS |
| 134-186 | 53 | Single-particle spectral function | what are electron addition and removal spectra (ARPES, inverse photoemission), mu, charge gap | PHYSICS |
| 187-248 | 62 | ### Local density of states | what does STM dI/dV see on a site; CDW gap; Mott gap of the Hubbard chain | PHYSICS |
| 249-263 | 15 | Any pair of operators | how to take the correlator of a bond or any operator | PHYSICS (259-263 REFERENCE) |

The quantity (8-61), detail:
- 13-24 the definition with G^R - G^A, real when M_n real, complex array in general: KEEP (it is the convention of every number returned).
- 26-27 sum rule: KEEP.
- 28-29 "For EX and SECTOR ... the missing weight is the part of the spectrum outside the states kept": method detail, MOVE to correlator-methods.md (forward reference).
- 29-30 "or the state set with `set_gs()`": KEEP short (starting-states.md, earlier).
- 32 uses `sc` of ground-state.md; `n` too (81).
- 44-46 string pairs `name="ZZ", i=0, j=3`, `"XX"`, `"YY"`, `"+-"`, `"cdc"`, `"densitydensity"`: REFERENCE, CUT.
- 48-49 "A `delta` of zero or below raises `ValueError`": CUT.
- 50-51 `submode` default KPM: KEEP.
- 52-54 the list of submodes ED accepts: REFERENCE, CUT or MOVE.
- 56-61 default `es`, `delta` change per method; KPM line width 2 delta at the center and 0.7 of it at low energy, peak 1.5 times a Lorentzian: KEEP (needed to compare peak heights), possibly MOVE to correlator-methods.md next to KPM.

Dynamical spin structure factor (63-132), detail:
- 69-70 "what inelastic spin-flip spectroscopy with an STM measures": KEEP (ties to kondo.md).
- 77-86 S(q,omega) loop over all pairs: KEEP; uses `n`.
- 92-114 figure: PHYSICS. Same figure as index.md 47-64 (duplicate).
- 95-99 standing-wave momenta of an open chain, one KPM run per q: KEEP (it is how the figure is computed; differs from the code 77-86, which uses plane waves).
- 116-128 `get_spin_spectral_function`: KEEP; 124-125 backends and 126-128 cost ("costs about as much as one site ... better choice on a long chain") are REFERENCE/NUMERICS, shorten.
- 118 `nex=20` used before `nex` is defined (correlator-methods.md 205).
- 124 "uses the SECTOR method": forward reference to the next page.
- 129-132 `get_full_SS_correlator`, ED only, averaged over a degenerate manifold: KEEP short.

Single-particle spectral function (134-186), detail:
- 138-146 definition, ARPES and inverse photoemission, LDOS by STM: KEEP.
- 148-149 "`fc` is a `Fermionic_Chain` and `hc` a `Spinful_Fermionic_Chain_Native`": not built; `n` assumed. Same phrase as ground-state.md 177.
- 152 `fc.set_conserved_sector(Nf=n//2)`: uses sectors (ground-state.md, earlier: fine).
- 162-165 mu subtracted, `shift=None`, `info` with charge gap: KEEP mu shift; charge gap duplicates ground-state.md 190-191 and excited-states.md 136-161.
- 165-166 backends: REFERENCE, one clause.
- 170-185 the two halves from `get_dynamical_correlator`: KEEP (the general route), with the frequency origin remark (183-185) KEEP.

Local density of states (187-248), detail:
- 189-192 repeats 143-146 (LDOS = A_ii by STM): duplicate inside the page.
- 197-210 CDW figure: PHYSICS. 206-210 "the 50 states hold 79 per cent ... `info["particle"]["captured"]`": KEEP (missing weight is part of reading the plot), shorten.
- 222-247 Hubbard figure: Mott gap, Lieb-Wu gap, charge gap from sectors: PHYSICS. It is not an LDOS figure; it sits under the LDOS heading. 227-237 two forms of U (particle-hole symmetric vs not): KEEP (changes mu).

Any pair of operators (249-263):
- 251-257 bond operator correlator, `es` from earlier: PHYSICS, KEEP.
- 259-263 pairs given as `sc.toMPO(A)`, which submodes accept them: REFERENCE, CUT or MOVE; depends on operators.md 62-66.

---

## 14. correlator-methods.md (Dynamics / Choosing a correlator method), 253 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-5 | 5 | (intro) | `submode` picks the method | NUMERICS |
| 7-116 | 110 | The methods | which method for which spectrum (KPM, CVM, ROOTN, TD, TDZ, EX, SECTOR, TASK, ED, INV, maxent, CVMimag) | NUMERICS |
| 118-223 | 106 | Keywords of each method | which keyword sets the accuracy of each method | NUMERICS / REFERENCE (catalogue) |
| 225-237 | 13 | Reusing the KPM moments | how to change the kernel without recomputing | REFERENCE |
| 239-248 | 10 | Degenerate ground states | what is computed when the ground state is degenerate (ED) | REFERENCE (one physics rule) |
| 250-253 | 4 | Non-Hermitian Hamiltonians | (pointer) | REFERENCE |

The methods (7-116), detail:
- 9-53 one bullet per method with a when-to-use clause: NUMERICS, KEEP, but shorten each to "what it is, when to use it" (citations of Nocera-Alvarez 21, Cao et al 31-33, Kovalska et al 45-46 KEEP as credit).
- 16-19 `"CVM_explicit"`: KEEP short.
- 48-53 TASK one-site tangent space approximation: KEEP one sentence.
- 54-55 ED, INV: KEEP.
- 56-59 `"maxent"`: duplicate of the maximum-entropy reconstruction of correlators.md 62-65; REFERENCE, KEEP one line or CUT.
- 60-80 `"CVMimag"` (21 lines): Pade continuation, 1e-10 inputs, run-to-run change, "0.4 to 9% ... 16% ... 20 to 30%", two self-checks, `info=True`, `cvm_maxm`, `cvm_weight_tol`: REFERENCE internals and measurements, CUT to one line ("experimental; use CVM_explicit").
- 82-85 the rule of thumb: KEEP (the core of the page).
- 87-108 six-methods figure: NUMERICS, KEEP; 94-96 KPM lines narrower and taller than Lorentzian (duplicate of dynamical-correlators.md 57-61).
- 110-116 code of four submodes: KEEP; uses `es` from the previous page.

Keywords of each method (118-223), per item:
- 120-121 `maxm`, `nsweeps` first: KEEP.
- 123-129 `kpmmaxm` and its doubling-identity warning above 1e-3: KEEP the keyword, CUT the threshold.
- 130-132 `kpm_scale` (do not go below 0.5): KEEP short.
- 133-134 `kpm_n_scale`: KEEP.
- 135-140 `kpm_extrapolate` "On a Heisenberg chain of 10 sites ... within 2 per cent ... at half the cost": NUMERICS, CUT the measurement.
- 141-144 `kpm_extrapolate_mode` ("plain", "1/n", "power", ValueError): REFERENCE, CUT.
- 145-151 `kernel=` jackson, lorentz, plain, hodc (arXiv:2512.03149), `hodc_order`, `hodc_eta`: REFERENCE, KEEP jackson vs hodc in one line.
- 152-160 `kpm_energy_truncate` (Holzner et al), `kpm_truncate_dK`, `kpm_truncate_nsweeps`, `kpm_truncate_threshold`, experimental: REFERENCE, CUT or MOVE to an advanced block.
- 161-164 `cvm_maxm`: KEEP.
- 165-167 `cvm_tol`: KEEP short.
- 168-173 `cvm_weight_tol`, not a bound, `info=True`: REFERENCE, shorten.
- 174-185 `cvm_solver="variational"` (Jeckelmann DDMRG), experimental, lower bound, ValueError: REFERENCE, CUT or MOVE.
- 186-190 `inverse_nsweeps` for CVM_explicit; julia_live and sector go through `applyinverse` (operators.md 101-108): REFERENCE, CUT.
- 191-193 `N`, `nkry` (ROOTN): KEEP.
- 194-196 `dt`, `damping_periods`: KEEP.
- 197-201 `damping`, `predict` (linear prediction): KEEP `predict` short, CUT window names.
- 202-204 `alpha0`, `n_max` (TDZ): KEEP short.
- 205-209 `nex`, `return_poles`, `info["captured"]`, warning below 0.9: KEEP.
- 210-223 `nkry` (TASK), `info["omega"]`, `["weight"]`, `["elastic"]`, `["variance"]` (two-site variance P^{2perp}), `["missing_weight"]` with the Majorana mixed-parity case, warning above 1e-6: KEEP the error bar idea in two lines, CUT the rest.

Reusing the KPM moments (225-237): REFERENCE (cost saving; uses `kpmdmrg` module directly). CUT or MOVE to post-processing.md.

Degenerate ground states (239-248): ED averages over states below `dex`, jumps in a scan, use `T=0.01`: REFERENCE with a physics rule; forward reference to thermal-averages.md (finite temperature, next group). Also linked from excited-states.md 133-134 (backward link from an earlier page into this one).

Non-Hermitian Hamiltonians (250-253): pointer to non-hermitian.md.

---

## 15. real-time.md (Dynamics / Real-time evolution), 133 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-57 | 57 | (intro) | how does an observable evolve after a global quench; light cone | PHYSICS |
| 59-76 | 18 | Local quench | how does a local excitation (spin flip, added electron) spread | PHYSICS |
| 78-85 | 8 | Evolved states | how to get the states themselves; return amplitude | REFERENCE |
| 87-90 | 4 | Non-Hermitian quench | (pointer) | REFERENCE |
| 92-133 | 42 | Choosing the propagator | which time-evolution algorithm (TDVP, TDVP_GSE, TDVP_CBE, TEBD, AUTO, MPO) | NUMERICS |

Intro (1-57), detail:
- 7-9 `h0`, `h1` "two Hamiltonians of the chain `sc`": not built; fidelity.md 15-16 uses the same names for the Ising coupling and the transverse field (two meanings).
- 23-29 keywords: `nt`, `dt`, `wf`, `mode="ED"` KEEP; `h` (27) and `return_wf` (29) REFERENCE, KEEP short.
- 31-34 accuracy set by `maxm` and `dt`, entanglement growth sets the maximum time: NUMERICS, KEEP.
- 36-57 light-cone figure, TDVP vs free fermions to 1e-4: PHYSICS, KEEP. Line 42 names TDVP before the propagator section (92) defines it.

Local quench (59-76): PHYSICS; 75-76 "A is applied as it is, so the state is not normalized": KEEP (changes the number).

Evolved states (78-85): REFERENCE. `sc.exponential(-1j*t*h, wf)` duplicates operators.md 99-100. "`evolve_WF` applies e^{+iht}, so pass `-h`" (83-84): KEEP (a sign that changes the result). Module name `timeevolution` differs from `timedependent` of 12 and 71.

Non-Hermitian quench (87-90): pointer to non-hermitian.md.

Choosing the propagator (92-133), detail:
- 96-98 TDVP default, MPO on v2: KEEP short.
- 99-105 TDVP_GSE (Yang and White) with `tdvp_gse_sweeps`, `tdvp_gse_krylov_order`, `tdvp_gse_cutoff`: KEEP the when-to-use, CUT the three settings.
- 106-117 TDVP_CBE (Li, Gleis, von Delft), `cbe_delta`, backends: KEEP the when-to-use, CUT backends; duplicates the CBE explanation of solver.md 47-57 and its `cbe_delta` (67-68).
- 118-121 TEBD, nearest-neighbour only, native vs interleaved Hubbard: KEEP (a wrong choice raises).
- 122-126 AUTO, MPO: KEEP short.
- 132-133 the same propagator in TD and TDZ: KEEP (backward link to correlator-methods.md).

---

## 16. thermal-averages.md (Finite temperature / Thermal averages), 42 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-18 | 18 | (intro) | what is a thermal average, which of three methods gives what | PHYSICS (with a method map) |
| 20-42 | 23 | Exact diagonalization | what are <O>_T, the thermal correlation matrix and the thermal dynamical correlator of a small chain | PHYSICS / REFERENCE |

Exact diagonalization (20-42), detail:
- 24 `sc` "a short chain, `n` of about 10 sites".
- 28 `get_correlation_matrix(T=0.5, operators=...)`: defined in entanglement.md 176-180 (earlier: fine).
- 29-30 thermal dynamical correlator: uses dynamical-correlators.md (earlier: fine).
- 33-34 "The default `vev` on a DMRG chain raises at `T>0`": REFERENCE, KEEP one clause.
- 34-39 the 2000-state limit, `n=` lowest states, error on a large Boltzmann weight, block by block by S_z or N, "12 spins 1/2 take a few seconds": REFERENCE and timing; KEEP the size limit, CUT the timing.
- 39-42 ED reference for `metts_dynamical_correlator`: forward reference to metts.md (two pages on).

---

## 17. purification.md (Finite temperature / Purification), 78 lines

No `##` header. Blocks:

| Lines | n | Block | Question it answers | Label |
|---|---|---|---|---|
| 1-13 | 13 | ancilla construction, e^{-beta H/2} | how is rho(T) a pure state on a doubled chain | PHYSICS |
| 15-25 | 11 | code (`Thermal_Spin_Chain`, `tc.MBChain.vev`) | how to get the thermal energy and a thermal correlator | PHYSICS |
| 27-34 | 8 | `tc.MBChain`, dynamical correlator not thermal, T=0, re-call `get_gs()`, accuracy 1e-6 | how to read the purified state | REFERENCE |
| 36-54 | 19 | keywords `anneal_step`, `anneal_order`, `anneal_method`, `anneal_options`, `MBChain.maxm` | how accurate is the imaginary-time step | NUMERICS / REFERENCE |
| 56 | 1 | example path | - | REFERENCE |
| 58-78 | 21 | specific-heat figure | what is C(T) of the Heisenberg chain, where is its maximum | PHYSICS |

Detail:
- 16-25 redefines `n=6` and `h` on `tc`.
- 29-31 "A dynamical correlator on `tc.MBChain` is not the thermal one": KEEP (wrong number otherwise).
- 31-33 call `tc.get_gs()` again after a change of `tc.T`: KEEP (stale result otherwise).
- 33-34 "accurate to about 1e-6 relative at the defaults": NUMERICS, KEEP or CUT.
- 39-48 `anneal_method` default rule (implicit on v3 at T<=0.05 when far fewer solves, on long chains): internals, CUT to "taylor or implicit".
- 49-52 `anneal_options` (order=8, nsteps=2, trapezoid not accurate enough): internals, CUT.
- 41 forward link to metts.md#imaginary-time-evolution (the next page).
- 53-54 `tc.MBChain.maxm`: KEEP.
- 67-68 METTS points of the figure discussed on the next page: forward reference.

---

## 18. metts.md (Finite temperature / METTS and imaginary time), 150 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-6 | 6 | (intro) | imaginary time first, then sampling | - |
| 8-56 | 49 | Imaginary-time evolution | how does e^{-tau H} project a state to the ground state; how is it done on a log grid | NUMERICS (a ground-state and thermal route) |
| 58-150 | 93 | METTS | what are thermal averages and real-time thermal correlators from sampled typical states | PHYSICS (with a long REFERENCE block) |

Imaginary-time evolution (8-56), detail:
- 10-15 projection formula, ground state at long tau, tau=beta/2 for METTS: PHYSICS, KEEP.
- 16-27 log grid of panels (Zima, Stoudenmire, White, Parcollet, Kaye, arXiv:2606.02930), trapezoid rule, one linear solve per step: NUMERICS/REFERENCE internals; KEEP one sentence, CUT the formula.
- 28-29 `h`, `wf` (a Neel state) assumed; Neel built in starting-states.md 44-45.
- 37-43 "reaches tau=1000 in 72 steps ... 5e-12 above E0 ... 1/n^2 ... 2e-3 at n=4": measurements, CUT.
- 45-53 `nsteps`, `tau0`, `order`, `shift`: REFERENCE/NUMERICS; `shift` must be E0 (51-53) KEEP (wrong result otherwise).
- 55-56 backends: REFERENCE.
- Placement: a ground-state route sits inside Finite temperature; it is used earlier by excited-states.md 168-214 (spectrum from imaginary-time snapshots) and by purification.md 39-48.

METTS (58-150), detail:
- 60-66 Stoudenmire and White, Markov chain, collapse, no ancillas: PHYSICS, KEEP.
- 69 defines `T = 0.5` (used again at 145).
- 74-80 statistical error, too small for correlated samples, several operators in one call: KEEP.
- 83-89 `nsamples`, `nwarmup`, `dbeta_half_step`, `basis_ops`, `njobs` (python only): KEEP the first four, `njobs` REFERENCE.
- 90-97 `itime` default rule (TDVP at high T, implicit below T~0.12), `itime_options`: internals, CUT.
- 99-101 backends: REFERENCE.
- 99-138 (40 lines: backends 99-101, then the refusal catalogue 101-137) of the symmetry guard: conserved charges, Z_m symmetries (prod 2S^x, e^{i pi S^z}, S_+^3), weighted symmetries, clock `Proj0`, kinetic constraints (PXP, East chain), "sufficient and not necessary", fermion chains refused, boson parity: REFERENCE internals, CUT. KEEP one sentence: "METTS is for spin chains; a fermion chain raises, map it to spins by Jordan-Wigner" (129-132), and "a basis that cannot leave a conserved sector is refused".
- 139-150 real-time thermal correlators C_AB(t) (arXiv:2405.18484), time domain only: PHYSICS, KEEP.

---

## 19. kondo.md (Impurities and STM / STM spectra), 392 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-22 | 22 | (intro) | what dI/dV does an STM tip measure above a spin; Ternes perturbation theory | PHYSICS |
| 24-36 | 13 | Second order | where are the inelastic steps (IETS) and what sets them | PHYSICS |
| 38-95 | 58 | Third order | what gives the zero-bias Kondo peak and the bias asymmetry | PHYSICS |
| 97-166 | 70 | Leading logs | what happens beyond third order near zero bias, up to T_K | PHYSICS (with 40 lines of REFERENCE/NUMERICS) |
| 168-266 | 99 | ED and DMRG | how to get the spectrum of a longer chain at T=0 or low T (two-time route, TASK) | NUMERICS |
| 268-317 | 50 | Larger clusters at finite temperature | how to reach 8 to 12 spins at T>0 (KRYLOV route) | NUMERICS |
| 319-360 | 42 | Hubbard chains | how do charge fluctuations change the spectrum; Hubbard vs Heisenberg | PHYSICS |
| 362-392 | 31 | Orbital-resolved IETS of a magnetic atom | which d orbital under the tip sees which spin-flip and cotunneling lines | PHYSICS |

Intro (1-22): defines `sc` (one spin 1/2), `eV`, `muB`, `g`, `B`; H in eV, T in kelvin. KEEP. 21-22 link to ESR (next page): KEEP.

Third order (38-95), detail:
- 49-51 the paper's numbers 1.13 and 1.39: KEEP as the validation (one clause).
- 51-57 "In a field the code departs from the paper in one place: the exchange diagram ... eq. 25 ... differ by 5 to 20 per cent": KEEP one sentence (a reader comparing with the paper needs it), CUT the measurement.
- 59-68 keywords `site`, `Jrho_s` (sign convention), `U`, `T` + `kB`, `omega0`, `Gamma0`, `T0`, `order`: KEEP (all change the numbers).
- 70-95 figure (Fe on Cu2N, S=1/2 Kondo peak, DMRG vs ED 0.5%): PHYSICS, KEEP. 83-85 points to "ED and DMRG" below (forward, same page).

Leading logs (97-166), detail:
- 99-108 RG resummation, citations Rosch et al: KEEP.
- 108-109 to first order this is `order=3`: KEEP.
- 109-117 "At T>0 the cutoff of each logarithm is averaged ... `mem_gb=4` ... `sz_blocks=False`": REFERENCE internals and memory, CUT.
- 126-129 numbers against third order: KEEP one, CUT the rest.
- 129-134 fails at T_K, NaN with a warning, steps stay at bare energies: KEEP (a reader must know where it fails). T_K is used before it is defined (kondo-screening.md, superconductors.md).
- 135-136 "derivation ... in `docs/new_methods/kondo_leading_log/` in the repository": REFERENCE, CUT.
- 138-153 `e_cut`: NUMERICS; 144-151 how the check is estimated (second order between kept states): CUT; 151-153 Hubbard measurement (924 states, 363 kept, 2e-5): CUT.
- 155-166 note "Backends": ED only; JAX GPU recipe, 110 GB for 13 spins, `XLA_PYTHON_CLIENT_MEM_FRACTION`, `dmrgpy.algebra.algebra.maxsize`: REFERENCE, MOVE to performance.md (GPU) or CUT.

ED and DMRG (168-266), detail:
- 170-178 ED needs every eigenstate; DMRG at T=0 from the dynamical correlator and a real-time three-point function; backends, at least 3 sites: KEEP the first two clauses.
- 183-195 two-time KPM route with `dt2`, `n_t2_half`, `dtau`, `n_tau_half`: NUMERICS; the default on v3, python, julia_live is TASK (216), so this route is the v2 path. MOVE or CUT.
- 197-214 keywords with no default (`es` grid rules, `delta`, `submode`, the time grids "wrong result without any error", `n_gs`): REFERENCE; KEEP `n_gs` (degenerate ground state averaging changes the number), the rest goes with the route.
- 216-234 TASK route: KEEP; 230-234 exact when maxm holds the space, `nkry`: KEEP.
- 236-241 unconverged steps on long chains, warning: KEEP one sentence.
- 243-261 T>0 with TASK: tip and substrate broadening, raises above Boltzmann 1e-3, thermal width 5.4 k_B T: KEEP the validity rule, CUT the rest.
- 263-266 examples, one tip site only: KEEP the limitation.

Larger clusters at finite temperature (268-317), detail:
- 270-279 ED limit about 12 spins with S_z, Krylov space from S_a|i>: KEEP short.
- 296-298 "differ by about 1e-8 of the peak at 1 K": CUT.
- 300-314 `nkry` KEEP, `p_cut` KEEP short, `su2` (305-308) REFERENCE CUT, `tol` (309-314) REFERENCE CUT.
- 316-317 no `order="LL"` with KRYLOV: KEEP.

Hubbard chains (319-360), detail:
- 321-347 electron spin of a site, 4t^2/U mapping, code: PHYSICS, KEEP. Same mapping as excited-states.md 257-259 (duplicate physics).
- 348-352 Nf sector exact at T=0, canonical at T>0, Sz sector raises: KEEP short (wrong ensemble otherwise).
- 352-355 "Use `Spinful_Fermionic_Chain_Native` ... less accurate in our tests": REFERENCE, KEEP one clause; same choice as models.md 27-30, which says the opposite default ("Spinful_Fermionic_Chain is the default choice").
- 355-360 (t/U)^2 convergence: KEEP.

Orbital-resolved IETS (362-392): PHYSICS. `dmrgpy.atom`, d orbitals, crystal field, SOC. 389-391 link to correlator-methods.md "Degenerate ground states" for `dex` and `T`: KEEP.

---

## 20. esr-stm.md (Impurities and STM / ESR-STM spectra), 210 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-26 | 26 | (intro) | what is ESR-STM; a single spin line | PHYSICS |
| 28-69 | 42 | The signal | what are the drive, the readout, the rate equation, Korringa relaxation; how ESR-STM differs from IETS | PHYSICS |
| 71-116 | 46 | Saturation and the homodyne part | how does the line saturate and broaden; what is the asymmetric homodyne part | PHYSICS (92-116 REFERENCE) |
| 118-150 | 33 | Coupled spins | which many-body transitions appear for a dimer, and why one is seen only through the homodyne part | PHYSICS |
| 152-210 | 59 | ED and DMRG | how many states are needed, when DMRG is the right route | NUMERICS |

Detail:
- 14 `h = 4.135667696e-6` is the Planck constant here; everywhere else `h` is the Hamiltonian (name clash).
- 25-26 "`get_esr_spectrum` is experimental": KEEP one clause.
- 54-58 contrast with IETS (kondo.md): KEEP (the move "define by contrast").
- 79-80 numbers of the saturated line: KEEP short.
- 92-97 homodyne cut at 30 widths with a smooth cut from 15, background not computed: REFERENCE, CUT to "the far background is not computed".
- 99-116 keyword catalogue: `tip`, `site`, `T`, `T1`, `T2`, `f_ref` (required), `rabi`, `vrf_over_vdc`, `phase` KEEP; `drive`, `detection` KEEP short; `site_weights` (113-115) REFERENCE; `h`, `kB` units (116) KEEP.
- 136-146 the poles fields; Bae et al. singlet-triplet: PHYSICS, KEEP.
- 148-150 degenerate coupled levels raise at zero field: KEEP one sentence.
- 154-157 ED up to 2000 states, DMRG from `nstates` lowest states: KEEP.
- 166 `sc.maxm, sc.nsweeps = 64, 20`; 168 `p_cut`.
- 173-187 which states are needed, warns, raises with `nstates=8`, gapped vs gapless: KEEP the rule (DMRG for a window with few states), CUT the mechanism.
- 189-207 keywords `mode`, `nstates`, `p_cut` KEEP; `submode="KRYLOV"` (196-202) REFERENCE, shorten; `method="floquet"` (203-207) REFERENCE, KEEP one line as the reference method.
- Duplication: the section title "ED and DMRG" and the KRYLOV idea repeat kondo.md 168 and 268.

---

## 21. kondo-screening.md (Impurities and STM / Kondo screening and Wilson chains), 642 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-6 | 6 | (intro) | what this page covers | - |
| 8-80 | 73 | Kondo screening on a Wilson chain | is the impurity spin screened, and by which electrons (M_imp, M_n, Schmidt) | PHYSICS |
| 81-171 | 91 | ### The Kondo cloud along a real-space lead | how far from the impurity is the spin screened (Sigma(x), xi_a) | PHYSICS |
| 172-202 | 31 | ### The Wilson chain keywords | how long, which Lambda, which maxm, which basis | NUMERICS |
| 203-296 | 94 | Open Wilson chains | how to keep the static shift of the dropped bath modes (mass flow), spin-boson model | PHYSICS |
| 297-403 | 107 | The Kondo resonance by NRG | what is the Kondo resonance A(omega) of a spin or a chain on a metal, at any T | PHYSICS + NUMERICS |
| 404-541 | 138 | A cluster of orbitals by NRG | what is dI/dV above an orbital of an interacting cluster on a metal | PHYSICS + REFERENCE |
| 542-642 | 101 | A basis for impurity models | which single-particle basis makes the impurity ground state cheap for DMRG | NUMERICS |

Kondo screening on a Wilson chain (8-80), detail:
- 10-12 "We now ask a different question": the page opens a new thread with no link to STM; Stocker and Zilberberg citation: KEEP.
- 14-31 Anderson impurity, Wilson chain, M_imp, M_n, M_env: PHYSICS, KEEP.
- 49-58 results, Gamma, T_K ~ 0.017 U: KEEP; T_K appears here with a number but no definition.
- 60-67 two levels, SU(4): PHYSICS, KEEP.
- 69-79 `basis="gaussian"`, `reference_level` Hartree level, "the best reference is not settled": NUMERICS/REFERENCE; forward reference to 542. MOVE to the basis section.

The Kondo cloud (81-171), detail:
- 83-117 Holzner et al., Sigma(x), xi_a, T_K formula (113-115), 6.7 t/T_K: PHYSICS, KEEP. T_K defined here by a formula; superconductors.md 256-285 defines two other T_K.
- 130-141 numbers against the paper: KEEP the scaling 1/T_K, CUT the list.
- 143-166 keywords: `L` even KEEP; `Gamma`, `U`, `ed` KEEP; `half_filling` KEEP, CUT 150-151 ("On python this sector converged here for leads up to 30 sites, not at 40"); `B`, `connected` KEEP short; `imp` (159-161) mentions `ysr.kondo_chain` with S>1/2, defined on superconductors.md (next page): prerequisite; `maxm` (162-166) KEEP rule, CUT the measured numbers.
- 168-170 scaling collapses, example: REFERENCE.

The Wilson chain keywords (172-202): NUMERICS. Placed after the cloud subsection but documents the code of 40-47 (ordering problem).
- 174-177 `n` odd: KEEP (an even n gives a wrong unscreened answer).
- 184-188 `maxm` 100 or more, symmetry breaking looks like an unscreened moment: KEEP.
- 189-196 `basis`, `reference_level` with measurements "about a factor 2 at Lambda=2, none at Lambda=4 on 21 sites": CUT the measurements, MOVE to the basis section.
- 198-201 `mode="ED"`, `get_kondo_screening(imp=..., bath=...)` on any spinful chain: KEEP.

Open Wilson chains (203-296), detail:
- 205-235 Bruognolo et al., mass flow, continued fraction, C0/C1/C2: PHYSICS, KEEP.
- 237-250 code with `open_wilson_chain`, `chain_green`, `spin_boson_chain`, `bc.x_imp`: KEEP.
- 252-256 exact value -3.5, arrays `owc.eps`, `owc.tS`, `owc.tF`, `owc.dF`, `owc.dS`, `bath_spectrum`: KEEP the check, the array list is REFERENCE.
- 258-270 spin-boson, oscillator chain, exact 2 vs 1.67 and 1.93: PHYSICS, KEEP short. A bosonic bath model appears inside a Kondo page.
- 272-287 keywords: `n`, `Lambda`, `band`, `dos`, `kind` KEEP; 279-281 factor Lambda^{1/2} in `anderson_chain` KEEP (units); `nsub` (282-284) REFERENCE; `maxnb` KEEP short.
- 288-295 what is neglected: KEEP (honest approximation).

The Kondo resonance by NRG (297-403), detail:
- 299-301 "TASK resolves the spectrum of a Wilson chain only down to about a third of T_K": KEEP (the reason for NRG).
- 305-308 "The quantity is the same A(omega) as in A magnetic atom on a superconductor ... for a spin or a chain of spins on a normal metal (`ysr.kondo_chain` or `ysr.spin_chain_on_metal`)": forward references to superconductors.md and spin-chains-metal.md, the next two pages. The quantity A(omega) of this section is defined only there.
- 308-312 T-matrix unitary value, experimental: KEEP.
- 314-325 code with `ysr.lambda_factor`, `fc.dos_factor` (explained only on superconductors.md 182-186, 385): prerequisite.
- 327-341 `head="exact"` vs `head="dmrg"`, seven spins, "2% of the peak", "300 to 400 states (m=5 or 6, fc.maxm=512)": NUMERICS; KEEP the two routes, CUT the measurements.
- 343-352 code `spin_chain_on_metal` with keep=1600 (prerequisite: spin-chains-metal.md).
- 354-358 lowest doublet alone gives a resonance 42 times narrower: KEEP (physics warning).
- 360-399 keywords: `head`, `nz`, `keep`, `T` + `tip_fermi`, `m` KEEP short; `symmetric` (375-383) REFERENCE CUT; `su2` (384-388) REFERENCE CUT; `nkry` (389-393) KEEP short; `join` (394-398) REFERENCE CUT; `b`, `omega0` "as in `zaverage`" (399) prerequisite (superconductors.md 357-386).

A cluster of orbitals by NRG (404-541), detail:
- 406-430 cluster H, A_u(omega), dI/dV with -f', doublet vs singlet: PHYSICS, KEEP.
- 432-458 first route: dense Fock matrices built by hand with Kronecker products (`nrgspectral.dense_cluster_blocks`, `fermion_impurity_shell`, `impurity_didv`): REFERENCE-heavy code, 27 lines; CUT or MOVE to an advanced page.
- 460-470 why the second route: KEEP short.
- 471-498 second route `nrgclustermps.cluster_didv` with a function or a chain: KEEP the chain form (486-498), CUT one of the two.
- 500-504 agreement, backends, real H: KEEP short.
- 506-540 keyword catalogue (35 lines): `v`, `tips`, `mu`, `keep`, `nz`, `b`, `T` KEEP; `keep0`, `maxm`, `starts`, `sector`, `k0`, `nh`, `info`, `device="torch"`, `didv_from_twists` REFERENCE (CUT or MOVE).

A basis for impurity models (542-642), detail:
- 544-560 Gaussian basis by the circuit of the resonant level model (Wu et al): NUMERICS, KEEP; backward link to starting-states.md "Free-fermion states" (fine).
- 561-577 code: rebuilds `n=32`, `fc`, `h` (a matrix), `H` (the operator): same naming as starting-states.md 114-128 (`h` matrix, `H` operator) but opposite to the rest of the guide (`h` operator).
- 579-597 exactness, measured gains "1e-4 ... 5e-3 at maxm=64 ... 34 instead of 6 ... factor 2", attributes `fc.gaussian_basis`, `fc.site_hamiltonian`, `basis.occupations`: KEEP exactness and the cost trade (MPO grows), CUT the numbers, attributes are REFERENCE.
- 599-615 keywords `h=`, `nf=`, `cm=`, `fixed=` KEEP; `eigval_cutoff`, `maxblocksize` (612-615) REFERENCE.
- 617-637 `natural_basis()`, measured gains: NUMERICS, KEEP the idea, CUT the numbers.
- Duplication: `get_gaussian_state` keywords (starting-states.md 176-194); natural orbitals (entanglement.md 147-172).

---

## 22. superconductors.md (Impurities and STM / Superconducting substrates), 676 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-7 | 7 | (intro) | what this page covers | - |
| 9-97 | 89 | Spin excitations on a superconductor | where do IETS peaks sit with a superconducting sample and tip; how does the gap protect an excited spin | PHYSICS |
| 98-213 | 116 | A magnetic atom on a superconductor | when does a spin bind a YSR state, and where is the singlet-doublet transition; what dI/dV shows | PHYSICS |
| 214-255 | 42 | ### The mesh of the band | where should each Wilson level sit, and what is A_Lambda | NUMERICS |
| 256-285 | 30 | ### Two Kondo temperatures | how is T_K read (Wilson, crossing, local) and how much do they differ | PHYSICS + NUMERICS |
| 286-322 | 37 | ### Higher spin and magnetic anisotropy | how do S>1/2 and D_z split the YSR peak; renormalized anisotropy | PHYSICS |
| 323-356 | 34 | ### Scans over the gap and the anisotropy | how to scan Delta and bisect Delta_c cheaply | NUMERICS |
| 357-386 | 30 | ### The continuum above the gap | how to get a smooth coherence peak from a discrete chain (z-averaging) | NUMERICS (377 PHYSICS) |
| 387-484 | 98 | ### The width and height of a YSR peak | why the YSR peak has a width and saturates (Andreev reflection); parity mixtures; tangent-space padding | PHYSICS (387-427) + NUMERICS/REFERENCE (429-483) |
| 485-603 | 119 | Several magnetic atoms: the surrogate bath | how do two or more YSR atoms hybridize; YSR band; when the surrogate holds | PHYSICS |
| 604-676 | 73 | A spin chain on a superconducting island | how does an island screen the end spin of a chain; resonances inside the island gap | PHYSICS |

Spin excitations on a superconductor (9-97), detail:
- 13-14 builds on kondo.md "Second order": fine (earlier page).
- 49-61 Fe-OEP-Cl on Pb (Heinrich et al.): PHYSICS, KEEP.
- 63-77 relaxation rate with coherence factor, `substrate_relaxation_rates`: PHYSICS, KEEP.
- 79-85 what is left out: KEEP.
- 87-96 keywords: `Delta_s`, `Delta_t`, `gamma`, `T`, `U` KEEP; `de` (95-96) REFERENCE.

A magnetic atom on a superconductor (98-213), detail:
- 108-112 BCS Wilson chain with local pairing, backward link to kondo-screening.md: fine.
- 116 Delta_c ~ 3.7 T_K: KEEP; T_K not yet defined (it is at 256).
- 135-148 Delta_c/T_K = 3.94, 3.7, 3.83, 4.4, 5.0, 29%, 0.7%, two meshes: NUMERICS and comparison history, CUT to one sentence, MOVE to "Two Kondo temperatures".
- 150-164 composite tunneling vertex X, dI/dV: PHYSICS, KEEP ("the composite tunneling operator of the Kondo section" (150-151) points to kondo.md, where it is not called that).
- 175-180 4-site chain, `tip_convolution`: KEEP short.
- 182-186 `J*ysr.lambda_factor(Lambda)`, `fc.dos_factor`, rho = 1/(2D): KEEP (factor 1.155 in J otherwise).
- 187-189 `mesh`: forward to the next subsection.
- 190-194 `Delta` and `fc.reaches_gap`, `Lambda`, `n`: KEEP.
- 197-203 `delta`, `nrestart`: KEEP short.
- 205-208 maxm convergence numbers (5e-7, 2e-10): CUT.
- 208-212 widths not computed: KEEP.

The mesh of the band (214-255): NUMERICS. 216-222 A_Lambda and Zitko-Pruschke formulas; 224-239 code and numbers; 241-251 zp mesh numbers (4.26e-5, 1.08e-5, 23%, 3.94, 3.95, 4.40, 4.41): REFERENCE/measurement, CUT most. 253-254 `mesh`, `z` keywords: KEEP (duplicate of 187-189).

Two Kondo temperatures (256-285): PHYSICS (the definitions of T_K, chi_loc, chi_imp, and why chi_imp needs the spectrum) KEEP 258-264; NRG thermodynamics code (266-274) KEEP; numbers 276 CUT most; keywords 278-284 REFERENCE (`beta_bar`, `window`). Duplication: T_K of kondo-screening.md 113-115 (Haldane formula), and Wilson's T_K quoted at kondo-screening.md 322.

Higher spin and magnetic anisotropy (286-322): PHYSICS. 310 ratios against NRG KEEP short; 312 renormalized anisotropy KEEP; 314-319 keywords KEEP short (`sectors`, `observables` REFERENCE); 321 maxm convergence numbers CUT.

Scans over the gap (323-356): NUMERICS (warm-started scans and a bisection; the same idea as starting-states.md 7-39). 348 numbers CUT; 350-355 keywords `nsweeps_warm`, `warm_tol`, `cold_every`, `ratio`, `check_cold` REFERENCE.

The continuum above the gap (357-386): NUMERICS. 359-361 z-averaging and log-Gaussian broadening in xi: KEEP short. 375-377 the chain must reach below Delta; YSR takes weight from the gap edge: KEEP. 379-383 keywords `nz`, `b`, `nkry`, `delta_sub`, `info["subgap"]`. 385 `fc.dos_factor`: KEEP. Duplication: z-averaging, `nz`, `b` also in kondo-screening.md 363-364, 399, 513-514, where it is used before it is explained here.

The width and height of a YSR peak (387-484), detail:
- 387-427 Ruby et al. rate model, I_s and I_a, Andreev, asymmetry inversion, weights normalization: PHYSICS, KEEP.
- 429-449 parity mixture from a random start, false zero-bias peak, `parity=True`, `"auto"` test with w_el > 1e-6 w_tot, `paritystate.parity_ground_state`: NUMERICS/REFERENCE; KEEP the warning and `parity=True`, CUT the auto rule. Placed under "width and height" though it is about every STM spectrum on a superconductor.
- 450-468 `pad_bonds="full"`, `expand_bonds`, `expand_rounds`, numbers 1.1e-3, 1e-8, 1.5e-11: REFERENCE (TASK tangent-space internals), MOVE to correlator-methods.md (TASK) or CUT.
- 470 `rate_parameters` warns, `E_ysr=`: REFERENCE.
- 472-483 keyword catalogue (12 items): REFERENCE; KEEP `gamma_tip`/`gamma_tip_from_GN`, `Gamma1`, `Gamma2`, `T`, `Delta_t`.

Several magnetic atoms (485-603), detail:
- 487-514 Baran, Frost, Paaske surrogate, g(omega) fit: PHYSICS, KEEP.
- 525-541 sectors of S_z as bath parity, dimer singlet, bonding-antibonding splitting needs V: PHYSICS, KEEP.
- 552-557 YSR band on N atoms: KEEP.
- 559-570 `parity=True` again: duplicate of 429-441.
- 572-589 keywords: KEEP `N`, `J`, `V`, `L`, `D`, `t_b`, `J12`, `B`, `spin`; `nkry` numbers KEEP short; `nstates` REFERENCE.
- 591-600 validity (misses Kondo logarithm when D >> Delta): KEEP. 599-600 "Excited states inside a sector need v3 or ED": REFERENCE.

A spin chain on a superconducting island (604-676), detail:
- 606-637 the Hamiltonian, parity splitting by one quasiparticle, `island_energies`: PHYSICS, KEEP.
- 638-649 code with `paritystate.parity_ground_state`: KEEP.
- 651-656 resonances, `island_spin_correlations`: KEEP.
- 658-660 sector solve can stop at the wrong parity: KEEP.
- 662-674 keywords: KEEP; 672-674 nkry numbers CUT.

---

## 23. spin-chains-metal.md (Impurities and STM / Spin chains on a metal), 206 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-52 | 52 | (intro) | how does the STM spectrum depend on which spin of a chain sits on the metal | PHYSICS |
| 54-101 | 48 | Several spins on the metal | how is the exchange of a dimer measured (steps at +-Js) when each spin has its own metal | PHYSICS (82-98 REFERENCE) |
| 103-153 | 51 | A spin chain between two leads | how is each end spin screened in a normal-chain-superconductor junction | PHYSICS (134-151 REFERENCE) |
| 155-206 | 52 | An Anderson level in the chain | what does the spectral function of a charged level in the chain show (Hubbard peaks, Kondo, Friedel) | PHYSICS |

Detail:
- 15-18 uses the composite vertex of superconductors.md (previous page): fine in order, but this is a normal-metal page that depends on the superconductor page.
- 30-37 end spin vs middle spin, singlet vs triplet: PHYSICS, KEEP.
- 38-39 `fc.t_last` is the energy resolution: KEEP.
- 41-50 keywords: KEEP (`JK*ysr.lambda_factor`).
- 82-86 `order` "sides", "comb", "linear": REFERENCE, KEEP one line (cost only).
- 89-93 TASK needs the tip spin first and `order="linear"`, raises otherwise: REFERENCE (a raise, not a wrong number), CUT to one clause.
- 94-98 `expand_bonds`, `expand_rounds`, check against `cvm_solver="variational"`: REFERENCE; uses superconductors.md 462-483 and correlator-methods.md 174-185.
- 100 NRG takes one metal only: KEEP.
- 114-119 no Josephson coupling through exchange: PHYSICS, KEEP.
- 129-132 binding numbers: KEEP.
- 139-141 chain must reach below the gap and the Kondo scale: KEEP.
- 142 `subgap_energies` raises here: REFERENCE.
- 143-147 superconducting lead: ED with CVM only, DMRG routes raise: REFERENCE, KEEP one clause.
- 148-151 `ground_level`: REFERENCE.
- 165-173 Anderson level, Schrieffer-Wolff J_K = 8 t_D^2/U: PHYSICS, KEEP. Duplicates the Anderson impurity of kondo-screening.md 14-18.
- 183-194 NRG route, Friedel sum rule pi Gamma rho_d(0) = 1: PHYSICS, KEEP; duplicates the unitary limit of kondo-screening.md 308-310.
- 196-204 keywords: KEEP; `q` Fano: KEEP.

---

## 24. infinite-chains.md (Infinite chains), 305 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-7 | 7 | (intro) | what is an infinite chain (uniform MPS, no edges) | PHYSICS |
| 9-53 | 45 | Building the Hamiltonian | how is a term written once and repeated in every cell (SzC, SzR, SzL, get_operator) | REFERENCE (needed) |
| 55-115 | 61 | Two solvers | VUMPS or iDMRG, which keywords, how to tell convergence | NUMERICS |
| 117-152 | 36 | Static correlators | what are <O> and <O_0 O_r> in the thermodynamic limit | PHYSICS (131-143 NUMERICS) |
| 154-167 | 14 | Excitations | what is the dispersion E(k) (quasiparticle ansatz) | PHYSICS |
| 169-217 | 49 | Dynamical structure factor | what is S(k,omega) from the single-mode branches | PHYSICS |
| 219-228 | 10 | Local gap estimate | a cheap rough gap from iDMRG | NUMERICS |
| 230-259 | 30 | Dynamical correlators | <O_i(t) O_j> in the infinite chain (KPM on a window, TD with infinite boundaries) | PHYSICS/NUMERICS |
| 261-305 | 45 | Operators on the state, overlaps and sums | how to apply an operator in every cell, the fidelity per site, a sum of states | REFERENCE |

Detail:
- 45-47 J1-J2 at J2=0.4 needs a two-site cell: KEEP (wrong answer otherwise).
- 49-53 fermionic infinite chains, site codes 0 and 1: REFERENCE, KEEP short.
- 66-69 backends: REFERENCE, one clause.
- 71-80 keywords: `maxm` KEEP; "in the ground-state solve only iDMRG reads the cutoff" (72-73) CUT; `maxiter`, `etol` KEEP; `vumps_nrestarts` KEEP; `noise`, `noise_iters` KEEP short.
- 82-92 `converged`, RuntimeWarning, restarts, Neel upper bound, iDMRG dimerization on one-site cells, "Entanglement entropies are not available": KEEP the advice; the dimerization remark is repeated at 131-139 (duplicate inside the page).
- 94-115 energy figure: NUMERICS (convergence in maxm), KEEP.
- 118 the section has no opening sentence (blank line after the header).
- 126-129 energy-from-bond-correlators check of maxm: KEEP.
- 141-143 unconverged VUMPS correlators wrong by 10%: KEEP.
- 145-152 Luttinger power law, e_infinity from r=1: PHYSICS, KEEP.
- 166-167, 188-191 restrictions (vumps only, n_uc 1 or 2, parity-even, backends): REFERENCE, one clause.
- 183-187 single-mode fraction w.sum()/total: KEEP.
- 193-217 TFIM band and spin-1 Haldane gap 0.4098: PHYSICS, KEEP. Duplicates the Haldane gap of excited-states.md 42-77 (finite chains), a good cross-link.
- 219-228 `local_excitation_gap` "10 per cent too high", `window=`: NUMERICS/REFERENCE, CUT or one line.
- 236-243 code uses `np` without import on the page.
- 245-257 `kpm_finite`, `td_dynamical_correlator` (arXiv:1804.09163), "take the real part of Skw": KEEP (convention differs from the finite chain, a wrong number otherwise).
- 263-300 `apply_operator`, `eta`, gauge fixing "4 worked, 8 did not" (288-290, CUT), `overlap` fidelity per site linked to fidelity.md (PHYSICS, KEEP), `summps` and the cat state with no uniform MPS (PHYSICS remark, KEEP short).
- 302-305 the returned chain is not a ground state: REFERENCE.

---

## 25. open-systems.md (Open and non-Hermitian systems / Open systems), 76 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-11 | 11 | (intro) | what is the Lindblad equation; what jump operators describe | PHYSICS |
| 13-76 | 64 | Steady state and dissipative gap | what is the steady state and how fast does a chain relax to it | PHYSICS |

Detail:
- 19-24 vectorized rho on a doubled chain, eigenvalues "from time evolution, as in Excited states": KEEP; depends on excited-states.md 168-214 (`get_krylov_spectrum`), which sits in the Ground state group.
- 46-48 `res[k]` meaning: duplicate of excited-states.md 188-192.
- 48-51 spin current ramp, gap 0.0927 vs ED 0.0926: PHYSICS, KEEP.
- 51-60 "The keywords are those of `get_krylov_spectrum`, with one difference": `dt` KEEP; `substeps` (56-59) REFERENCE CUT; `mode="ED"` KEEP.
- 62-72 conserved sectors, `start=(psi, phi)`: NUMERICS, KEEP short (several steady states otherwise).
- 74-76 note: spin and boson chains on python and v3, no fermions: KEEP one clause.

---

## 26. non-hermitian.md (Open and non-Hermitian systems / Non-Hermitian Hamiltonians), 164 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-8 | 8 | (intro) | what H != H^dagger describes; what this page computes | PHYSICS |
| 10-72 | 63 | Levels and left and right states | which levels have the smallest real part, with their left and right states | PHYSICS + NUMERICS |
| 74-115 | 42 | Excited states | which excited states, how reliable; many-body skin effect | NUMERICS + PHYSICS (figure 92-115) |
| 117-152 | 36 | Real-time evolution | what is the biorthogonal observable of a non-Hermitian quench | PHYSICS (141-152 REFERENCE) |
| 154-164 | 11 | Dynamical correlators | what is <psi_L|A(z)B|psi_R> and which submodes compute it | PHYSICS/REFERENCE |

Detail:
- 3-5 and 12-13: "gain and loss, complex or non-reciprocal hopping" said twice.
- 20-28 how `gs_energy()` works for a non-Hermitian H (imaginary time, small diagonalization, left state with H^dagger): NUMERICS, KEEP two sentences. Imaginary time is taught on metts.md (earlier in nav: fine).
- 28-30 `fc` with a staggered imaginary potential: not built.
- 38-44 `get_nh_levels`, `vectors=True`, symmetry sector caveat: KEEP.
- 46-48 not a variational bound, residual check: KEEP.
- 50-60 `tol`, `ntries`, `nh_gs_method`, `maxm`: NUMERICS, KEEP short; 53-57 the fallback logic between routes: CUT.
- 62-69 note "Backends": REFERENCE.
- 71-72 PT-symmetric XX example: KEEP.
- 76-86 implicitly restarted Arnoldi on MPS, residuals in `excited_residuals`: NUMERICS/REFERENCE, KEEP "check against ED", CUT internals.
- 88-90 `recursive`, `ncv`: REFERENCE.
- 92-115 Hatano-Nelson skin effect figure: PHYSICS, KEEP. The figure file is named `excited-states_nonhermitian` (it came from the excited-states page).
- 119-131 biorthogonal O_LR: PHYSICS, KEEP.
- 133-139 uses `h0`, `h1` of real-time.md (not built).
- 141-152 drift `info["eps"]`, warn above 1e-3, `info["beta"]`, 1e-5, "100 times the drift", TDVP backends, citation Javanmard and Kazemian: REFERENCE/NUMERICS, KEEP one sentence (check by maxm and by halving dt), CUT the rest.
- 156-164 NH KPM (PRL 130, 100401), `E_max`, slow, CVM, CVM_explicit, EX: KEEP short.
- Duplication: imaginary-time projection (metts.md 10-15); excited states and degeneracy for NH (excited-states.md 110-112, 228-237).

---

## 27. cookbook.md (More / Cookbook), 270 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-10 | 10 | (intro) | conventions of the page (`n`, `h + h.get_dagger()`) | REFERENCE |
| 11-191 | 181 | Models (### XXZ 13-25, TFIM 27-38, J1-J2 40-50, DM 52-60, spin-1 62-74, Hubbard 76-91, spinless fermions 93-106, Kitaev 108-126, SSH 128-140, Bose-Hubbard 142-155, Z3 clock 157-169, Kondo lattice 171-190) | what is H of each common model, and its phases | PHYSICS (catalogue) |
| 192-270 | 79 | Recipes (### central charge 194-205, Haldane gap 207-218, Hubbard gaps 220-230, fidelity 232-243, S(q,omega) 245-260, extrapolation 262-270) | short versions of calculations of other pages | REFERENCE (all duplicates) |

Detail:
- 29 and 33: the TFIM formula uses `h` for the field while the code uses `hx` and `h` for the Hamiltonian.
- 37-38 critical point h=J/2 for spin operators, h=J for Pauli: KEEP (a factor 2 that changes numbers); fidelity.md 15-16 and correlators.md 72 use the two conventions.
- 89-91 shifted U puts mu at 0: KEEP (also dynamical-correlators.md 227-237).
- 120-126 Kitaev chain: DMRG returns a superposition, parity -0.06 "on 8 sites in our run": KEEP the warning, CUT the number; duplicate of starting-states.md 172-174 and topology.md 76-80.
- 176-190 Kondo lattice on the mixed chain: duplicate of models.md 31-33.
- Recipes duplicate: central charge = entanglement.md 68-114; Haldane gap = excited-states.md 42-49; Hubbard gaps = excited-states.md 136-161; fidelity = fidelity.md 13-18 (same `h0`, `h1`); S(q,omega) = dynamical-correlators.md 77-86; extrapolation = post-processing.md 3-6. `Ls`, `e_per_site` (269) undefined.

---

## 28. post-processing.md (More / Post-processing tools), 38 lines

No `##` header. Blocks:

| Lines | n | Block | Question it answers | Label |
|---|---|---|---|---|
| 1-6 | 6 | `extrapolate.size_extrapolation` | what is the value at L -> infinity | REFERENCE (tool) |
| 8-28 | 21 | extrapolation figure | how well does a 1/L fit recover the Bethe-ansatz energy | PHYSICS |
| 29-38 | 10 | `functionfit.fit`, `analyticcontinuation.imag2real`, `reconstruct.reconstruct_distribution` | which helpers exist | REFERENCE |

Detail: the figure sits between two bullets of one catalogue (a catalogue bullet and a paragraph mixed). 32-35 Pade continuation duplicates `CVMimag` (correlator-methods.md 60-80); 36-38 maximum entropy duplicates correlators.md 62-65 and correlator-methods.md 56-59.

---

## 29. performance.md (More / Performance), 97 lines

| Lines | n | Section | Question it answers | Label |
|---|---|---|---|---|
| 1-5 | 5 | (intro) | faster without changing the result | NUMERICS |
| 7-29 | 23 | BLAS threads | why pin one BLAS thread | NUMERICS (cost) |
| 31-53 | 23 | Parallel scans | how to run the points of a scan in parallel | NUMERICS (cost) |
| 55-97 | 43 | GPU | when does a GPU help, for MPS and for ED | NUMERICS (cost) / REFERENCE |

Detail:
- 12 "3 to 17 times slower": timing, KEEP as motivation or CUT.
- 42-46 `h0`, `h1`, `bs`, `n` assumed.
- 57-58 data-centre card vs consumer card: KEEP.
- 67-77 agreement 1e-11, slower below maxm 120, 5 times faster at 240, `set_pad_bonds`, `set_jit`, `kpmmaxm`, `docs/gpu_cpu_performance.md`: timings and internals, CUT most.
- 92-97 `device.MIN_DIM`, non-Hermitian stays on CPU, 2000: REFERENCE.
- Duplication: the JAX GPU recipe of kondo.md 155-166 (leading-log flow on a GPU).

---

# Cross-page tables

## A. Variables used before (or without) their definition

| Name | Where it is built | Where it is used without being built on the page |
|---|---|---|
| `sc` | index.md 36 (n=12), operators.md 12 (n=30), ground-state.md 9 (n=20, the reference) | solver, starting-states, excited-states, mean-field, correlators, entanglement, fidelity (15), dynamical-correlators (32), correlator-methods, real-time, thermal-averages (24, "a short chain"), metts (66), performance, cookbook recipes. Rebuilt with other meanings: excited-states.md 117 (an Ising chain), 181 (python backend); kondo.md 15, 120, 184, 284; esr-stm.md 15, 161; open-systems.md 33; superconductors.md 42 |
| `fc` | operators.md 45 (`Fermionic_Chain(4)`), starting-states.md 118, 157; kondo, kondo-screening, superconductors, spin-chains-metal, cookbook 82 | ground-state.md 117, 177-183; excited-states.md 152, 224, 262; correlators.md 12; entanglement.md 161; topology.md 80; dynamical-correlators.md 148-178; non-hermitian.md 28-35 (a non-Hermitian chain); cookbook.md 222 |
| `hc` (`Spinful_Fermionic_Chain_Native`) | never built | ground-state.md 177, 182; dynamical-correlators.md 148, 157-159, 255-256 |
| `s1` (spin-1 chain) | cookbook.md 67, 214 (the last page) | excited-states.md 47 |
| `h` | the Hamiltonian operator in index, operators, ground-state | a hopping matrix in starting-states.md 120 and kondo-screening.md 567; the Planck constant in esr-stm.md 14; the transverse field in the TFIM formula cookbook.md 29; "the Hamiltonian of the chain" assumed in metts.md 28 |
| `wf` | ground-state.md 24, 90 | operators.md 74 (as `sc.get_gs()`, one page before `get_gs` is taught); entanglement.md 4; metts.md 29 ("a Neel state", built only in starting-states.md 44-45 as `neel`) |
| `n` | index, operators, ground-state | fidelity.md 15; dynamical-correlators.md 81, 152; correlator-methods (via `sc`); cookbook (stated); performance.md 42 |
| `h0`, `h1` | fidelity.md 15-16 (Ising coupling, transverse field); cookbook.md 239-240 (same) | real-time.md 7-17 (described as a staggered field and the Heisenberg chain, not built); non-hermitian.md 134-136; performance.md 43 (with `bs`) |
| `T` | metts.md 69 (`T = 0.5`) | used as a keyword before the thermal pages: entanglement.md 176 (`get_correlation_matrix(T=)`), correlator-methods.md 246 (`T=0.01`); kondo.md uses `T` in kelvin with `kB` |
| `es` | dynamical-correlators.md 36 | correlator-methods.md 110-116 |
| `Ls`, `e_per_site` | never | cookbook.md 269 |
| `ysr.lambda_factor`, `fc.dos_factor` | explained in superconductors.md 182-186, 216-222, 385 | kondo-screening.md 317, 321, 344 (the page before) |

## B. Concepts used before they are taught, in nav order

- models.md 56-60, 71-72: conserved sectors (ground-state.md 167) and correlator submodes SECTOR, KPM, TD, CVM (dynamical-correlators.md, correlator-methods.md).
- models.md 79-87: `get_kondo_spectrum`, the correlation matrix, the fermionic parity (pages 19, 10, 11).
- models.md 90-101: `maxm`, `nsweeps` (ground-state.md 31-39).
- operators.md 74, 137-145: `get_gs`, `get_excited_states` (ground-state.md, excited-states.md).
- operators.md 101-108: the resolvent z-H, non-Hermitian A, BiCGSTAB, conserved sectors.
- operators.md 117-119: participation entropy (entanglement.md 116).
- ground-state.md 122-123: dynamical correlators; 240-241: METTS and infinite chains.
- solver.md 77-78: the non-Hermitian ground state; 97-98: KPM rescaling.
- starting-states.md 85-88: the KPM dynamical correlator; 148-174: BdG and the Kitaev chain (topology.md, superconductors.md); 137: the correlation matrix (entanglement.md 147).
- excited-states.md 4, 110-112, 163-166, 170-178, 228-237: non-Hermitian H, imaginary-time evolution (metts.md 8), Lindbladian (open-systems.md); 133-134: degenerate-ground-state correlators (correlator-methods.md 239).
- correlators.md 48-49: KPM (dynamical-correlators.md).
- entanglement.md 176-177: temperature.
- dynamical-correlators.md 28-29, 118, 124: EX, SECTOR, `nex` (correlator-methods.md, the next page).
- correlator-methods.md 246-247: finite temperature (thermal-averages.md).
- thermal-averages.md 39-42: `metts_dynamical_correlator` (metts.md, two pages on).
- purification.md 39-48: implicit imaginary-time steps (metts.md, the next page); 67-68 METTS points.
- kondo.md 129-131: the Kondo temperature (kondo-screening.md 50, 113; superconductors.md 256).
- kondo-screening.md 159-161, 305-308, 317-321, 344-352, 399: `ysr.kondo_chain`, A(omega) of a spin on a metal, `lambda_factor`, `dos_factor`, `spin_chain_on_metal`, `zaverage` (superconductors.md and spin-chains-metal.md, the next two pages).
- kondo-screening.md 69-79, 189-196: the Gaussian basis (same page, 542).
- open-systems.md 22-24, 51-52: `get_krylov_spectrum` taught in the Ground state group (excited-states.md 168).

## C. Duplications (the same physics or the same call on two or more pages)

1. Heisenberg chain built: index.md 30-42, operators.md 5-17, ground-state.md 6-13, cookbook.md 13-25.
2. Settings as constructor keywords and the stored ground state: models.md 90-101, solver.md 39-43, ground-state.md 48-50.
3. `maxm`, `nsweeps`: ground-state.md 31-39, solver.md 14-17, correlator-methods.md 120-121.
4. Controlled bond expansion (CBE) and `cbe_delta`: ground-state.md 40-42, solver.md 45-80, real-time.md 106-117.
5. S(q,omega) figure: index.md 47-64 and dynamical-correlators.md 92-114 (the same image); S(q,omega) code: dynamical-correlators.md 77-86 and cookbook.md 245-260; static S(q): ground-state.md 120-123.
6. Charge gap E0(N+1)+E0(N-1)-2E0(N): ground-state.md 190-191, excited-states.md 136-161, dynamical-correlators.md 164-165 and 232-237, cookbook.md 220-230.
7. Haldane gap and edge states: ground-state.md 132-136, excited-states.md 42-77, cookbook.md 207-218, infinite-chains.md 201-204.
8. Correlation matrix and natural orbitals: starting-states.md 137-143, entanglement.md 147-206, kondo-screening.md 617-637, thermal-averages.md 28.
9. `get_gaussian_state` / `get_gaussian_basis` keywords (`h=`, `nf=`, `cm=`, `eigval_cutoff`, `maxblocksize`): starting-states.md 176-194, kondo-screening.md 599-615.
10. Hubbard to Heisenberg, J = 4t^2/U: excited-states.md 257-259 and 304-312, kondo.md 326-327; Schrieffer-Wolff J_K = 8t_D^2/U: spin-chains-metal.md 172.
11. Hubbard chain Hamiltonian: starting-states.md 120-125, dynamical-correlators.md 227-237, kondo.md 333-342, cookbook.md 76-91.
12. Imaginary-time projection: metts.md 8-56, non-hermitian.md 20-28, excited-states.md 168-178, purification.md 6-13 and 39-48.
13. `get_krylov_spectrum` and its `res`: excited-states.md 168-214, open-systems.md 22-24 and 46-60.
14. Maximum-entropy spectra: correlators.md 62-65, correlator-methods.md 56-59, post-processing.md 36-38.
15. Averaging over a degenerate ground level: correlator-methods.md 239-248 (`dex`), dynamical-correlators.md 129-132 (`get_full_SS_correlator`), kondo.md 212-214 (`n_gs`), kondo.md 389-391, spin-chains-metal.md 148-151 (`ground_level`), excited-states.md 114-134 (manifold).
16. Real-time step by `sc.exponential(-1j*t*h, wf)`: operators.md 99-100, real-time.md 80-81.
17. Fidelity: fidelity.md, cookbook.md 232-243, infinite-chains.md 291-296 (fidelity per site).
18. Central charge: entanglement.md 68-114, cookbook.md 194-205.
19. Fermion parity and the Kitaev chain: starting-states.md 148-174, topology.md 70-100, cookbook.md 108-126, superconductors.md 116-119 and 429-449.
20. Kondo temperature: kondo.md 129-131, kondo-screening.md 49-50, 113-117, 322; superconductors.md 116, 135-148, 256-285, 251.
21. Parity mixtures and `parity=True`: superconductors.md 429-449, 559-570, 641-648.
22. z-averaging, `nz`, `b`, log-Gaussian broadening: kondo-screening.md 363-364, 399, 513-514; superconductors.md 357-386.
23. `lambda_factor` of the default mesh: superconductors.md 182-186, 279, 667-669; spin-chains-metal.md 46-47, 137-138, 196-198; kondo-screening.md 317.
24. Anderson impurity on a Wilson chain: kondo-screening.md 14-18 and 89-94, spin-chains-metal.md 155-194.
25. Unitary height of the Kondo resonance: kondo-screening.md 308-310 (T-matrix = 1), spin-chains-metal.md 183-194 (Friedel sum rule).
26. KRYLOV route of the occupied states: kondo.md 268-317, esr-stm.md 196-202; a section "ED and DMRG" on both kondo.md 168 and esr-stm.md 152.
27. GPU with JAX: performance.md 55-97, kondo.md 155-166.
28. Size extrapolation: post-processing.md 3-28, cookbook.md 262-270.
29. KPM line shape (narrower and higher than a Lorentzian): dynamical-correlators.md 56-61, correlator-methods.md 94-96.
30. iDMRG dimerization on a one-site cell: infinite-chains.md 87-91 and 131-139.
31. Sector backend caveat: ground-state.md 238-241, models.md 56-60 and 71-72.
32. Which spinful class to use: models.md 27-30 ("`Spinful_Fermionic_Chain` is the default choice"), kondo.md 352-355 ("Use `Spinful_Fermionic_Chain_Native`"), real-time.md 120-121 (TEBD needs Native). The guide gives two opposite recommendations.
33. Warm-started scans: starting-states.md 7-39, superconductors.md 323-356.
34. Expand the TASK tangent space (`expand_bonds`, `pad_bonds`): superconductors.md 450-468 and 481-483, spin-chains-metal.md 94-98, correlator-methods.md 210-223 (TASK).

---

# Summary

## The working tree

The guide in the working tree is already half restructured and uncommitted: `finite-temperature.md` is deleted and split into `thermal-averages.md`, `purification.md`, `metts.md`; `starting-states.md` takes the starting-state, saving and free-fermion sections out of `solver.md`; `non-hermitian.md` takes the 105-line "Non-Hermitian Hamiltonians" section out of `excited-states.md` (HEAD lines 163-267); `kondo-screening.md`, `superconductors.md` and `spin-chains-metal.md` take 1400 lines out of `kondo.md`; the nav has new groups. The author's remark "non hermitian appears in ground state" describes HEAD, where that 105-line section sat in the "Ground state" group. In the working tree the residue is smaller but still there (see "Concepts in the wrong place").

## Size

5791 lines in 29 pages. By nav group: Home 113; Getting started 269; Ground state 939; Ground-state properties 475; Dynamics 649; Finite temperature 270; Impurities and STM 2126 (37 per cent of the guide); Infinite chains 305; Open and non-Hermitian 240; More 405.

The model page, ground-state.md, has 241 lines and five sections, about 48 lines per section. kondo-screening.md (642) and superconductors.md (676) are each 2.7 to 2.8 times the model page, with sections of 100 to 390 lines; superconductors.md "A magnetic atom on a superconductor" alone runs 98-484 (387 lines, six `###`).

## Lines by label

Section-level labels (every line of every page assigned once; the map is in the appendix "Label map"):

| Label | Lines | Share |
|---|---|---|
| PHYSICS | 3270 | 56% |
| NUMERICS | 1454 | 25% |
| REFERENCE | 1067 | 18% |
| total | 5791 | |

Inside the PHYSICS sections I flagged a further 257 lines of REFERENCE and 65 of NUMERICS passages (listed under each page as CUT or MOVE, and in the appendix "Flagged passages inside PHYSICS sections"). This is a lower bound, since short keyword clauses were not all listed. Moving them gives PHYSICS 2948 (51%), NUMERICS 1519 (26%), REFERENCE 1324 (23%). The 23 collapsed "Code of this figure" blocks add 207 lines (9 each) that render folded; 21 of them sit in PHYSICS sections.

## Which pages are which

Mostly REFERENCE or NUMERICS (little or no physics):
- models.md: 94 of 101 lines REFERENCE (class table, Jordan-Wigner of the mixed chain, backend notes, method catalogue, constructor keywords).
- operators.md: 116 of 168 REFERENCE (operator algebra, MPO arithmetic, the 15-row state-operation table, `applyinverse` solver internals, recursive sketched interpolation, `mps_sum`). This is the "too many details about operators" of Getting started.
- solver.md: all NUMERICS or REFERENCE (sweep schedule, CBE, copies, bandwidth).
- correlator-methods.md: 153 NUMERICS, 100 REFERENCE, no physics; a 106-line keyword catalogue and a 21-line `CVMimag` item.
- performance.md: NUMERICS (cost) and API.
- post-processing.md, the cookbook "Recipes" (all duplicates), index.md (76 of 113 REFERENCE).

Mixed (physics with long numerics or reference blocks inside):
- excited-states.md: physics (spectrum, degeneracy, charge gap, effective H) mixed with the Krylov-spectrum solver (47 lines), the generalized eigenproblem, threshold internals and non-Hermitian residue.
- starting-states.md: warm starts (numerics), file I/O (reference), Gaussian states (physics).
- metts.md: imaginary-time evolution (numerics, a ground-state route) and a 40-line refusal catalogue of the METTS symmetry guard (99-138).
- kondo.md: the perturbative STM physics is clear, but 168-318 (151 lines) is route choice (two-time KPM, TASK, KRYLOV) and 109-118, 138-167 are memory, `e_cut` and GPU detail.
- kondo-screening.md: 272 PHYSICS, 262 NUMERICS, 108 REFERENCE; the cluster-NRG section carries a 27-line hand-built Fock-matrix code block and a 35-line keyword list; "A basis for impurity models" (101 lines) is numerics.
- superconductors.md: 403 PHYSICS, 216 NUMERICS, 57 REFERENCE; the mesh, scans and continuum subsections are numerics, and the YSR peak-width subsection ends in 55 lines of parity-mixture and tangent-space machinery.
- infinite-chains.md, non-hermitian.md, esr-stm.md, spin-chains-metal.md: physics first, then a reference or numerics block per section.

Mostly PHYSICS (close to the model page): ground-state.md, entanglement.md, topology.md, correlators.md, dynamical-correlators.md, real-time.md, fidelity.md, mean-field.md, thermal-averages.md, purification.md, open-systems.md, the cookbook "Models".

## Concepts in the wrong place for a reader who goes in nav order

- Getting started teaches operator machinery before any physics: MPO algebra and traces (operators.md 53-69), the state-operation table with `applyinverse`, BiCGSTAB and sweep solvers, elementwise products and sums of MPS (71-168), and models.md's sector, submode, backend and constructor-keyword caveats (35-101). A reader meets `get_gs`, `get_excited_states`, sectors and submodes there before the pages that teach them.
- Non-Hermitian material before its own page. It starts in Getting started: operators.md 99-108 (`exponential` and `applyinverse` for a non-Hermitian A, the resolvent z-H). Then the Ground state group: excited-states.md intro (4), degeneracy count over real parts (110-112), the pointer section (163-166), "Spectrum from time evolution" for Hermitian or non-Hermitian H and Lindbladians (168-214), the generalized eigenproblem with non-Hermitian H and left/right states (228-237), and solver.md 77-78 (CBE raises for the non-Hermitian ground state).
- Imaginary-time evolution, a ground-state and spectrum route, is taught in Finite temperature (metts.md 8-56) but used earlier by excited-states.md 168-214 and later by non-hermitian.md 20-28.
- Lindblad material appears first in the Ground state group (excited-states.md 178) and the open-systems page depends on a solver taught there.
- Solver detail leaks into ground-state.md (CBE 40-42, `gs_certificate` 36-37, caching 48-50, `promote_to_dense` 221-236, the backend note naming METTS and infinite chains 238-241).
- Gaussian (free-fermion) states and BdG are taught in starting-states.md (104-198), as a DMRG start, but their main user is the impurity basis ten pages later (kondo-screening.md 542-642), and BdG and the Kitaev chain appear before topology.md and superconductors.md.
- The Impurities group is not in physics order: kondo-screening.md uses A(omega), `ysr.kondo_chain`, `lambda_factor`, `dos_factor` and `zaverage`, which are defined in superconductors.md (next page), and `spin_chain_on_metal` (spin-chains-metal.md, two pages on); normal-metal Kondo physics is split across kondo.md, kondo-screening.md and spin-chains-metal.md with the superconductor page between them; spin-chains-metal.md depends on the composite vertex defined on the superconductor page.
- Bosonic baths (open Wilson chains, spin-boson model, kondo-screening.md 203-296) sit inside the Kondo page.
- TASK tangent-space machinery (`pad_bonds`, `expand_bonds`) is explained in superconductors.md 450-483 under "The width and height of a YSR peak", not with TASK in correlator-methods.md.
- The degenerate-ground-state convention of correlators (correlator-methods.md 239-248) is used by excited-states.md, kondo.md and spin-chains-metal.md; temperature (`T=`) is used as a keyword (entanglement.md 176, correlator-methods.md 246) before the thermal pages.
- The single-particle Zak phase (topology.md 54-68) is a tool on a Bloch matrix, not a chain calculation.
- GPU notes are split between performance.md and kondo.md 155-166.
- Names change meaning across pages: `h` (Hamiltonian, hopping matrix, Planck constant, field), `sc` (Heisenberg, Ising, single spin), `h0`/`h1` (two different pairs); `fc`, `hc`, `s1` are used on pages that never build them.
- Only one figure in the whole Impurities group (kondo.md 70-95) across 2126 lines, against 3 on dynamical-correlators.md and 3 on ground-state.md.

---

# Appendix: Label map

One row per line range, `page first last label`, with P = PHYSICS, N = NUMERICS, R = REFERENCE. The ranges cover every line of every page once.

```
index.md 1 15 R
index.md 16 27 R
index.md 28 64 P
index.md 65 89 R
index.md 90 113 R
models.md 1 7 P
models.md 8 101 R
operators.md 1 30 P
operators.md 31 52 P
operators.md 53 168 R
ground-state.md 1 147 P
ground-state.md 148 166 N
ground-state.md 167 241 P
solver.md 1 8 R
solver.md 9 81 N
solver.md 82 102 R
starting-states.md 1 6 R
starting-states.md 7 40 N
starting-states.md 41 58 P
starting-states.md 59 64 N
starting-states.md 65 103 R
starting-states.md 104 198 P
excited-states.md 1 6 R
excited-states.md 7 162 P
excited-states.md 163 167 R
excited-states.md 168 215 N
excited-states.md 216 322 P
mean-field.md 1 32 P
mean-field.md 33 45 N
mean-field.md 46 72 P
mean-field.md 73 76 R
correlators.md 1 9 R
correlators.md 10 97 P
entanglement.md 1 206 P
topology.md 1 100 P
fidelity.md 1 20 P
fidelity.md 21 37 N
fidelity.md 38 55 P
fidelity.md 56 63 N
fidelity.md 64 72 P
dynamical-correlators.md 1 258 P
dynamical-correlators.md 259 263 R
correlator-methods.md 1 59 N
correlator-methods.md 60 81 R
correlator-methods.md 82 134 N
correlator-methods.md 135 160 R
correlator-methods.md 161 167 N
correlator-methods.md 168 190 R
correlator-methods.md 191 224 N
correlator-methods.md 225 253 R
real-time.md 1 77 P
real-time.md 78 91 R
real-time.md 92 133 N
thermal-averages.md 1 32 P
thermal-averages.md 33 42 R
purification.md 1 26 P
purification.md 27 35 R
purification.md 36 57 N
purification.md 58 78 P
metts.md 1 7 P
metts.md 8 57 N
metts.md 58 82 P
metts.md 83 98 N
metts.md 99 138 R
metts.md 139 150 P
kondo.md 1 108 P
kondo.md 109 118 R
kondo.md 119 137 P
kondo.md 138 154 N
kondo.md 155 167 R
kondo.md 168 318 N
kondo.md 319 392 P
esr-stm.md 1 91 P
esr-stm.md 92 117 R
esr-stm.md 118 151 P
esr-stm.md 152 210 N
kondo-screening.md 1 68 P
kondo-screening.md 69 80 N
kondo-screening.md 81 142 P
kondo-screening.md 143 202 N
kondo-screening.md 203 271 P
kondo-screening.md 272 287 N
kondo-screening.md 288 326 P
kondo-screening.md 327 353 N
kondo-screening.md 354 359 P
kondo-screening.md 360 403 R
kondo-screening.md 404 431 P
kondo-screening.md 432 459 R
kondo-screening.md 460 505 N
kondo-screening.md 506 541 R
kondo-screening.md 542 642 N
superconductors.md 1 134 P
superconductors.md 135 149 N
superconductors.md 150 181 P
superconductors.md 182 255 N
superconductors.md 256 265 P
superconductors.md 266 285 N
superconductors.md 286 312 P
superconductors.md 313 322 R
superconductors.md 323 386 N
superconductors.md 387 428 P
superconductors.md 429 471 N
superconductors.md 472 484 R
superconductors.md 485 571 P
superconductors.md 572 590 R
superconductors.md 591 661 P
superconductors.md 662 676 R
spin-chains-metal.md 1 40 P
spin-chains-metal.md 41 53 R
spin-chains-metal.md 54 81 P
spin-chains-metal.md 82 102 R
spin-chains-metal.md 103 133 P
spin-chains-metal.md 134 154 R
spin-chains-metal.md 155 195 P
spin-chains-metal.md 196 206 R
infinite-chains.md 1 8 P
infinite-chains.md 9 54 R
infinite-chains.md 55 116 N
infinite-chains.md 117 130 P
infinite-chains.md 131 144 N
infinite-chains.md 145 218 P
infinite-chains.md 219 229 N
infinite-chains.md 230 260 P
infinite-chains.md 261 305 R
open-systems.md 1 51 P
open-systems.md 52 73 N
open-systems.md 74 76 R
non-hermitian.md 1 19 P
non-hermitian.md 20 31 N
non-hermitian.md 32 49 P
non-hermitian.md 50 61 N
non-hermitian.md 62 73 R
non-hermitian.md 74 91 N
non-hermitian.md 92 140 P
non-hermitian.md 141 153 R
non-hermitian.md 154 164 P
cookbook.md 1 10 R
cookbook.md 11 191 P
cookbook.md 192 270 R
post-processing.md 1 7 R
post-processing.md 8 28 P
post-processing.md 29 38 R
performance.md 1 97 N
```

# Appendix: Flagged passages inside PHYSICS sections

Passages inside the P ranges above that are REFERENCE (R) or NUMERICS (N) detail, the ones listed under each page as CUT or MOVE. Total: 257 lines R, 65 lines N.

```
ground-state.md 36 37 R
ground-state.md 40 44 N
ground-state.md 48 50 R
ground-state.md 85 85 R
ground-state.md 106 108 R
ground-state.md 192 196 R
ground-state.md 221 236 R
ground-state.md 238 241 R
starting-states.md 137 143 N
starting-states.md 176 198 R
excited-states.md 29 38 R
excited-states.md 95 112 R
excited-states.md 141 149 R
excited-states.md 155 161 R
excited-states.md 228 240 R
excited-states.md 280 296 R
correlators.md 21 24 R
correlators.md 57 65 R
correlators.md 92 97 R
entanglement.md 126 130 R
entanglement.md 143 145 R
entanglement.md 176 184 R
topology.md 86 86 R
dynamical-correlators.md 28 29 R
dynamical-correlators.md 44 61 R
dynamical-correlators.md 124 128 R
dynamical-correlators.md 162 168 R
dynamical-correlators.md 206 210 N
kondo.md 49 57 R
kondo.md 59 68 N
kondo.md 126 136 R
kondo.md 348 355 R
esr-stm.md 25 26 R
esr-stm.md 79 80 N
kondo-screening.md 130 141 N
superconductors.md 87 96 R
superconductors.md 310 310 N
superconductors.md 559 570 N
infinite-chains.md 126 129 N
infinite-chains.md 166 167 R
infinite-chains.md 183 191 R
non-hermitian.md 3 8 R
cookbook.md 120 126 N
```
