# Plan for the user guide: a physics path, with methods and reference apart

Plan of 2026-12-14, for the author to decide. Nothing in the guide has been
changed by this plan. The rules that keep the result in place are drafted in
`.claude/rules/guide.md`.

The author asked for a guide that is "more coherent, intuitive and
pedagogical, focusing on the physics and throwing away unnecessary
details", and named two symptoms: Getting started gives too many details
about operators, and non-Hermitian material appears in Ground state. The
restructuring of this morning moved sections between pages. This plan keeps
most of those moves and adds what was missing: a rule for what a page may
contain, and a cut list.

## The base of this plan

The line numbers below are those of the working tree of 2026-12-14, which
holds the uncommitted restructuring of this morning on top of `14cde9eb`.
An executor checks the table before applying a cut. When a page differs,
the heading and the first words given with each cut locate it.

| Page | Lines | md5 (first 8) | Page | Lines | md5 (first 8) |
|---|---|---|---|---|---|
| `index.md` | 113 | 94c0da6e | `thermal-averages.md` | 42 | 9c37f266 |
| `models.md` | 101 | 407d8cb0 | `purification.md` | 78 | 990f86a3 |
| `operators.md` | 168 | fe1fd4ce | `metts.md` | 150 | fc1cc50a |
| `ground-state.md` | 241 | d66ef3be | `kondo.md` | 392 | ace48d81 |
| `solver.md` | 102 | a5854137 | `esr-stm.md` | 210 | 173703a5 |
| `starting-states.md` | 198 | 67de2fac | `kondo-screening.md` | 642 | bf993223 |
| `excited-states.md` | 322 | 226c571c | `superconductors.md` | 676 | b758fb34 |
| `mean-field.md` | 76 | 891b3ef9 | `spin-chains-metal.md` | 206 | 3cc5d085 |
| `correlators.md` | 97 | 5fb9bbc8 | `infinite-chains.md` | 305 | 5c7a6b96 |
| `entanglement.md` | 206 | 12b3e10f | `open-systems.md` | 76 | e579d909 |
| `topology.md` | 100 | de356f7f | `non-hermitian.md` | 164 | b7383837 |
| `fidelity.md` | 72 | 3caec22d | `cookbook.md` | 270 | 56db05bc |
| `dynamical-correlators.md` | 263 | 3ab03e13 | `post-processing.md` | 38 | 84e835ec |
| `correlator-methods.md` | 253 | bc6d53cf | `performance.md` | 97 | 0d1d9fce |
| `real-time.md` | 133 | c6ed753e | total, 29 pages | 5791 | |

The section-by-section inventory this plan was built on is
`/tmp/claude-3291340/s/003216325330/scratchpad/guide_inventory.md`. That
folder is cleared with the session, so the main session should copy the
file next to this plan if it wants to keep it. The plan does not need it:
every cut below carries its own lines and anchor.

What the cut tables rest on. These pages were read in full for this plan,
and their anchors are the words of the page: `index.md`, `models.md`,
`operators.md`, `ground-state.md`, `solver.md`, `starting-states.md`,
`excited-states.md`, `dynamical-correlators.md`, `correlator-methods.md`,
`real-time.md`, `thermal-averages.md`, `metts.md`, `non-hermitian.md`.
These were read in part: `kondo.md` (1-23 and 97-318),
`kondo-screening.md` (297-360, 404-500, 542-562), `superconductors.md`
(1-215, 256-290, 429-470), `spin-chains-metal.md` (1-30, 103-122). The
tables of all other pages and ranges rest on the inventory alone:
`mean-field.md`, `correlators.md`, `entanglement.md`, `topology.md`,
`fidelity.md`, `purification.md`, `infinite-chains.md`, `open-systems.md`,
`esr-stm.md`, `cookbook.md`, `post-processing.md`, `performance.md`, and
the rest of the four impurity pages. There an anchor is the inventory's
description of the passage, and the writer of the page checks each row
against the text before applying it. Where the plan read a page, the
inventory was right at every range that was checked.

## 1. The principle

The reader is a condensed matter physicist who wants a number: an energy,
a gap, a spectrum. The guide is a path that such a reader can follow from
the first page to the last without meeting a concept before it is taught.
The path is: write a model, solve its ground state and measure it, then
its low spectrum, then the properties of the ground state, then dynamics,
then temperature. After this common core come the settings that change the
problem itself: infinite chains, open and non-Hermitian systems, and
impurities under an STM tip. Each of them builds only on the core and on
its own earlier pages.

Every passage of the guide is one of three kinds, and each kind has one
place.

- **Physics.** A quantity, its formula, what measures it, the call that
  computes it, the parameters of the model, and the few keywords that set
  its accuracy, at most six per call. This is all a physics page holds. A
  physics page has the shape and the length of the model page,
  `ground-state.md`.
- **Numerical control.** Which method to choose, how to converge it, how to
  start it, what it costs. A reader goes there when a result does not
  converge or when a warning names a keyword. These pages form one group,
  "Methods and accuracy", after the physics.
- **Reference.** Catalogues that a reader looks up and does not read: the
  common models written out, the operations on states and operators, the
  post-processing tools. These pages form the last group, "Reference".

What is thrown away is everything that is none of the three:

- measured numbers that are not a statement of physics or of validation
  ("on 16 sites, by 0.1 to 0.2 with 2 or 3 sweeps"), and all timings
  outside the Performance page,
- thresholds and stopping rules of the code, fallback logic between routes,
  attribute names of internals,
- which exception a wrong argument raises,
- which backend has which feature, unless a number would be wrong,
- keyword catalogues beyond the few keywords that control the physics or
  the accuracy,
- every second copy of something the guide already says elsewhere.

None of it is lost. Internals go to `docs/development.md`, the backend
table is `ROADMAP.md`, changed numbers are in `docs/numerical_changes.md`,
and a keyword that leaves the guide must be in the docstring of its method
(the executor lists the ones that are not, see the execution plan).

Three more rules follow from the path, and they are what keeps the two
symptoms from coming back.

- **A special case points to the general case, never the reverse.** The
  non-Hermitian page says which calls of the Hermitian pages also work for
  $H\neq H^\dagger$ and links back to them. The Hermitian pages do not
  mention non-Hermitian $H$. The same holds for temperature and for
  impurities.
- **A page builds what it uses.** Its code blocks, read from top to bottom,
  run as one script. A chain named `fc` is built on the page that uses it.
- **Each thing has one home.** The Kondo temperature, the charge gap, the
  Haldane gap, imaginary-time evolution: each is defined on one page, and
  every other page links to it.

### What happens to the five picks of this morning

| Pick of this morning | In this plan |
|---|---|
| "Phases" goes, a group "Ground-state properties"; "Ground state" keeps how to solve | The group is kept as it is. The second half is undone by the recommended answer to question 1: the solver page moves to "Methods and accuracy". |
| Finite temperature as three pages, "METTS and imaginary time" | Kept. Imaginary-time evolution keeps its home there. The pages are cut. |
| One page "Non-Hermitian Hamiltonians" in "Open and non-Hermitian systems", the other pages keep one line and a link | The page and the group are kept. The "one line and a link" on the other pages goes, and the link runs from the special page back (question 3 undoes this part of the pick). |
| A page "Starting states" in Ground state | Split. Trial states and free-fermion states stay in Ground state as physics. Warm starts and saving a state go to the solver page (follows from question 1). |
| "Impurities and STM" as five pages | The group is kept. Its pages are put in physics order, normal metal before superconductor, and split to the length of the model page, seven pages (question 5 undoes the five-page pick). |

## 2. The recommended table of contents

Target lines are source lines, figure blocks included. The total goes from
5791 lines in 29 pages to about 4750 lines in 32 pages, a cut of 18%. No
file of the working tree is removed and three are new, so the links from
`docs/development.md` and from the audit records to the files of the
working tree stay valid. `finite-temperature.md` is already gone in the
working tree, so its published URL and the lines of two audit records
that name it are dead whatever this plan does.

Where the cut falls. By the labels of the inventory the guide is today
51% physics, 26% numerical control and 23% reference (2948, 1519 and 1324
lines). After the rewrite the physics pages hold about 3700 lines (78%),
the four method pages 635 (13%), and the three reference pages with the
Home page 420 (9%). About a tenth of the lines of a physics page are its
accuracy keywords, so numerical control goes from about 1500 to about
1000 lines and reference from about 1300 to about 400, while the physics
keeps its lines. These shares are estimates from the targets below. If
the author wants a deeper cut, the lines are in Impurities and STM, which
keeps about 1450 of them.

### Home

| Page (file) | Question it answers | Sources | Target |
|---|---|---|---|
| Home (`index.md`) | What is dmrgpy, how do I install it, what does a first calculation look like, how do I read this guide? | `index.md` 1-89, cut; 90-113 replaced by "How to read the guide" | 70 |

### Getting started

| Page (file) | Question it answers | Sources | Target |
|---|---|---|---|
| Models and Hamiltonians (`models.md`) | Which chain do I take for my model, and how do I write its Hamiltonian? | `models.md` 1-33; `operators.md` 1-51 | 120 |

### Ground state

| Page (file) | Question it answers | Sources | Target |
|---|---|---|---|
| Ground state (`ground-state.md`) | What are the energy, the expectation values and the correlations of the ground state, also at fixed particle number or magnetization? | itself, small edits | 235 |
| Excited states and gaps (`excited-states.md`) | What are the lowest levels, the gap, the degeneracy of the ground state, and the effective model of the low-energy manifold? | itself without 163-214 and without the non-Hermitian clauses | 215 |
| Trial and free-fermion states (`starting-states.md`) | What is the energy of a state that I write down, and what is the MPS of a Slater determinant or of a BCS state? | `starting-states.md` 41-57, 104-198 | 120 |
| Mean-field decoupling (`mean-field.md`) | What is the self-consistent mean-field solution of a spin model? | itself | 72 |

### Ground-state properties

| Page (file) | Question it answers | Sources | Target |
|---|---|---|---|
| Correlators and distributions (`correlators.md`) | What are the four-point correlators and the full distribution of an operator? | itself | 85 |
| Entanglement (`entanglement.md`) | How entangled is the state, which conformal field theory describes it, and how far is it from a Slater determinant? | itself | 190 |
| Topological invariants (`topology.md`) | Which topological phase is the chain in? | itself | 95 |
| Fidelity susceptibility (`fidelity.md`) | Where does the ground state change fastest with a parameter? | itself | 68 |

### Dynamics

| Page (file) | Question it answers | Sources | Target |
|---|---|---|---|
| Dynamical correlators (`dynamical-correlators.md`) | What do neutrons, ARPES and an STM tip measure: $S(q,\omega)$, $A(k,\omega)$, the local density of states? | itself | 235 |
| Real-time evolution (`real-time.md`) | How does an observable evolve after a quench? | itself without 87-90, propagators shortened | 105 |

### Finite temperature

| Page (file) | Question it answers | Sources | Target |
|---|---|---|---|
| Thermal averages (`thermal-averages.md`) | What is $\langle O\rangle_T$, and which of the three methods gives it at my size? | itself; `entanglement.md` 176-177 | 50 |
| Purification (`purification.md`) | What are the thermal averages without statistical error, for example the specific heat? | itself | 65 |
| METTS and imaginary time (`metts.md`) | How does $e^{-\tau H}$ project a state, and what are the thermal averages and thermal correlators from sampled states? | itself without the guard catalogue | 95 |

### Infinite chains

| Page (file) | Question it answers | Sources | Target |
|---|---|---|---|
| Infinite chains (`infinite-chains.md`) | What are the energy, the correlations and the excitations directly in the thermodynamic limit? | itself | 245 |

### Open and non-Hermitian systems

| Page (file) | Question it answers | Sources | Target |
|---|---|---|---|
| Open systems (`open-systems.md`) | What is the steady state of a Lindblad equation, and how fast does the chain relax to it? | itself; `excited-states.md` 168-214 | 110 |
| Non-Hermitian Hamiltonians (`non-hermitian.md`) | What are the levels, the left and right states, the dynamics and the correlators when $H\neq H^\dagger$? | itself; `excited-states.md` 110-112, 228-237 | 150 |

### Impurities and STM

| Page (file) | Question it answers | Sources | Target |
|---|---|---|---|
| STM spectra of spins (`kondo.md`) | What $dI/dV$ does a tip measure above a spin or a spin chain, in perturbation theory: spin-flip steps, the Kondo peak, the leading logarithms? | itself, routes merged into one section | 250 |
| ESR-STM spectra (`esr-stm.md`) | What is the resonance line of a spin driven by an RF voltage on the tip? | itself | 175 |
| Kondo screening (`kondo-screening.md`) | Is the spin of an impurity screened, by which electrons, and how far away? | `kondo-screening.md` 1-171, parts of 172-202 | 170 |
| Spins on a metal (`spin-chains-metal.md`) | What is the spectrum of a spin, or of a chain of spins, that is Kondo coupled to a metal, beyond perturbation theory? | `superconductors.md` 150-164, 182-189 (the vertex, moved up); `spin-chains-metal.md` 1-101, 155-206 | 200 |
| The Kondo resonance by NRG (`nrg.md`, new) | What is the Kondo temperature, and what is the Kondo resonance below it and at any temperature, for a spin, a chain or a cluster of orbitals? | `superconductors.md` 256-285; `kondo-screening.md` 297-541; `spin-chains-metal.md` 183-194 | 180 |
| A magnetic atom on a superconductor (`superconductors.md`) | Where are the spin-flip steps and the Yu-Shiba-Rusinov peaks of an atom on a superconductor, and what sets their height? | `superconductors.md` 1-213, 286-322, 357-484, cut | 260 |
| Chains and islands on a superconductor (`ysr-chains.md`, new) | How do several Yu-Shiba-Rusinov atoms hybridize, and how does an island or a superconducting lead screen the end of a spin chain? | `superconductors.md` 485-676; `spin-chains-metal.md` 103-153 | 215 |

### Methods and accuracy

| Page (file) | Question it answers | Sources | Target |
|---|---|---|---|
| Converging the ground state (`solver.md`) | My energy does not converge, or the solve lands in a wrong state: what do I change? | `solver.md` 1-80; `starting-states.md` 7-39, 59-102 | 160 |
| Choosing a correlator method (`correlator-methods.md`) | Which `submode` for which spectrum, and which keyword sets its accuracy? | itself, cut; `superconductors.md` 450-468 | 170 |
| Wilson chains and impurity solvers (`wilson-chains.md`, new) | How long a Wilson chain, which mesh, which basis, and how do I get a smooth continuum? | `kondo-screening.md` 69-79, 172-296, 542-642; `superconductors.md` 214-255, 323-374 | 230 |
| Performance (`performance.md`) | How do I make a run faster without changing its result? | itself; `kondo.md` 155-166 | 75 |

### Reference

| Page (file) | Question it answers | Sources | Target |
|---|---|---|---|
| Model cookbook (`cookbook.md`) | What is the Hamiltonian of each common model, written out? | `cookbook.md` 1-191; `models.md` 35-44 | 195 |
| States and operators (`operators.md`) | Which operations exist on states and operators? | `operators.md` 53-168, cut; `solver.md` 82-98 | 105 |
| Post-processing tools (`post-processing.md`) | How do I extrapolate, fit, continue or reconstruct what I computed? | itself; `correlator-methods.md` 225-237 | 50 |

The order of the groups is: Home, Getting started, Ground state,
Ground-state properties, Dynamics, Finite temperature, Infinite chains,
Open and non-Hermitian systems, Impurities and STM, Methods and accuracy,
Reference. Impurities and STM moves behind the two smaller groups because
it is the most specialized one and uses the most of what comes before it.

Which pages merge, split or go:

- `models.md` and the first third of `operators.md` merge into one
  Getting started page. The rest of `operators.md` becomes a Reference
  page under the same file name.
- `starting-states.md` splits into its physics (stays) and its numerics
  (to `solver.md`).
- `kondo-screening.md` (642 lines) splits into `kondo-screening.md`,
  `nrg.md` and most of `wilson-chains.md`.
- `superconductors.md` (676 lines) splits into `superconductors.md` and
  `ysr-chains.md`, and gives its method subsections to `wilson-chains.md`.
- The "Recipes" half of `cookbook.md` goes, since every recipe is a second
  copy of a section of another page.
- No page is deleted.

## 3. Two alternatives

**Alternative A: the method page is the last page of its group.** It
differs from the recommended one only in where numerical control sits.
The cut lists are the same.

| Group | Pages, in order |
|---|---|
| Home | `index.md` |
| Getting started | `models.md` |
| Ground state | `ground-state.md`, `excited-states.md`, `starting-states.md`, `mean-field.md`, `solver.md` (method page) |
| Ground-state properties | `correlators.md`, `entanglement.md`, `topology.md`, `fidelity.md` |
| Dynamics | `dynamical-correlators.md`, `real-time.md`, `correlator-methods.md` (method page) |
| Finite temperature | `thermal-averages.md`, `purification.md`, `metts.md` |
| Infinite chains | `infinite-chains.md` |
| Open and non-Hermitian systems | `open-systems.md`, `non-hermitian.md` |
| Impurities and STM | `kondo.md`, `esr-stm.md`, `kondo-screening.md`, `spin-chains-metal.md`, `nrg.md`, `superconductors.md`, `ysr-chains.md`, `wilson-chains.md` (method page) |
| Reference | `cookbook.md`, `operators.md`, `post-processing.md`, `performance.md` |

This keeps the method one click from its physics and keeps the pick of
this morning that Ground state holds how to solve. A reader who goes
through a group then alternates between physics and numerics, and the rule
"a physics group holds physics only" becomes "the last page of a group may
be a method page".

**Alternative B: Impurities and STM keeps the five pages of this
morning.** It differs from the recommended one only in that group, which
becomes:

| Page (file) | Content | About |
|---|---|---|
| STM spectra (`kondo.md`) | as recommended | 250 |
| ESR-STM spectra (`esr-stm.md`) | as recommended | 175 |
| Kondo screening and Wilson chains (`kondo-screening.md`) | screening, the cloud, open Wilson chains, the resonance and the cluster by NRG, the impurity basis | 430 |
| Spin chains on a metal (`spin-chains-metal.md`) | one spin on a metal with the tunneling vertex, chains, two leads, the Anderson level | 250 |
| Superconducting substrates (`superconductors.md`) | spin excitations, the YSR atom with the mesh, the Kondo temperature, the scans and the continuum, several atoms, the island | 510 |

The superconductor page moves last, and the definitions that the
normal-metal pages need (the tunneling vertex, `lambda_factor`) move out
of it. The cuts of section 4 apply. There is no `nrg.md`, `ysr-chains.md`
or `wilson-chains.md`, and "Methods and accuracy" has three pages. Two
pages then stay at 1.8 and 2.1 times the model page, the method
subsections (the mesh, the scans, the basis) stay inside physics pages,
and `kondo-screening.md` still uses `ysr.kondo_chain` of the page after
it in its NRG section.

## 4. The cut list, page by page

How to read the tables. "Lines" are the current lines of the current
file. "Anchor" is the heading and the first words. The actions are:

- keep: stays on this page, in the place the target page gives it;
- shorten: stays, cut to the stated content;
- delete: leaves the guide and is already recorded elsewhere (named);
- to `page.md`: moves to another guide page;
- to DEV: moves to `docs/development.md`, section named, because it is not
  recorded there yet;
- DOC: leaves the guide, and the executor checks that the docstring of the
  method says it, and lists it for the lead when it does not.

An executor applies the cuts of one file from the bottom up, so that the
line numbers above a cut stay valid. A line that no row names is kept.

"delete (availability, `ROADMAP.md`)" means that the caveat is a backend
gap, whose home is the capability table. Three of them were checked and
are there: a conserved sector on a mixed chain is ED only, the bond
expansion does not run in a sector on v3 and Julia, and what a state file
does across backends and sectors. Two are not there: `SpinBoson_Chain`
has no `mode="ED"`, and a boson site without 4 levels does not run on
`itensor_version=2`. The rest was not checked line by line. So before
such a row is applied, the executor greps `ROADMAP.md` for its content,
and a caveat that is not there goes on the list for
`docs/development.md`, in the section of its method.

Every keyword that controls physics or accuracy stays, and every caveat
without which a number would be wrong stays. They are marked KEPT where a
neighbouring cut could take them by mistake. Borderline cuts are marked
"borderline" with the reason.

### `index.md` (113 to 70)

| Lines | Anchor | Action |
|---|---|---|
| 1-45 | title, Installation, A first calculation | keep |
| 47-53 | figure "Dynamical spin structure factor" and its caption | keep as the one teaser of the Home page |
| 55-63 | "Code of this figure" | delete here. The code stays under the same figure on `dynamical-correlators.md`. |
| 65-77 | "## Backends", "The keyword `itensor_version=`" | keep the four bullets and the ED sentence. Add one sentence: what each backend supports is the capability table of `ROADMAP.md` on GitHub. |
| 79-82 | "A few methods are experimental" | keep (KEPT: an experimental result is checked with a second method) |
| 82-88 | "To silence the warning" and its code | delete. Borderline: it is standard Python, and the sentence above already names `ExperimentalWarning`. |
| 90-113 | "## Contents of the guide" | replace by "How to read the guide", about 12 lines: the path of section 1 in one paragraph, and one line for each of the two last groups. |

### `models.md`, becomes "Models and Hamiltonians" (101 to 120)

| Lines | Anchor | Action |
|---|---|---|
| 1-18 | intro and the table of chain classes | keep |
| 20-25 | "The spin operators of a spinful fermion are" | keep (KEPT: $\Delta_i=\tfrac12c_{i\uparrow}c_{i\downarrow}$ and the zero operator on a site that lacks it) |
| 27-30 | "`Spinful_Fermionic_Chain` stores each orbital as two spinless sites" | keep what each class is. The sentence "so `Spinful_Fermionic_Chain` is the default choice" waits for open fact F1 below. |
| 31-33 | "`Mixed_Spin_Fermion_Chain` is for models with a true local moment" | keep, link to the Kondo lattice of the cookbook |
| 35-44 | "`Mixed_Spin_Fermion_Chain` also runs with `mode="ED"`", the Jordan-Wigner formula | to `cookbook.md`, "Kondo lattice", as two sentences (KEPT: the string runs over the fermion sites only, and the spins commute with the electrons) |
| 46-56 | the `mc` example and "Both numbers are $-0.992144$" | delete. The cookbook entry has an example. |
| 56-62 | from "The conserved sectors are the total $2S^z$" | delete (availability, `ROADMAP.md`) |
| 64-74 | note "Backends" | delete (availability, `ROADMAP.md`). The two bullets on `SpinBoson_Chain` and on a boson site without 4 levels are not in `ROADMAP.md`: to DEV 4.1 |
| 76-88 | "Every chain has the methods of this guide. A few methods exist only" | delete. Each method is on its own page. |
| 90-101 | "Every constructor takes `itensor_version=`" | delete. `solver.md` 39-40 says it. |
| new | "## Writing a Hamiltonian" | from `operators.md` 1-51, see there |

### `operators.md`, becomes the Reference page "States and operators" (168 to 105)

This is the first symptom the author named. Lines 53-168, 116 lines of
reference, leave Getting started.

| Lines | Anchor | Action |
|---|---|---|
| 1-26 | intro, the Heisenberg chain, "Any sum of products of local operators is allowed" | to `models.md`, "Writing a Hamiltonian" |
| 26-27 | "`h.get_dagger()` returns $h^\dagger$" | to `models.md` (KEPT) |
| 27-29 | "It is best to write $H$ in units where its largest coefficient is of order 1" | to `models.md` as one sentence, without the clause on thresholds (KEPT: real-time routes need it) |
| 31-51 | "## Shortcuts" | to `models.md`. Name the fermion Hamiltonian `hf`, so that `h` stays the Heisenberg chain. |
| 53-60 | "## Operators", "On an operator `A`, `A.simplify()`" | shorten to three lines (KEPT: a `False` from `A.is_hermitian()` can be wrong, `sc.is_hermitian(A)` checks numerically) |
| 62-69 | "`sc.toMPO(A)` builds the matrix product operator" | keep |
| 71-94 | "## States and operators" and its table | keep. Open the page with a block that builds `sc`, `h` and `wf`. |
| 96-98 | "A state remembers the backend that made it" | keep (KEPT: give `mode="ED"` to `overlap` and `aMb` for ED states) |
| 98-101 | "`exponential` needs a Hermitian or an anti-Hermitian `A`" | keep as one sentence |
| 101-108 | "On DMRG, `applyinverse` solves $Ax=\psi$ by two-site sweeps" | shorten to "solved iteratively, and it warns when the residual stays above the tolerance". The rest: delete (`docs/development.md` has `inverse_solver`) |
| 110-119 | "The elementwise products are taken in the computational basis" | shorten to three lines (KEPT: `maxm=` of the result, and the sign caveat for fermions). Method names: delete (`docs/development.md`, "Implicit imaginary-time steps and elementwise products") |
| 121-145 | "## Sums of states kept as a list" | shorten to the idea and the code, about 25 lines. Build `wfs` and define `s2` in the block. |
| 147-150 | "On 10 spins with `maxm=8` the contracted state has lost" | delete |
| 152-157 | "The result is exact against truncation, but not against cancellation" | shorten to one sentence (KEPT: nearly cancelling coefficients lose digits, the calls warn and switch to the exact sum) |
| 159-168 | the keyword list `coefs`, `tol`, `info=True`, `s.contract(method=...)` | keep `coefs` and `s.contract()`. The rest: DOC (`docs/development.md` 4.12 has the mechanism) |
| new | "## Copies and auxiliary problems" | from `solver.md` 82-98 |

### `ground-state.md`, the model page (241 to 235)

These edits make the model obey the rules it is the model for. They are
question 6. Without the author's yes the page is not touched.

| Lines | Anchor | Action |
|---|---|---|
| 36-37 | "and `sc.gs_certificate` holds the numbers" | delete the clause |
| 40-42 | "`sc.dmrg_method = "CBE"`" | delete the bullet. The closing sentence at 49-50 names the solver page for it. |
| 48-50 | "The chain stores the ground state" | keep, the link goes to "Converging the ground state" |
| 85 | "and a zero state raises `ValueError`" | delete the clause |
| 106-108 | "In a conserved $S^z$ sector" | delete the sentence. Keep the array shapes (KEPT: $3\times n$ against $n\times 3$). |
| 117 | "`cdc = fc.vev(...)` on a fermionic chain fc" | build `fc` in the block |
| 177-183 | "Here `fc` is a `Fermionic_Chain` and `hc`" | build both in the block, with a Hamiltonian |
| 190-191 | "the charge gap $E_0(N+1)+E_0(N-1)-2E_0(N)$" | keep the name, link to "Gap to another particle number", the home of the formula |
| 192-196 | "The same calls work with `mode="ED"`" | keep the first sentence. "by about 4 times at $n=60$": delete. |
| 207 | "within $3\times10^{-10}$" | keep. It is the agreement of a figure with its reference. |
| 221-236 | "Inside a sector, every operator must conserve the charge" | keep. Replace `fc.wf0` by `fc.get_gs()` and run it. |
| 238-241 | note "Backends" | delete (availability, `ROADMAP.md`) |

### `excited-states.md` (322 to 215)

| Lines | Anchor | Action |
|---|---|---|
| 3-5 | "On this page we compute the low-energy spectrum" | reword without "non-Hermitian and generalized eigenproblems". Build `sc`. |
| 7-29 | "## Low-lying spectrum" up to "or `mode="ED"` on a smaller chain" | keep |
| 29-32 | "A state whose variance is above $10^{-10}$" | delete (`.claude/rules/thresholds.md`, `docs/numerical_changes.md`) |
| 34-36 | "`n`: the number of states" | keep, without the `ValueError` clause |
| 37-38 | "`scale`: the weight of the penalty" | DOC |
| 39-40 | "`purify=True`" | keep |
| 42-49 | "an open spin-1 Heisenberg chain", `s1` | keep, build `s1` in the block |
| 51-77 | figure "Haldane gap and edge states" | keep. This page is the home of the Haldane gap. |
| 79-93 | "## Ground-state degeneracy" up to the code | keep |
| 95-109 | "The width is $w=\mathrm{tol}\cdot s$" | shorten to three sentences (KEPT: `tol` is relative to the energy scale per site, default `1e-3`; choose it relative to the finite-size splitting; a count far from an integer warns naming `tol`; `mode="ED"`). The rest: delete (`docs/numerical_changes.md`), `nmax`: DOC |
| 110-112 | "For a non-Hermitian $H$ the count is over the real parts" | to `non-hermitian.md` |
| 114-134 | "The states of the manifold are `sc.get_gs_manifold`" | keep, without `nmax`. Build the Ising chain under its own name `ic`. The link at 133-134 stays as the last sentence. |
| 136-140, 151-153 | "## Gap to another particle number" and its code | keep, build `fc`. Add the formula of the charge gap here. |
| 141-149 | "It solves $H_\lambda=H+\lambda(A-A_0-d)^2$" | shorten to the definition $\Delta(d)=E_0(A_0+d)-E_0(A_0)$. The penalty and its doubling: DOC |
| 155-158 | "`Fermionic_Chain`, `Spinful_Fermionic_Chain` and the native" | keep "`d=2` is the cost of adding a pair". The class list and `ValueError`: delete |
| 158-161 | "The conserved sectors give the same energies directly" | keep as one sentence |
| 163-166 | "## Non-Hermitian Hamiltonians" | delete, heading included |
| 168-214 | "## Spectrum from time evolution" | to `open-systems.md` |
| 216-227 | "## Generalized eigenvalue problem" | keep as the last short section. Add one clause saying what $A$ is in practice (the overlap matrix of a non-orthogonal basis). Borderline: the section has no physics example, and it could go to "States and operators". |
| 228-232 | "A non-Hermitian $H$ is also accepted" | the non-Hermitian clause to `non-hermitian.md`, the rest delete |
| 234-240 | "After this call the chain stores the generalized eigenstate" | keep (KEPT: later results use this state, call `restart()`). The clause "with left and right states" at 236-237 goes with 228-232. |
| 242-278 | "## Effective low-energy Hamiltonians" | keep. Build the Hubbard dimer in the block in place of the comment at 262-263. This page is the home of $J=4t^2/U$. |
| 280-296 | the keyword list | keep `n`, `projector` (KEPT: without it $J$ is 40% too large at $U=t$), `operators`, `mode`. `tol` and `method`: DOC |
| 298-322 | example pointer and figure | keep |

### `starting-states.md`, becomes "Trial and free-fermion states" (198 to 120)

| Lines | Anchor | Action |
|---|---|---|
| 1-5 | intro | reword for the new content |
| 7-39 | "## Starting from a given state" up to "Start from a random state there" | to `solver.md` |
| 41-57 | "A state can also be taken as it is, without sweeping" | keep, as the first section "A trial state". Build `sc`, `h`, `n`. |
| 59-63 | "Two more states are useful here" | to `solver.md` |
| 65-102 | "## Saving a state to a file" | to `solver.md` |
| 104-135 | "## Free-fermion states" up to the penalty | keep. Name the hopping matrix `hmat` and the Hamiltonian `h`. |
| 137-143 | "up to an error of roughly the square root of `eigval_cutoff`" | keep the rule (KEPT). "on a 40-site chain ... 2.6e-5 ... 1.4e-6" and "a test of the MPS machinery": delete |
| 143-174 | Gutzwiller, the BdG state, the Kitaev chain | keep (KEPT: with degenerate end modes the state is one of the two, of definite parity) |
| 176-185 | `h=`, `nf=`, `delta=`, `cm=`, `gutzwiller=True` | keep |
| 186-188 | `eigval_cutoff` | keep as one line |
| 189-192 | `maxblocksize`, `maxm=`, `cutoff=` | DOC |
| 193-198 | `mode="ED"`, the examples | keep |

### `mean-field.md` (76 to 72)

| Lines | Anchor | Action |
|---|---|---|
| 1-38 | the decoupling, the constant, `m0` | keep, build `sc` (KEPT: the constant at 28-32 and the staggered `m0`) |
| 39-43 | `mix`, `maxerror`, `maxite`, `mixmode` | shorten to `mix` and `maxerror`. The rest: DOC |
| 46-76 | figure, `decompose_spin_hamiltonian` | keep (KEPT at 55-58: the squares are $\langle H\rangle$ of the original $H$) |

### `correlators.md` (97 to 85)

| Lines | Anchor | Action |
|---|---|---|
| 1-8 | intro | shorten to two lines |
| 10-35 | "## Four-point correlators" | keep, build `fc` |
| 21-24 | "`ctmode` chooses the method" | delete (`docs/development.md`, "The four-point tensor as batched GEMMs") |
| 37-56 | "## Operator distributions" | keep. Reword 48-49 so that it does not need the later page: "computed by a polynomial expansion". |
| 57-60 | "`delta` ... not calibrated as a broadening" | keep (KEPT) |
| 60-62 | "`get_distribution_moments` returns raw Chebyshev moments" | DOC |
| 62-65 | maximum-entropy reconstruction | shorten to one clause with a link to `post-processing.md`, its home |
| 67-90 | figure | keep |
| 92-97 | "The many-body density of states ... is not a distribution of this kind" | shorten to one sentence |

### `entanglement.md` (206 to 190)

| Lines | Anchor | Action |
|---|---|---|
| 1-66 | intro to "Mutual information" | keep, build `sc`. Say once that the entropies need a DMRG state (26-27 and 42-43 are the same remark). |
| 68-114 | "## Central charge" | keep. 84-89: keep the rule on the even-odd term (KEPT) and one number. This page is the home of the central charge. |
| 116-145 | "## Participation entropy" | keep. 126-130: one clause. 143-145: delete. 137-141: keep `q`, `maxm` (KEPT), `mode="ED"`. |
| 147-175 | "## Single-particle correlation matrix" | keep, build `fc`. This page is the home of the correlation matrix and of the natural orbitals. |
| 176-177 | "`T` at finite temperature" | to `thermal-averages.md` |
| 178-180 | `operators` | keep |
| 181-184 | `dmmode` | DOC |
| 185-206 | figure | keep |

### `topology.md` (100 to 95)

| Lines | Anchor | Action |
|---|---|---|
| 1-2 | title | add two lines of intro |
| 3-30 | "## Many-body Berry phase" | keep. Give `h_of(phi)` in the code, three lines. Build `fc`. |
| 31-52 | the three-panel figure | move the block below "## Fermion parity", so that no panel is shown before its section. Each section refers to its panel. |
| 54-68 | "## Single-particle Berry phase" | shorten to 10 lines, as the non-interacting reference of the many-body phase. Borderline: it acts on a Bloch matrix and could go to `post-processing.md`. |
| 70-100 | "## Fermion parity" | keep. 86 `fpmode="iterative"`: DOC. This page is the home of the fermion parity. |

### `fidelity.md` (72 to 68)

| Lines | Anchor | Action |
|---|---|---|
| 1-28 | definition, estimators | keep, build `sc`, `n`, `h0`, `h1` (KEPT at 21-28: the default estimator is not the formula shown) |
| 29-36 | `dl`, `n`, `delta`, `mode` | keep `dl` and `mode`, shorten the rest to one line |
| 38-72 | figure | keep (KEPT at 56-62: one sentence on the split degeneracy of the open chain) |

### `dynamical-correlators.md` (263 to 235)

| Lines | Anchor | Action |
|---|---|---|
| 1-27 | intro, "## The quantity", the definition, the sum rule | keep, build `sc` and `n` (KEPT at 13-24: the convention of every number returned) |
| 28-29 | "For EX and SECTOR ... the missing weight" | delete. `correlator-methods.md` 205-209 says it. |
| 29-30 | "or the state set with `set_gs()`" | keep |
| 44-46 | string pairs `name="ZZ"` | DOC |
| 48-49 | "A `delta` of zero or below raises" | delete |
| 50-51 | `submode`, default KPM | keep, with a link to "Choosing a correlator method" |
| 52-54 | the submodes ED accepts | delete (`correlator-methods.md`) |
| 56-61 | defaults of `es` and `delta`, the KPM line shape | keep (KEPT: needed to compare peak heights). This page is the home of the line shape. |
| 63-115 | "## Dynamical spin structure factor" | keep (KEPT at 95-99: the standing-wave momenta of the figure) |
| 116-128 | `get_spin_spectral_function` | keep. Give `nex=20` a comment. 124-128: one clause naming the SECTOR method with its link. |
| 129-132 | `get_full_SS_correlator` | keep as two lines |
| 134-186 | "## Single-particle spectral function" | keep, build `fc` and `hc`. 162-165: keep the shift by $\mu$ (KEPT). 165-166: delete. 183-185: keep. |
| 187-192 | "### Local density of states", the first lines | delete 189-192, a second copy of 143-146 |
| 193-221 | the CDW figure | keep. 206-210: shorten (KEPT: the captured weight is part of reading the plot). |
| 222-247 | the Hubbard figure | keep, under its own heading "### Mott gap of the Hubbard chain" (KEPT at 227-237: the two forms of $U$ change $\mu$) |
| 249-257 | "## Any pair of operators" | keep |
| 259-263 | pairs given as `sc.toMPO(A)` | DOC |

### `real-time.md` (133 to 105)

| Lines | Anchor | Action |
|---|---|---|
| 1-34 | intro, code, keywords, accuracy | keep. Build `h0` and `h1` in the block (a staggered field and the Heisenberg chain). |
| 36-57 | light-cone figure | keep |
| 59-76 | "## Local quench" | keep (KEPT at 75-76: $A|\psi\rangle$ is not normalized) |
| 78-85 | "## Evolved states" | keep (KEPT at 83-84: `evolve_WF` applies $e^{+iht}$). Check the module names `timeevolution` and `timedependent` by running. |
| 87-90 | "## Non-Hermitian quench" | delete, heading included |
| 92-98 | "## Choosing the propagator", `"TDVP"` | keep (KEPT: on `itensor_version=2` it is replaced by `"MPO"`, which is less accurate at the same bond dimension) |
| 99-105 | `"TDVP_GSE"` | keep when to use it. The three settings: DOC |
| 106-117 | `"TDVP_CBE"` | shorten to when to use it, with a link to `solver.md` for the bond expansion. The backend clause: delete |
| 118-133 | `"TEBD"`, `"AUTO"`, `"MPO"`, the closing lines | keep (KEPT: TEBD is for nearest-neighbor $H$, so the native Hubbard chain) |

### `thermal-averages.md` (42 to 50)

| Lines | Anchor | Action |
|---|---|---|
| 1-32 | the quantity, the three methods, the ED calls | keep. This first page of the group gives its map. Build `sc`, `n`. |
| 33-36 | "The default `vev` on a DMRG chain raises at `T>0`" | keep as one clause (KEPT: `mode="ED"` is needed), and the limit of about 2000 states |
| 37-39 | "12 spins 1/2 take a few seconds" | delete |
| 39-42 | the ED reference for `metts_dynamical_correlator` | keep |
| new | one sentence | from `entanglement.md` 176-177: `get_correlation_matrix(T=)` uses exact eigenstates |

### `purification.md` (78 to 65)

| Lines | Anchor | Action |
|---|---|---|
| 1-25 | the construction, the code | keep |
| 27-33 | "`tc.MBChain`" | keep (KEPT: a dynamical correlator on `tc.MBChain` is not the thermal one; call `tc.get_gs()` again after a change of `tc.T`) |
| 33-34 | "accurate to about $10^{-6}$ relative at the defaults" | keep |
| 36-38, 53-54 | `anneal_step`, `tc.MBChain.maxm` | keep |
| 39-48 | `anneal_method` and its default rule | shorten to one line, "`"taylor"` or `"implicit"`". The rule: delete (`docs/development.md`, "Implicit imaginary-time steps") |
| 49-52 | `anneal_options` | DOC |
| 56-78 | example, the specific-heat figure | keep |

### `metts.md` (150 to 95)

| Lines | Anchor | Action |
|---|---|---|
| 1-15 | intro, "## Imaginary-time evolution", the projection | keep. This page is the home of imaginary-time evolution. |
| 16-27 | "Each eigenstate decays as", the panels, the trapezoid rule | shorten to one sentence with the credit (the steps grow with $\tau$, so their number grows as $\log\tau$). The formula: delete (`docs/development.md`, "Implicit imaginary-time steps") |
| 28-35 | the code | keep, build `neel` in the block |
| 36-43 | "In `examples/...imaginary_time_log_grid` the Neel state ... reaches $\tau=1000$ in 72 steps" | keep the example pointer, delete the numbers |
| 45, 51-53 | `nsteps`, `shift` | keep (KEPT: `shift` must be the ground-state energy) |
| 46-50 | `tau0`, `order` | DOC |
| 55-56 | "It works with `itensor_version=3`" | keep only "for a Hermitian $H$" |
| 58-87 | "## METTS", the code, the error, `nsamples`, `nwarmup`, `dbeta_half_step`, `basis_ops` | keep (KEPT at 78-79: the error is too small for correlated samples) |
| 88-89 | `njobs` | DOC |
| 90-97 | `itime`, `itime_options` | `itime` and its default rule: delete (`docs/development.md`, "Implicit imaginary-time steps", around `metts_plan`). `itime_options` is not recorded there: DOC |
| 99-138 | "METTS works with ... It also raises if the samples cannot leave one sector" | shorten to three sentences (KEPT: METTS is for spin chains, and a fermion model is sampled as a spin chain through the Jordan-Wigner transformation; a collapse basis that cannot leave a sector of a charge that $H$ conserves is refused, and the default `("Sz","Sx")` works on a spin chain; on a boson chain use `("N","X")`). The catalogue of refusals: to DEV, a new subsection "METTS: the collapse bases that are refused" after "Implicit imaginary-time steps and elementwise products". It is not recorded there. |
| 139-150 | real-time thermal correlators | keep |

### `infinite-chains.md` (305 to 245)

| Lines | Anchor | Action |
|---|---|---|
| 1-48 | intro, "## Building the Hamiltonian" | keep (KEPT at 45-47: the $J_1$-$J_2$ chain needs a two-site cell) |
| 49-53 | fermionic infinite chains | shorten to two lines |
| 55-80 | "## Two solvers", the keywords | keep. 66-69: one clause. 72-73: delete. |
| 82-92 | `converged`, the warning, the advice | keep, and say the dimerization of iDMRG on a one-site cell here only (131-139 repeats it) |
| 94-115 | energy figure | keep |
| 117-152 | "## Static correlators" | keep, with an opening sentence at 118 (KEPT at 126-129 and 141-143) |
| 154-217 | "## Excitations", "## Dynamical structure factor" | keep. 166-167 and 188-191: one clause each. 183-187: keep. |
| 219-228 | "## Local gap estimate" | shorten to one sentence at the end of "Excitations" (KEPT: the estimate is about 10% too high). Heading: delete |
| 230-259 | "## Dynamical correlators" | keep, add `import numpy as np` (KEPT at 245-257: take the real part, the convention differs from the finite chain) |
| 261-300 | "## Operators on the state, overlaps and sums" | shorten to 25 lines: the fidelity per site with its link to `fidelity.md`, `apply_operator`, the sum and the remark on the cat state. 288-290: delete. |
| 302-305 | "the returned chain is not a ground state" | keep as one sentence |

### `open-systems.md` (76 to 110)

| Lines | Anchor | Action |
|---|---|---|
| 1-24 | the Lindblad equation, the doubled chain | keep |
| new | "## Spectrum from time evolution" | from `excited-states.md` 168-214, as the method of this page. 170-178: keep. 181-185: use the Lindbladian of this page as the example. 188-190: keep (KEPT: `res` is not an error bar). 190-192, "3 to 40 times larger ... to $10^{-5}$": delete. 192-194: keep. Keywords: keep `G`, `nk`, `dt`, `exact_residuals=True`, `mode="ED"`. `alpha` and `gram_tol`: DOC. The note at 210-214: delete. Add one sentence: with $G=-H$ the same call gives the low levels of any $H$. This page is the home of `get_krylov_spectrum`. |
| 25-51 | the steady state, the gap, the spin current | keep. 46-48 repeats the meaning of `res`: delete. |
| 51-60 | "The keywords are those of `get_krylov_spectrum`" | keep `dt` and `mode="ED"`. `substeps`: DOC |
| 62-72 | conserved sectors, `start=(psi, phi)` | shorten (KEPT: without it there are several steady states) |
| 74-76 | note | keep one clause: spin and boson chains |

### `non-hermitian.md` (164 to 150)

This page takes the last non-Hermitian material from the other pages. With
it the second symptom is closed: `excited-states.md` 4, 110-112, 163-166,
168-214, 228-237, `solver.md` 77-78, `operators.md` 99-108,
`real-time.md` 87-90 and `correlator-methods.md` 250-253 are each moved
here, moved to `open-systems.md`, or deleted.

| Lines | Anchor | Action |
|---|---|---|
| 1-19 | intro, "## Levels and left and right states" | keep. Say "gain and loss, complex or non-reciprocal hopping" once (3-5 and 12-13). |
| 20-28 | "`gs_energy()` detects a non-Hermitian $H$" | shorten to two sentences, with a link back to imaginary-time evolution on `metts.md` |
| 28-48 | the code, `get_nh_levels`, the residual check | keep, build `fc` with the staggered imaginary potential (KEPT at 46-48: the energy is not a variational bound) |
| 50-52, 58-60 | `tol`, `ntries`, `fc.maxm` | keep |
| 53-57 | `fc.nh_gs_method` and the fallback between routes | keep the keyword in one line. The fallback: delete (`.claude/rules/non-hermitian.md`) |
| 62-69 | note "Backends" | delete (availability, `ROADMAP.md`) |
| 71-72 | example | keep |
| new | three lines in this section | from `excited-states.md` 110-112 (`get_gs_degeneracy` counts over the real parts, `dmode="complex"`) and 228-237 (`gs_energy_generalized` accepts a non-Hermitian $H$) |
| 74-86 | "## Excited states" | shorten to five lines (KEPT: check a degenerate spectrum against `mode="ED"`) |
| 88-90 | `recursive`, `ncv` | DOC |
| 92-115 | skin-effect figure | keep. The figure id stays `excited-states_nonhermitian`. |
| 117-139 | "## Real-time evolution" | keep, build `h0`, `h1` |
| 141-152 | "The overlap $\langle L(t)|R(t)\rangle$ is conserved" | shorten to two sentences (KEPT: the drift checks the truncation, and `dt` is checked by halving it). The thresholds: delete (`docs/development.md` 4.15) |
| 154-164 | "## Dynamical correlators" | keep, shortened (KEPT: `E_max`) |
| new | closing list | the calls of the Hermitian pages that also work here, each with its link back |

### `kondo.md`, becomes "STM spectra of spins" (392 to 250)

| Lines | Anchor | Action |
|---|---|---|
| 1-36 | intro, "## Second order" | keep |
| 38-50 | "## Third order" | keep, with the two numbers of the paper as the validation |
| 51-57 | "In a field the code departs from the paper in one place" | shorten to one sentence (KEPT: a reader who compares with eq. 25 of the paper needs it) |
| 59-95 | keywords, the figure | keep (KEPT: every keyword at 59-68 changes the numbers) |
| 97-108 | "## Leading logs" | keep |
| 109-117 | "At $T>0$ the cutoff of each logarithm is averaged ... `mem_gb`, `sz_blocks`" | to DEV 4.8c. `sz_blocks` is not recorded there. |
| 119-134 | the code, "At the coupling of the paper the zero-bias peak is higher", where it fails | keep one number of 126-129 (KEPT at 129-134: it fails at the Kondo temperature and returns NaN with a warning, and the steps stay at the bare energies). Define $T_K$ in one clause, with a closing link to "The Kondo temperature" on `nrg.md`. |
| 135-136 | "derivation ... in `docs/new_methods/kondo_leading_log/`" | delete |
| 138-143 | `e_cut` | keep as three lines |
| 144-153 | how the check of `e_cut` is estimated, the Hubbard measurement | delete (`docs/development.md` 4.8c) |
| 155-166 | note "Backends", the JAX recipe | to `performance.md` as three lines. `XLA_PYTHON_CLIENT_MEM_FRACTION` and the memory numbers: to DEV 4.8c |
| 168-178 | "## ED and DMRG" | becomes "## Longer chains and finite temperature", together with 268-317. Keep two sentences: ED needs every eigenstate, DMRG works at $T=0$ and low $T$. |
| 183-195 | the two-time KPM route, `dt2`, `n_t2_half`, `dtau`, `n_tau_half` | to DEV 4.8c, with its four keywords. They are not recorded there. Borderline: it is the only route on `itensor_version=2`, which is frozen, so one sentence stays that names the route and says that a wrong time grid gives a wrong result without an error. |
| 197-214 | keywords with no default | keep `n_gs` (KEPT: it averages over a degenerate ground level), with a link to "Degenerate ground states". The rest goes with the route. |
| 216-241 | the TASK route | keep. 236-241: one sentence. |
| 243-261 | $T>0$ with TASK | keep the validity rule (KEPT: valid while the Boltzmann weight of the excited states stays small, and it raises above $10^{-3}$). The rest: delete |
| 263-266 | examples, one tip site | keep (KEPT) |
| 268-299 | "## Larger clusters at finite temperature" | keep 270-279 shortened and the code, inside the merged section. 296-298: delete. |
| 300-317 | `nkry`, `p_cut`, `su2`, `tol` | keep `nkry`, `p_cut` and 316-317. `su2` and `tol`: DOC |
| 319-360 | "## Hubbard chains" | keep (KEPT at 348-352: the ensemble). Link $4t^2/U$ back to `excited-states.md`. 352-355 waits for open fact F1. |
| 362-392 | "## Orbital-resolved IETS of a magnetic atom" | keep |

### `esr-stm.md` (210 to 175)

| Lines | Anchor | Action |
|---|---|---|
| 1-91 | intro, "## The signal", "## Saturation and the homodyne part" | keep. Rename the Planck constant at 14 to `hplanck`. |
| 92-97 | the homodyne cut at 30 widths | shorten to "the far background is not computed" |
| 99-116 | keyword list | keep, without `site_weights` (DOC) |
| 118-150 | "## Coupled spins" | keep |
| 152-172 | "## ED and DMRG" | keep, under the heading "## How many states are needed" |
| 173-187 | which states are needed | keep the rule, delete the mechanism |
| 189-195 | `mode`, `nstates`, `p_cut` | keep |
| 196-207 | `submode="KRYLOV"`, `method="floquet"` | one line each. The KRYLOV route links back to `kondo.md`, its home. |

### `kondo-screening.md`, becomes "Kondo screening" (642 to 170)

This page is about the Anderson impurity only, and it uses nothing of the
`ysr` module. The Kondo temperature of the Anderson model is defined here
by its formula, where the cloud needs it (113-115). The home of $T_K$ and
of its reading by NRG is `nrg.md`, which comes after the Kondo model on a
Wilson chain is built on "Spins on a metal".

| Lines | Anchor | Action |
|---|---|---|
| 1-6 | intro | reword for the new content |
| 8-68 | "## Kondo screening on a Wilson chain" | keep. Reword "We now ask a different question" at 10. This page is the home of the Anderson impurity on a Wilson chain. |
| 69-79 | `basis="gaussian"`, `reference_level` | to `wilson-chains.md` |
| 81-129 | "### The Kondo cloud along a real-space lead" | keep |
| 130-141 | numbers against the paper | keep the scaling with $1/T_K$, delete the list |
| 143-166 | keyword list | keep `L`, `Gamma`, `U`, `ed`, `half_filling`, `B`, `connected`, `imp`, and the rule for `maxm`. 150-151 and the measured numbers of 162-166: delete. The clause of `imp` at 159-161 on `ysr.kondo_chain` with $S>1/2$: to `spin-chains-metal.md`, as one line there that links back |
| 168-170 | example | keep |
| 172-202 | "### The Wilson chain keywords" | keep here, right after the code at 40-47: `n` odd (KEPT: an even `n` gives a wrong unscreened answer), `maxm` of 100 or more (KEPT: a broken symmetry looks like an unscreened moment), `mode="ED"`, `get_kondo_screening(imp=, bath=)`. `Lambda` and the rest: to `wilson-chains.md`. 189-196: to `wilson-chains.md`, without the measurements. |
| 203-296 | "## Open Wilson chains" | to `wilson-chains.md` |
| 297-541 | "## The Kondo resonance by NRG", "## A cluster of orbitals by NRG" | to `nrg.md` |
| 542-642 | "## A basis for impurity models" | to `wilson-chains.md` |

### `spin-chains-metal.md`, becomes "Spins on a metal" (206 to 200)

| Lines | Anchor | Action |
|---|---|---|
| new | "## One spin on a metal", about 45 lines | from `superconductors.md` 150-164 and 182-189: the Kondo model on a Wilson chain (`ysr.kondo_chain` without a gap), the composite tunneling vertex $X$, $dI/dV$ as its spectral function, and one sentence for `J*ysr.lambda_factor(Lambda)` and `fc.dos_factor` (KEPT: a factor 1.155 in $J$ otherwise). The snippet is new and has to be run. |
| 1-52 | intro, the chain with one spin on the metal | keep. 15-18 now points to the section above. (KEPT at 38-39: `fc.t_last` is the energy resolution) |
| 54-101 | "## Several spins on the metal" | keep. 82-86: one line. 89-93: one clause. 94-98: one clause with a link to TASK on `correlator-methods.md`. |
| 103-153 | "## A spin chain between two leads" | to `ysr-chains.md` |
| 155-182 | "## An Anderson level in the chain" | keep, link back to `kondo-screening.md` for the Anderson impurity |
| 183-194 | the NRG route, the Friedel sum rule | to `nrg.md`, leave one sentence with the link |
| 196-206 | keywords | keep |

### `nrg.md`, new, "The Kondo resonance by NRG" (275 to 180)

Lines are those of `kondo-screening.md`, but for the first row.

| Lines | Anchor | Action |
|---|---|---|
| `superconductors.md` 256-285 | "### Two Kondo temperatures", "Let us now see how $T_K$ is read" | becomes the first section, "## The Kondo temperature", about 30 lines: keep the definitions at 258-264 and the code at 266-274, one number of 276, and `B`, `keep`, `definition`. `n`, `Lambda`, `J` at 278-279: one line with a link back to "One spin on a metal". `beta_bar` and `window`: DOC. This is the one home of $T_K$. |
| 297-312 | "## The Kondo resonance by NRG" | keep. 305-308 becomes a link back to "One spin on a metal". This page is the home of the unitary height of the resonance. |
| 314-325 | the first code block | keep |
| 327-338 | "There are two ways to start the iteration" | keep |
| 339-341 | "on seven to ten spins the bond basis at the hand-over needed 300 to 400 states" | delete, keep "raise `m` and `fc.maxm` until the spectrum stops changing" |
| 343-358 | the second code block, the lowest doublet | keep (KEPT at 354-358: keeping only the lowest states is not a controlled shortcut) |
| 360-374, 389-393 | `head`, `nz`, `keep`, `T` with `tip_fermi`, `m`, `nkry` | keep, one line each |
| 375-388, 394-398 | `symmetric`, `su2`, `join` | DOC (`.claude/rules/kondo.md`, `docs/development.md` 4.8j) |
| 399 | `b`, `omega0` | one line with a link to z-averaging on `wilson-chains.md` |
| 404-430 | "## A cluster of orbitals by NRG" | keep |
| 432-458 | the first route, dense Fock matrices by hand | shorten to one sentence that names `nrgspectral.impurity_didv` as the exact reference of a small cluster. The 27 lines of code: to DEV 4.8j. Borderline: the function loses its guide example. |
| 460-470 | why the second route | shorten to two sentences |
| 471-485 | the function form of the cluster | delete |
| 486-504 | the chain form, the agreement | keep, with the Hamiltonian of the dimer written in the block |
| 506-540 | keyword list | keep `v`, `tips`, `mu`, `keep`, `nz`, `b`, `T`. `keep0`, `maxm`, `starts`, `sector`, `k0`, `nh`, `info`, `device`, `didv_from_twists`: to DEV 4.8j. `didv_from_twists` is not recorded there. |
| new | "An Anderson level" | from `spin-chains-metal.md` 183-194 |

### `superconductors.md`, becomes "A magnetic atom on a superconductor" (676 to 260)

This is the one physics page that stays above 250 lines, so each section
has its own target: the intro 6 lines, "Spin excitations on a
superconductor" 62, "Relaxation of an excited spin" 18, "A magnetic atom
on a superconductor" 40, "The STM spectrum" 36, "Higher spin and magnetic
anisotropy" 30, the continuum 6, "The width and height of a YSR peak" 50
with its keywords, "A ground state of definite parity" 15. If the author
wants it under 250, the candidate is to give "Spin excitations on a
superconductor" and the relaxation a short page of their own, since they
need no Wilson chain. That is a new page, so it is the author's question.

| Lines | Anchor | Action |
|---|---|---|
| 1-7 | intro | reword for the new content |
| 9-62 | "## Spin excitations on a superconductor", the current, the code, "This is the spin 5/2 of Fe-OEP-Cl on Pb" | keep, with the keywords of 87-96 right after the code. The last sentence of 49-61, on the Lorentzian weight of each peak: shorten to "$\gamma$ sets the height of a peak and not its position" |
| 63-77 | "The gap also protects an excited spin" | keep, under its own heading "### Relaxation of an excited spin", with the formula of $R_{fi}$, in about 12 lines |
| 79-85 | "This is second order in the exchange with the substrate" | shorten to 4 lines (KEPT: no YSR state, no Kondo effect, thermal occupations, valid at small $\rho J$) |
| 87-96 | keyword list | keep `Delta_s`, `Delta_t`, `gamma`, `T`, `U`. `de`: DOC |
| 98-134 | "## A magnetic atom on a superconductor" up to "`examples/kondo/ysr_state_on_superconductor` scans it" | keep |
| 135-148 | "The ratio $\Delta_c/T_K$ depends on how $T_K$ is read" | shorten to one sentence with a link back to "The Kondo temperature" on `nrg.md` |
| 150-164 | "The STM spectrum comes from the composite tunneling operator" | to `spin-chains-metal.md`. Keep three lines here, under a new heading "### The STM spectrum": the same $X$, with a gap, gives the peaks at $\pm\lvert E_\mathrm{odd}-E_\mathrm{even}\rvert$ with different heights and the coherence peaks. The rows down to 213 belong to this heading. |
| 166-180 | the code, the 4-site chain, `tip_convolution` | keep |
| 182-189 | `J`, `mesh` | one clause with a link back |
| 190-204 | `Delta` and `fc.reaches_gap`, `Lambda`, `n`, `U`, `delta`, `nrestart` | keep `Delta` (KEPT: the chain must reach below the gap), `U`, `delta`, `nrestart`. `Lambda`, `n` at 192-194: one clause with a link to `wilson-chains.md` |
| 205-208 | "`maxm=64` and `maxm=128` differ by 5e-7" | delete, keep "they need a converged `maxm`" |
| 208-213 | the widths are not computed | keep |
| 214-255 | "### The mesh of the band" | to `wilson-chains.md` |
| 256-285 | "### Two Kondo temperatures" | to `nrg.md`, see there |
| 286-322 | "### Higher spin and magnetic anisotropy" | keep. 314-319: without `sectors` and `observables`. 321: delete. |
| 323-356 | "### Scans over the gap and the anisotropy" | to `wilson-chains.md` |
| 357-386 | "### The continuum above the gap" | keep 375-377 (KEPT: the chain must reach below $\Delta$, and the YSR state takes weight from the gap edge) and `nz` in one line. The method: to `wilson-chains.md` |
| 387-427 | "### The width and height of a YSR peak" | keep |
| 429-449 | the parity mixture, `parity=True`, `parity_ground_state` | keep as "### A ground state of definite parity", about 15 lines (KEPT: a mixture gives a false zero-bias peak). The `"auto"` rule: delete (`docs/development.md`, "A ground state of definite parity") |
| 450-468 | `pad_bonds="full"`, `expand_bonds`, `expand_rounds` | to `correlator-methods.md`, with TASK, as four lines. The numbers: delete |
| 470 | `rate_parameters` warns | delete |
| 472-483 | keyword list | keep `gamma_tip`, `gamma_tip_from_GN`, `Gamma1`, `Gamma2`, `T`, `Delta_t`. The rest: DOC |
| 485-676 | "## Several magnetic atoms", "## A spin chain on a superconducting island" | to `ysr-chains.md` |

### `ysr-chains.md`, new, "Chains and islands on a superconductor" (243 to 215)

| Lines | Anchor | Action |
|---|---|---|
| `superconductors.md` 485-558 | "## Several magnetic atoms: the surrogate bath" | keep |
| 559-570 | `parity=True` again | one sentence with a link back |
| 572-600 | keywords, validity | keep, without `nstates` (KEPT at 591-598: the surrogate misses the Kondo logarithm when $D\gg\Delta$). 599-600: delete |
| 604-671 | "## A spin chain on a superconducting island" | keep (KEPT at 658-660: a sector solve can stop at the wrong parity) |
| 672-674 | `nkry` numbers | delete |
| `spin-chains-metal.md` 103-141 | "## A spin chain between two leads" | keep |
| 142-151 | `subgap_energies` raises, the superconducting lead, `ground_level` | 142: delete. 143-147: one clause. 148-151: one line with a link to "Degenerate ground states". |

### `wilson-chains.md`, new, "Wilson chains and impurity solvers" (about 450 to 230)

| Source | Anchor | Action |
|---|---|---|
| `kondo-screening.md` 172-202 | "### The Wilson chain keywords" | the part on `Lambda` and the length, 15 lines, as "## The Wilson chain" |
| `superconductors.md` 214-255 | "### The mesh of the band" | shorten to 20 lines: $A_\Lambda$, `lambda_factor`, `mesh`, `z`. 241-251: delete (`docs/development.md` 4.8f) |
| `superconductors.md` 357-374, 379-386 | z-averaging | 20 lines as "## A smooth continuum": `nz`, `b`, `delta_sub`. This page is the home of z-averaging. |
| `superconductors.md` 323-356 | "### Scans over the gap and the anisotropy" | shorten to 15 lines with a link to the warm starts of `solver.md`. 348 and the keywords at 350-355: DOC |
| `kondo-screening.md` 203-296 | "## Open Wilson chains" | shorten to 55 lines. 252-256: keep the exact check, delete the list of arrays. 258-270: keep short. 272-287: without `nsub`. 288-295: keep (what is neglected). Borderline: the spin-boson model is physics, and it stays with the open chain that defines it since it has no page of its own. |
| `kondo-screening.md` 542-642, 69-79, 189-196 | "## A basis for impurity models" | shorten to 60 lines. Name the matrix `hmat`. Keep the exactness and the trade against a larger MPO, `fixed=`, `natural_basis()` in six lines, and one sentence that the best `reference_level` is not settled. The measured gains, the attributes, `eigval_cutoff` and `maxblocksize`: delete, with a link to "Free-fermion states" |

### `solver.md`, becomes "Converging the ground state" (102 to 160)

| Lines | Anchor | Action |
|---|---|---|
| 1-7 | intro | reword, build `sc` |
| 9-25 | "## Sweep schedule", `maxm`, `nsweeps`, `cutoff`, `noise` | keep |
| 26-35 | `bond_ramp` | shorten to one line. 32-35: delete (`.claude/rules/session.md`) |
| 36-43 | `verbose`, constructor keywords, the stored state, `restart()` | keep. This is the one home of the constructor keywords. |
| new | "## Starting from a given state" | from `starting-states.md` 7-39 and 59-63. 30-32 ("It does not make the solve faster in the cases we tried"): delete. 33-36: keep (KEPT: a warm start can stay in the wrong sector across a level crossing). 37-39, the numbers: delete. |
| 45-69 | "## One-site updates with bond expansion" | keep, 47-57 shortened to six lines. This is the home of the bond expansion. |
| 70-78 | the sector remark, note "Backends" | delete (availability, `ROADMAP.md`) |
| 80 | example | keep |
| new | "## Saving a state to a file" | from `starting-states.md` 65-95. 85-88: delete. 96-102: delete, keep "the file loads on a chain with the same sites". |
| 82-98 | "## Several chains" | to `operators.md` |
| 100-102 | note "Backends" | delete |

### `correlator-methods.md` (253 to 170)

| Lines | Anchor | Action |
|---|---|---|
| 1-55 | intro, "## The methods", from "`"KPM"` (default): the Kernel Polynomial Method" | keep, each bullet at most three lines. Build `sc` and `es`. The clauses "It needs `itensor_version=3`, `"python"` or `"julia_live"`" at 42 and 52-53: delete (availability, `ROADMAP.md`) |
| 56-59 | `"maxent"` | one line with a link to `post-processing.md` |
| 60-80 | `"CVMimag"` | shorten to one line: experimental, prefer `"CVM_explicit"`. The rest: delete (`.claude/rules/dynamics.md`, `docs/numerical_changes.md`) |
| 82-116 | the rule of thumb, the figure, the code | keep. 94-96 points back to the line shape on `dynamical-correlators.md`. |
| 118-134 | `maxm`, `nsweeps`, `kpmmaxm`, `kpm_scale`, `kpm_n_scale` | keep, without the threshold at 123-129 |
| 135-144 | `kpm_extrapolate`, `kpm_extrapolate_mode` | keep the first in one line. The measurement and the modes: DOC |
| 145-151 | `kernel=` | one line, `"jackson"` against `"hodc"`. `hodc_order`, `hodc_eta`: DOC |
| 152-160 | `kpm_energy_truncate` and its three settings | delete (`docs/known_issue_kpm_energy_truncation_window.md`). Borderline: an experimental route loses its guide entry. |
| 161-167 | `cvm_maxm`, `cvm_tol` | keep |
| 168-190 | `cvm_weight_tol`, `cvm_solver="variational"`, `inverse_nsweeps` | `cvm_weight_tol` in one line. The rest: delete (`docs/known_issue_ddmrg_compressed_operator.md`, `docs/development.md` 4.13 and 4.14) |
| 191-209 | `N`, `nkry`, `dt`, `damping_periods`, `damping`, `predict`, `alpha0`, `n_max`, `nex`, `info["captured"]` | keep, one line each (KEPT: the window of `damping` changes the line shape, a Gaussian line is 1.2 times wider). `return_poles`: DOC |
| 210-223 | TASK: `nkry`, the `info` keys | keep `nkry` and the error bar in two lines (KEPT: the two numbers of the error bar, the variance of a pole and `missing_weight`). The other keys: DOC |
| new | four lines with TASK | `pad_bonds`, `expand_bonds`, from `superconductors.md` 450-468 |
| 225-237 | "## Reusing the KPM moments" | to `post-processing.md` |
| 239-248 | "## Degenerate ground states" | keep. This is the home of the rule for a degenerate ground level. |
| 250-253 | "## Non-Hermitian Hamiltonians" | delete, heading included |

### `performance.md` (97 to 75)

| Lines | Anchor | Action |
|---|---|---|
| 1-53 | "## BLAS threads", "## Parallel scans" | keep. Build what 42-46 uses. Timings are allowed on this page only. |
| 55-66, 78-91 | "## GPU" | keep |
| 67-77 | agreement, speed against `maxm`, `set_pad_bonds`, `set_jit` | shorten to three lines, with the link to `docs/gpu_cpu_performance.md` |
| 92-97 | `device.MIN_DIM` | delete |
| new | three lines | the leading-log flow on a GPU, from `kondo.md` 155-166 |

### `cookbook.md`, becomes "Model cookbook" (270 to 195)

| Lines | Anchor | Action |
|---|---|---|
| 1-191 | intro, "## Models" | keep. Write the field of the transverse-field Ising chain as $h_x$ at 29 and 33 (KEPT at 37-38: the critical point is $h=J/2$ for spin operators). 120-126: keep the warning, delete the number. |
| 171-190 | "### Kondo lattice" | keep, with the two sentences on the Jordan-Wigner string from `models.md` 35-44 |
| 192-270 | "## Recipes" | delete. The homes are: the central charge on `entanglement.md`, the Haldane gap and the gaps of the Hubbard chain on `excited-states.md`, the fidelity on `fidelity.md`, $S(q,\omega)$ on `dynamical-correlators.md`, the extrapolation on `post-processing.md`. |

### `post-processing.md` (38 to 50)

| Lines | Anchor | Action |
|---|---|---|
| 1-38 | the whole page | keep, with one `##` per tool, so that the figure sits in its own section and not between two bullets. This page is the home of the size extrapolation and of the maximum-entropy reconstruction. |
| new | "## Reusing the KPM moments" | from `correlator-methods.md` 225-237, six lines |

### Open fact F1: which spinful class the guide recommends

`models.md` 27-30 says that `Spinful_Fermionic_Chain` is the default
choice. `kondo.md` 352-355 says to use `Spinful_Fermionic_Chain_Native`,
since the other was less accurate in the tests. This is a contradiction,
and reading cannot settle it. The lead runs the Hubbard-chain STM spectrum
of `kondo.md` on both classes at the parameters of the page. If the two
agree, both sentences go and the guide names the native class only where a
method needs it (TEBD). If they differ beyond the accuracy the page
states, that is a report for the author, and the sentence of `kondo.md`
stays until it is understood.

### The acceptance list

The rewrite is done when each item of the three cross-page tables of the
inventory is resolved. The resolutions are:

**Variables used without being built** (table A). Every page builds its
chains in its first block or in the block that uses them. This covers
`sc`, `fc`, `hc`, `s1`, `wf`, `n`, `h0`, `h1`, `es` and `T`. `h` is the
Hamiltonian operator on every page. A matrix of hoppings is `hmat`, the
Planck constant is `hplanck`, and the field of the Ising chain is $h_x$.
`Ls` and `e_per_site` go with the recipes. `ysr.lambda_factor` and
`fc.dos_factor` are explained at their first use, on "Spins on a metal".

**Concepts used before they are taught** (table B).

| Where | Resolution |
|---|---|
| `models.md` 56-60, 71-72, 79-87, 90-101 | deleted |
| `operators.md` 74, 101-108, 117-119, 137-145 | the page is now in Reference, after everything it uses |
| `ground-state.md` 122-123 | a link forward that the page does not need, allowed. 240-241: deleted |
| `solver.md` 77-78, 97-98 | the page is now after the physics. 77-78: deleted |
| `starting-states.md` 85-88, 137, 148-174 | 85-88 deleted. The correlation matrix and the BdG state are defined on the page. |
| `excited-states.md` 4, 110-112, 163-214, 228-237 | moved or deleted. 133-134: a closing link, allowed |
| `correlators.md` 48-49 | reworded |
| `entanglement.md` 176-177 | moved to `thermal-averages.md` |
| `dynamical-correlators.md` 28-29, 118, 124 | 28-29 deleted. A method is named with one clause and a link. |
| `correlator-methods.md` 246-247 | the page is now after the thermal pages |
| `thermal-averages.md` 39-42, `purification.md` 67-68 | the map of a group and a closing link, allowed. `purification.md` 39-48: cut |
| `kondo.md` 129-131 | $T_K$ defined in one clause, with a link |
| `kondo-screening.md` 69-79, 189-196 | moved to `wilson-chains.md`, a method page |
| `kondo-screening.md` 159-161 | the clause on `ysr.kondo_chain` moves to `spin-chains-metal.md` |
| `kondo-screening.md` 305-352, 399 | now on `nrg.md`, after "Spins on a metal", which builds `ysr.kondo_chain`, `lambda_factor` and `spin_chain_on_metal` |
| `superconductors.md` 256-285, which uses `ysr.lambda_factor` and `kondo_chain` | now on `nrg.md`, after their home |
| `open-systems.md` 22-24, 51-52 | `get_krylov_spectrum` is now on this page |

**Duplications** (table C). Each has one home, and the other places keep
a link or nothing.

| Item | Home |
|---|---|
| 1, 11. The Heisenberg and Hubbard chains built on several pages | Not a duplication: a page builds what it uses. The cookbook is the catalogue. |
| 2. Constructor keywords, the stored ground state | `solver.md`. `ground-state.md` keeps one sentence. |
| 3. `maxm`, `nsweeps` | `ground-state.md` defines them, `solver.md` gives the defaults and the other settings. |
| 4. Bond expansion | `solver.md` |
| 5. $S(q,\omega)$ | `dynamical-correlators.md`. The Home page shows the image only. |
| 6. Charge gap | `excited-states.md`, "Gap to another particle number" |
| 7. Haldane gap | `excited-states.md`. `infinite-chains.md` keeps its own number with a link back. |
| 8. Correlation matrix, natural orbitals | `entanglement.md` |
| 9. Keywords of the Gaussian state | `starting-states.md` |
| 10. $J=4t^2/U$ | `excited-states.md`, "Effective low-energy Hamiltonians" |
| 12. Imaginary-time evolution | `metts.md` |
| 13. `get_krylov_spectrum` | `open-systems.md` |
| 14. Maximum entropy | `post-processing.md` |
| 15. Degenerate ground level | `correlator-methods.md`, "Degenerate ground states" |
| 16. A real-time step by `exponential` | `real-time.md`, "Evolved states" |
| 17. Fidelity | `fidelity.md`. `infinite-chains.md` keeps the fidelity per site with a link back. |
| 18. Central charge | `entanglement.md` |
| 19. Fermion parity, the Kitaev chain | `topology.md` for the parity, `cookbook.md` for the model |
| 20. Kondo temperature | `nrg.md`, "The Kondo temperature". `kondo-screening.md` keeps the formula of the Anderson model that its cloud needs, and `kondo.md` one clause. |
| 21. Parity mixtures, `parity=True` | `superconductors.md`, "A ground state of definite parity" |
| 22. z-averaging | `wilson-chains.md` |
| 23. `lambda_factor` | first use on `spin-chains-metal.md`, the derivation on `wilson-chains.md` |
| 24. Anderson impurity on a Wilson chain | `kondo-screening.md` |
| 25. Unitary height of the Kondo resonance | `nrg.md` |
| 26. The KRYLOV route | `kondo.md` |
| 27. GPU | `performance.md` |
| 28. Size extrapolation | `post-processing.md` |
| 29. KPM line shape | `dynamical-correlators.md`, "The quantity" |
| 30. Dimerization of iDMRG on a one-site cell | `infinite-chains.md`, "Two solvers" |
| 31. Availability of sectors | `ROADMAP.md` |
| 32. Which spinful class | open fact F1. It is a contradiction, not a duplication. |
| 33. Warm-started scans | `solver.md` |
| 34. Expanding the tangent space of TASK | `correlator-methods.md` |

## 5. The decisions that are the author's

**Answered on 2026-12-15: option 1 of every question below.** Later the same day the author split `superconductors.md` (414 lines once wrapped) into three pages: `spin-excitations-sc.md` (Spin excitations on a superconductor), `superconductors.md` (A magnetic atom on a superconductor, the YSR state) and `ysr-width.md` (The width and height of a YSR peak). Numerical
control and reference are two groups at the end; a backend is named only
where a number would be wrong; a general page does not mention a special
case; Getting started is one page; Impurities and STM is seven pages in
physics order after Open and non-Hermitian systems; the model page gets
the small edits of section 4.


Six questions, in the order in which later ones depend on earlier ones.
The first option of each is the recommended one.

**Question 1. Where do numerical control and reference material live?**

1. Two groups at the end: "Methods and accuracy" (the solver, the
   correlator methods, Wilson chains, performance) and "Reference" (the
   model cookbook, states and operators, post-processing). A physics page
   keeps the few accuracy keywords of each call. This makes every physics
   group read straight through, and it undoes "Ground state keeps how to
   solve" of this morning.
2. The method page is the last page of its physics group, and Reference is
   the last group (Alternative A). This keeps the method one click from
   its physics and keeps the pick of this morning that Ground state holds
   how to solve.
3. As option 1, and the Reference group leaves the guide: the operations
   on states go to `docs/development.md`. This gives the shortest guide,
   and the public calls of `operators.md` lose their user-facing home.

**Question 2. Where does the guide say which backend has which feature?**

1. Nowhere on a physics page, unless a number would be wrong. The Home
   page names the backends and links to the capability table of
   `ROADMAP.md`. All "Backends" boxes and "raises an error" clauses go.
   This removes one thing to keep in step with `capabilities.py`.
2. One Reference page "Backends" with a table of the gaps, kept by hand.
   This keeps the gaps inside the guide, at the price of a second copy of
   the capability table.
3. One line per page, as now. Nothing changes.

**Question 3. How does a general page mention a special case
(non-Hermitian $H$, temperature)?**

1. It does not. The page of the special case lists the calls of the
   general pages that also work there and links back to them. This undoes
   "the other pages keep one line and a link" of this morning, and it is
   what takes the non-Hermitian headings out of Ground state and Dynamics.
2. One closing sentence without a heading on the general page. The
   headings go, the pointers stay.
3. The pointer sections of this morning stay.

**Question 4. What is Getting started?**

1. One page, "Models and Hamiltonians", of about 120 lines: the table of
   chain classes, the two conventions that change numbers, and how to
   write a Hamiltonian. This puts a reader on the Ground state page after
   one page.
2. Two pages as now, "Models and Hilbert spaces" and "Hamiltonians and
   operators", each cut to about 60 lines. This keeps the two titles and
   the two entries of the menu.

**Question 5. How is "Impurities and STM" laid out?**

1. Seven pages in physics order, each at about the length of the model
   page, with the normal metal before the superconductor, and the group
   after "Open and non-Hermitian systems". This undoes the five-page pick
   of this morning, and no page uses a call or a quantity that a later
   page defines.
2. The same seven pages, and the group stays where it is, before
   "Infinite chains". This keeps the place the group has today.
3. The five pages of this morning, reordered and cut (Alternative B). Two
   pages stay at about 400 lines.

**Question 6. Is the model page edited?**

1. Yes, with the small edits of section 4: it builds `fc` and `hc`, it
   uses `fc.get_gs()` in place of the internal `fc.wf0`, and it loses one
   timing, one error clause, the clause on `gs_certificate`, the bullet
   on bond expansion and its "Backends" box. The model then obeys the
   rules it is the model for.
2. No. The model page stays as approved, and the rule file says that it
   is the model of tone and length only.

Two smaller points are decided in this plan and need no answer unless the
author disagrees. The "Recipes" of the cookbook go, since each is a second
copy. No new figure is computed in this pass: the Impurities group has one
figure in seven pages, and the figures it should get are a follow-up to
list in `docs/figures/plan.md`.

## 6. The execution plan

### Step 0, the lead: fix the base

The author answers the six questions. The lead edits this plan to the
answers and removes the draft line of `.claude/rules/guide.md`. With the
author's go, the lead commits the working tree as it is, so that the line
numbers of section 4 belong to a commit, the base commit.

The rule file and the proposed texts of section 7 are written for the
first option of every question. An answer other than the first changes
these passages, and only these:

| Question, if not option 1 | In `.claude/rules/guide.md` | In the texts of section 7 |
|---|---|---|
| 1, option 2 (method page last in its group) | the structure block; in "Three kinds of content", the two sentences that name "Methods and accuracy" | the sentence "Method choice and convergence are on the pages of" in the `CLAUDE.md` text |
| 1, option 3 (no Reference group) | the structure block; the bullet "Reference" and its row of homes | the same sentence, and step 1 of the docs-sync text |
| 2, option 2 or 3 (backend notes stay) | the row "which backend has which feature" of the table; the paragraph "A backend is named on a physics page only when"; the first grep of check 4 | "the table of what each backend supports" in the `CLAUDE.md` text; the bullet on an admonition in the docs-sync text |
| 3, option 2 or 3 (pointers to special cases stay) | the first two bullets of "Special cases stay in their own place"; the fourth grep of check 4 | step 1 of the docs-sync text |
| 4, option 2 (two pages) | the row "Getting started" of the structure block | none |
| 5, option 2 or 3 | the rows of the structure block and their order; with option 3 also the list of homes | none |
| 6, option 2 (the model page is not edited) | one sentence more under "A page stands on its own": `ground-state.md` is the model of tone and length only, and the greps of check 4 do not run on it | the last sentence on the model page in the `CLAUDE.md` text |

### Step 1, one agent: the moves, without rewriting

One agent (Opus) owns all of `docs/guide/` and `mkdocs.yml` for this step.
It creates `nrg.md`, `ysr-chains.md` and `wilson-chains.md`, and it moves
every passage marked "to `page.md`" verbatim, from the bottom of each file
up. It rewords nothing. It sets the new `nav` and the new page titles, and
it repairs the links and anchors until the strict build passes. The lead
commits this step alone. The diffs of step 2 then show only the rewriting.

### Step 2, eight agents in parallel: the rewrites

Each agent (Opus) owns the files of its group and edits no other file. It
applies the cut list of its pages, brings each page to the shape and the
budget of the rule file, and makes each page build what it uses. `index.md`
and `mkdocs.yml` belong to the lead.

After the moves of step 1 the line numbers of section 4 no longer fit the
files. A writer reads each range from the base commit,
`git show <base>:docs/guide/<file> | sed -n '<a>,<b>p'`, and finds the
same text in the current file. For the pages whose table rests on the
inventory alone (listed in "The base of this plan"), the writer first
checks each row against that text, and reports a row that does not fit
instead of applying it.

| Group | Files owned |
|---|---|
| A | `models.md`, `operators.md`, `cookbook.md`, `post-processing.md` |
| B | `ground-state.md`, `excited-states.md`, `starting-states.md`, `mean-field.md`, `solver.md` |
| C | `correlators.md`, `entanglement.md`, `topology.md`, `fidelity.md` |
| D | `dynamical-correlators.md`, `real-time.md`, `correlator-methods.md` |
| E | `thermal-averages.md`, `purification.md`, `metts.md`, `infinite-chains.md`, `open-systems.md`, `non-hermitian.md` |
| F | `kondo.md`, `esr-stm.md`, `performance.md` |
| G | `kondo-screening.md`, `spin-chains-metal.md`, `nrg.md`, `wilson-chains.md` |
| H | `superconductors.md`, `ysr-chains.md` |

A writer does not run Python. For each page it writes the page script,
the code blocks of the page in order as one file, into the scratch folder,
and three lists for the lead: the passages for `docs/development.md` with
their section, the keywords marked DOC whose docstring does not say them,
and the borderline cuts it took or did not take.

### Step 3, the lead: run the snippets

The lead runs each page script against this checkout
(`PYTHONPATH=<checkout>/src`, one BLAS thread), one Python process at a
time, under the 6 GB cap. The NRG pages (`nrg.md`, the Kondo temperature,
the cluster) and anything that does not fit go to d22. A block that fails
goes back to its writer. Open fact F1 is run in this step. No agent runs
the test suite, and no part of this plan needs it: the guide rewrite
changes no source file, and no test reads the guide pages
(`tests/test_docs_pass_2026_10_14.py` holds code regressions only).

### Step 4, readers: a second read of every page that states physics

Each page is read by an agent that did not write it. The reader gets the
page, `.claude/rules/guide.md` and the list of KEPT items of the page from
section 4, and not the writer's report. It checks that every quantity is
defined before it is used, that every statement of physics is right, that
each KEPT item is still on the page, and that the page fits its budget.

- Opus for every page. The author, 2026-12-15: "no fable as readers".
- Sonnet, `effort: "low"`, for one mechanical pass over the whole guide:
  links and anchors, lost code spans, table shapes, line counts against
  the budgets, the greps of the rule file.

### Step 5, the lead: close

1. `index.md` and the final `nav` of `mkdocs.yml`.
2. `mkdocs build --site-dir <scratch>/site` from the repository root. It
   is strict and must pass with no warning.
3. `python docs/build_guide_pdf.py <scratch>/guide.pdf`.
4. One agent (Opus) that owns `docs/development.md` alone adds the
   passages the writers listed, each in the section named.
5. The references to guide pages from outside the guide:
   `grep -rn "docs/guide/" docs/development.md docs/*_plan.md ROADMAP.md README.md`.
   The audit records are history and are not edited.
6. `docs/figures/plan.md` follows the order of the `nav` and names pages,
   so its order and its page names are brought in step. No figure id
   changes.
7. The docstring list goes to the author as one pick list. Docstrings are
   source, so they are a separate commit with the tests of the files they
   touch.
8. The texts of section 7 are applied to `CLAUDE.md` and to the docs-sync
   skill, the rule list at the top of `CLAUDE.md` gains its line for
   `guide.md`, and the memory note `feedback_guide_structure.md` is
   replaced by the new structure.
9. Commit. A push needs the author's go.

## 7. Proposed texts, not applied

### One line for the rule list at the top of `CLAUDE.md`

```markdown
- `guide.md`: the user guide: its structure and the reader's path, what a
  page contains, what stays out and where it goes, and the checks before a
  guide change is committed. It loads with `docs/guide/`, `mkdocs.yml` and
  `docs/figures/`.
```

### The "Documentation" section of `CLAUDE.md`

````markdown
## Documentation

There are three documents. `docs/development.md` is the development
document: the architecture (backends, dispatch, directory layout) and the
internals of each method. The user guide covers the physics-facing API
(what calculation each method performs, with the formula behind it), kept
brief and physics-first, with no history in it. `docs/numerical_changes.md`
is the ledger of what raises and what changed numbers.

**The user guide is a website.** Its only source is `docs/guide/*.md`, one
page per topic, built with MkDocs Material from `mkdocs.yml` (repo root,
`docs_dir: docs/guide`, so nothing else under `docs/` is published) and
deployed to <https://joselado.github.io/dmrgpy/> by
`.github/workflows/guide.yml` on every push to `master` that touches it.
The PDF is generated from the same pages (`docs/build_guide_pdf.py`, pandoc
and xelatex, also run by the workflow); there is no handwritten `.tex` any
more, and `docs/user_guide.md` is only a pointer. Math is `$...$`/`$$...$$`
(MathJax through `pymdownx.arithmatex`); a `|` inside math in a table row
is written `\vert`/`\lvert`/`\rvert`, or the table splits. Pages link to
each other by page name (`[Ground state](ground-state.md)`), never by a
section number. A new page needs an entry in `nav`, or it is neither in
the menu nor in the PDF. `mkdocs build` is strict and fails on a broken
link or anchor; run it (`pip install mkdocs==1.6.1 mkdocs-material==9.7.7`)
before committing a guide change. Every figure in the guide is computed:
`docs/figures/<id>/compute.py` writes `data.npz` (committed), `plot.py`
reads only that and writes the light and dark PNGs into `docs/guide/img/`;
`docs/figures/README.md` says how to recompute, replot and run on a remote
host, and `docs/figures/plan.md` is the physics each figure checks.
Under each figure a collapsed block shows its `compute.py` and `plot.py`,
copied in at build time by `pymdownx.snippets` with `base_path:
docs/figures`, a path relative to the current directory, so `mkdocs build`
runs from the repo root.

Whenever a new feature is implemented (a new physical model, a new
`Many_Body_Chain` method, a new dynamical-correlator submode, a new
post-processing tool) update the matching page under `docs/guide/`, and
`docs/development.md` too if the change affects architecture or
backend dispatch rather than just physics; the
`docs-sync` skill (`.claude/skills/docs-sync/SKILL.md`) is the procedure.

**The structure and the style of the user guide are fixed**, in
`.claude/rules/guide.md` (the author's picks of 2026-12-14, plan in
`docs/guide_plan.md`). The rule file loads when a guide page, `mkdocs.yml`
or a figure is read or edited; open it by hand before a guide edit made
with shell commands. In short: the readers are condensed matter physicists
who want to compute things, not to learn how the code works. The guide is
a path from a model to its ground state, its spectrum, its dynamics and
its thermal averages, then the special settings. A physics page gives the
quantity, its formula and what measures it, then the code, then the few
keywords that control the physics or the accuracy. Method choice
and convergence are on the pages of "Methods and accuracy", and catalogues
on the pages of "Reference". Internals, thresholds, timings, old numbers
and the table of what each backend supports are not in the guide. A new
section goes into the existing structure; a new page or a new group is a
question for the author. Every snippet has been run. The "Ground state"
page (`docs/guide/ground-state.md`) is the model of length and tone.
History and changed numbers go to `docs/numerical_changes.md`, never into
the guide.
````

### The docs-sync skill, `.claude/skills/docs-sync/SKILL.md`

The frontmatter stays as it is. The body becomes:

````markdown
# Keeping the documentation in step

Two documents:

- The user guide, `docs/guide/*.md`, is physics-facing. What calculation each
  method performs, the formula behind it, the few keywords that matter and
  what to look for in the result. A new model, a new `Many_Body_Chain` method,
  a new dynamical-correlator submode, a new post-processing tool all land
  here. It is a website (<https://joselado.github.io/dmrgpy/>) with one page
  per topic, and these pages are its only source: the PDF is generated from
  them, and `docs/user_guide.md` is only a pointer.
- `docs/development.md` is the development document, architecture-facing.
  Backends, dispatch, directory layout, the internals of a method, the
  conventions a later change has to respect. A change that only moves numbers
  does not belong here; a change to which backend answers which call does.

Decide which document the change belongs in before writing anything. Many
changes belong in the user guide alone, and some belong in neither: what a
backend supports is the capability table (`src/dmrgpy/capabilities.py`,
shown by `ROADMAP.md`), and a changed number is an entry of
`docs/numerical_changes.md`.

## The user guide pages

Read `.claude/rules/guide.md` first. It fixes the structure of the guide,
what a page contains and in what order, what stays out, and the checks. Then:

1. Sort the change into its kind. A quantity and the call that computes it
   are physics. A method choice, a convergence setting or a cost is numerical
   control. A catalogue entry is reference. A special case (a non-Hermitian
   Hamiltonian, a temperature, an impurity model) goes to the page of that
   special case, not to the general page.
2. Find the page of that kind for the topic (the `nav` in `mkdocs.yml` lists
   them) and edit it there, under the `##` heading of its topic.
3. If no page fits, or the page would go over its budget, stop and ask the
   author with a pick list. A new page or a new group is the author's
   decision. A new page then needs an entry in `nav`, or it is in neither the
   menu nor the PDF.
4. Put what the guide does not take where it belongs: internals in
   `docs/development.md`, a keyword beyond the few in the docstring of its
   method, a changed number in `docs/numerical_changes.md`.

Rules that keep the pages building:

- Math is `$...$` inline and `$$...$$` displayed. Inside a table row a `|` in
  math is written `\vert`, `\lvert` or `\rvert`, or the table splits.
- A reference to another topic is a link by page name,
  `[Ground state](ground-state.md)` or `[...](ground-state.md#energy-fluctuation)`
  for one heading, never "section N".
- An admonition has its body indented four spaces; the PDF turns it into a
  quote.
- A page that exists keeps its file name, and a figure keeps its id.

Run the checks of the rule file before declaring it done. The two builds are:

```bash
pip install mkdocs==1.6.1 mkdocs-material==9.7.7   # once
mkdocs build --site-dir /tmp/site                  # from the repo root; strict
python docs/build_guide_pdf.py /tmp/guide.pdf      # pandoc + xelatex
```

Pushing to `master` rebuilds and deploys the site and the PDF
(`.github/workflows/guide.yml`).

## The development notes

`docs/development.md` is a single Markdown file, with no other format to keep
in step. Add to the section the change belongs to rather than appending at the
end (`grep -n '^## \|^### ' docs/development.md` lists them). When a passage
leaves the guide because it is an internal, check first whether this file
already says it.

## Where a change of numbers goes

Where the change moved numbers rather than behaviour, say so in the same terms
the audit records use: which calls, how large, and that results from before are
not comparable. That goes in `docs/numerical_changes.md`, never in the user
guide.
````

### The memory note that replaces `feedback_guide_structure.md`

To be written by the main session once the author has answered: the groups
and pages as picked, the three kinds of content and their places, the rule
that a special case points to the general case, and that
`.claude/rules/guide.md` is the locked source.

## 8. Picks of the author during the execution, 2026-12-15

- The superconductor page, 414 lines once wrapped, is three pages:
  `spin-excitations-sc.md`, `superconductors.md` and `ysr-width.md`.
- `Spinful_Fermionic_Chain_Native.get_onsite_pairing()` returns
  $\langle c_\uparrow c_\downarrow\rangle$ like the other spinful class
  (it returned half of it); the change is in `docs/numerical_changes.md`.
- The caveat on a 40-site Anderson chain with `half_filling` on
  `"python"` stays out of the guide, in `docs/development.md` 4.8d.
- The orbital-resolved IETS of a magnetic atom moved from `kondo.md` to
  the cookbook, as the entry "A magnetic atom with $d$ orbitals".
- The two-particle density matrix is a chain method,
  `fc.get_two_particle_density_matrix()`, with a capability row.
- Every keyword that left the guide is described in the docstring of its
  public method.
- The pages from 253 to 266 lines stay as they are.
- Readers of step 4 ran on Opus ("no fable as readers").
