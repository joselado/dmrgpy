---
paths:
  - "docs/guide/**"
  - "mkdocs.yml"
  - "docs/figures/**"
---

# The user guide: structure, pages and checks

Locked on 2026-12-15, when the author picked the recommended answer to
each of the six questions of the plan (`docs/guide_plan.md`).

The author's words, 2026-12-14: the guide should be "coherent, intuitive
and pedagogical, focusing on the physics and throwing away unnecessary
details". The reader is a condensed matter physicist who wants to compute
a number, not to learn how the code works.

This file says where things go and what a page may contain. It does not
repeat the voice. The voice is in `~/.claude/CLAUDE.md` ("How to write for
me") and in the writing section of `CLAUDE.local.md`: simple English,
short sentences, "we", no em-dashes, the banned words. The model of tone
and length is `docs/guide/ground-state.md`. Read it before writing.

## The structure

The guide is a path. A reader who follows the menu from the first page to
the last never meets a concept before the page that teaches it. First the
common core: a model, its ground state, its low spectrum, the properties
of the ground state, dynamics, temperature. Then the settings that change
the problem itself, each built only on the core and on its own earlier
pages. Then the two groups that a reader looks things up in.

The block below is the structure. It is replaced as a whole when the
author picks, and it changes only by a pick of the author. The pages
`infinite-dynamics.md` and `josephson.md` were split off on 2026-12-28, when
the author left the choice to the session.

<!-- structure:start (recommended structure of docs/guide_plan.md, not yet picked) -->

| Group | Pages, in order | Kind |
|---|---|---|
| Home | `index.md` | the path |
| Getting started | `models.md` (Models and Hamiltonians) | physics |
| Ground state | `ground-state.md`, `excited-states.md`, `starting-states.md` (Trial and free-fermion states), `mean-field.md` | physics |
| Ground-state properties | `correlators.md`, `entanglement.md`, `topology.md`, `fidelity.md` | physics |
| Dynamics | `dynamical-correlators.md`, `real-time.md` | physics |
| Finite temperature | `thermal-averages.md`, `purification.md`, `metts.md` | physics |
| Infinite chains | `infinite-chains.md`, `infinite-dynamics.md` | physics |
| Open and non-Hermitian systems | `open-systems.md`, `non-hermitian.md` | physics |
| Impurities and STM | `kondo.md`, `esr-stm.md`, `kondo-screening.md`, `spin-chains-metal.md`, `nrg.md`, `nrg-spectra.md`, `spin-excitations-sc.md`, `superconductors.md`, `josephson.md`, `ysr-width.md`, `ysr-chains.md` | physics |
| Methods and accuracy | `solver.md`, `correlator-methods.md`, `wilson-chains.md`, `performance.md` | numerical control |
| Reference | `cookbook.md`, `operators.md`, `post-processing.md` | reference |

Homes of the concepts that several pages use:

- bond dimension, sweeps, ED as the check, conserved sectors: `ground-state.md`
- charge gap, Haldane gap, $J=4t^2/U$: `excited-states.md`
- correlation matrix, natural orbitals, central charge: `entanglement.md`
- fermion parity: `topology.md`
- line shape and broadening of a spectrum: `dynamical-correlators.md`
- degenerate ground level in a correlator: `correlator-methods.md`
- imaginary-time evolution: `metts.md`
- spectrum of a generator from time evolution: `open-systems.md`
- Anderson impurity on a Wilson chain: `kondo-screening.md`
- Kondo spin on a Wilson chain, its tunneling vertex, `lambda_factor`: `spin-chains-metal.md`
- Kondo temperature, height of the Kondo resonance: `nrg.md`
- spectrum of a spin or a charge on a metal, the pseudospin of the charge: `nrg-spectra.md` (the author's pick of 2026-12-20, the split of `nrg.md`)
- a ground state of definite parity: `superconductors.md`
- width and height of a YSR peak, the rate model of the tip: `ysr-width.md`
- mesh of a Wilson chain, z-averaging, impurity basis: `wilson-chains.md`
- settings of the solver, warm starts, bond expansion: `solver.md`

<!-- structure:end -->

## Three kinds of content, each in its place

Before writing a passage, decide which kind it is.

- **Physics**: a quantity, its formula, what measures it, the call that
  computes it, the few keywords that set its accuracy. It goes on a
  physics page.
- **Numerical control**: which method, how to converge it, how to start
  it, what it costs. It goes on a page of "Methods and accuracy". A
  physics page names a method in one clause and links there. A physics
  page may end with one short section on accuracy, at most 30 lines; what
  needs more is a method page.
- **Reference**: a catalogue a reader looks up (models, operations on
  states, tools). It goes on a page of "Reference".

A passage that is none of the three does not go in the guide.

| This does not go in the guide | It goes here |
|---|---|
| how a method works inside: caches, penalties, stopping rules, thresholds, fallback between routes, internal attributes and module paths | `docs/development.md`, in the section of the method |
| which backend has which feature, and what raises where | `src/dmrgpy/capabilities.py`, shown by `ROADMAP.md` |
| a keyword beyond the few of the page | the docstring of the method |
| which exception a wrong argument raises | nowhere; the message says it |
| history, "used to", a number that changed | `docs/numerical_changes.md` |
| timings and speed-ups | `performance.md` only, as a range |
| a measured number that is not physics ("on 16 sites, by 0.03 after 15 sweeps") | nowhere, or the audit record |

A backend is named on a physics page only when a number would otherwise be
wrong, in one sentence. There are no "Backends" boxes.

A number may stay when it is physics or validation: a value a figure is
compared with, the agreement with a paper or with ED in one clause, the
size at which an approximation fails.

## What a physics page contains, in this order

1. One or two sentences that say what we compute on this page, then one
   code block that builds the chain and the Hamiltonian of the page.
2. Per section, one quantity: the physics in a few sentences with its
   formula and what measures it, then the code, then what the result
   shows.
3. Then the keywords, one line each. The parameters of the model
   (couplings, sites, temperature, fields) are all listed, since each
   changes the number. The keywords that set the accuracy are at most six
   per call; the others are in the docstring.
4. A figure where one exists, with a reference curve, read aloud in its
   caption paragraph.
5. At most one pointer to a script under `examples/`, at the end of the
   section.

A method is credited once, with its authors and a link, in one clause.

Budgets, against the model page (241 lines, five sections):

- a page has about 250 lines, figure blocks included;
- a section, the text under one `##` or `###` heading, has about 50
  lines, and at most 75;
- a call has at most six accuracy keywords.

A page above 250 lines is cut first. A page that would pass 300 lines is
split. Splitting makes a new page, which is a question for the author.

## A page stands on its own

- **A page builds what it uses.** Its code blocks, read from top to
  bottom, run as one script. Every chain a block uses (`sc`, `fc`, `hc`)
  is built on the page, with its Hamiltonian, in a visible block.
- **Names mean one thing.** `h` is the Hamiltonian operator, on every
  page. A matrix of hoppings is `hmat`. A second Hamiltonian is `h0`,
  `h1`, built on the page. `sc` is a spin chain, `fc` a fermionic chain,
  `hc` a spinful fermionic chain. A page that needs a second chain of the
  same kind gives it its own name.
- **A symbol is defined where it first appears on the page**, in one
  clause, also when another page is its home ("the Kondo temperature
  $T_K$, the scale below which the spin is screened").
- **No page needs a later page.** A page may rely on Getting started and
  on `ground-state.md`, and on earlier pages of its own group. Anything
  else it defines itself, or it links back. A link forward is allowed in
  three cases only: to a method page, after one clause that says what the
  method is; as the last sentence of a section, for where the topic goes
  on; and on the first page of a group, as the map of that group.
- **Each thing has one home.** A concept, a formula or a figure is
  explained on one page (the list is in the structure block). Other pages
  give one clause and a link. A second copy is a bug of the guide.
  Building a chain again is not a second copy.

## Special cases stay in their own place

- **Non-Hermitian Hamiltonians** are on `non-hermitian.md` only, and
  Lindblad dynamics on `open-systems.md` only. No other physics page has
  a heading, a pointer or a keyword for $H\neq H^\dagger$. The special
  page lists the calls of the general pages that also work there and
  links back to them. The link runs from the special case to the general
  one, never the reverse.
- **Temperature** is in the group "Finite temperature". A page of the
  core describes $T=0$. A `T=` keyword of a core call is documented on
  `thermal-averages.md`.
- **Impurity models and STM** are in their group. The core pages do not
  point into it.
- **Numerical control** is on the method pages. When a physics section
  grows a list of settings, the list moves there and the section keeps
  the keywords that a reader must touch to get a right number.
- A caveat without which a number would be wrong stays on the physics
  page, next to the call, in one sentence. This rule wins over every cut.

## Where new material goes

1. Sort it into its kind, and into the general case or a special case.
2. A new method of an existing topic is a section of the page of that
   topic. A new submode or a new solver setting is an entry of the method
   page, and one clause on the physics page.
3. If the page would pass its budget, cut the page first. If it still
   does not fit, ask the author.
4. These are always the author's question, as a pick list: a new page, a
   new group, a change of the order of the groups, a page that changes
   group, a new home for a concept, an edit of the structure block.
5. A new page then gets its `nav` entry in `mkdocs.yml`, its line in the
   structure block, and its place in the path of `index.md`.

## What must stay stable

- A page that exists keeps its file name. To rename a page, change its
  title in `nav`. `docs/development.md`, the audit records and the
  published URLs point at the files.
- A figure id (`docs/figures/<id>/`, `docs/guide/img/<id>.png`) is
  permanent, also when its section moves to another page. The snippets
  are checked (`check_paths: true`), so a renamed folder fails the build.
- A heading that other pages link to keeps its text, or every link to its
  anchor is updated in the same change.
- Every figure is computed (`docs/figures/README.md`), and its collapsed
  code block sits under it, on the one page that is its home. The Home
  page may show one image of another page as a teaser, without the code.

## The checks before a guide change is committed

1. **The snippets ran.** Every changed code block was run, as part of the
   script of its page, against this checkout
   (`PYTHONPATH=<checkout>/src`, one BLAS thread). A number quoted in the
   text is the number the run printed.
2. **The builds pass**, from the repository root:
   `mkdocs build --site-dir <scratch>/site` (strict, no warning) and
   `python docs/build_guide_pdf.py <scratch>/guide.pdf`.
3. **The page fits**: `wc -l` against the budgets.
4. **The greps are clean**, or each hit is one of the allowed cases above:

   ```bash
   grep -nE 'itensor_version|julia_live|!!! note "Backends"' docs/guide/<page>.md
   grep -nE 'raises|ValueError|NotImplementedError' docs/guide/<page>.md
   grep -nE 'times (faster|slower)|seconds|minutes' docs/guide/<page>.md
   grep -niE 'non-hermitian|lindblad' docs/guide/*.md   # only the two pages of that group, and the path of index.md
   grep -nE '—| -- ' docs/guide/<page>.md
   ```

5. **A second reader.** A page that states physics is read by an agent
   that did not write it. The reader gets the page and this file, not the
   intent of the change. It checks that every symbol and every variable
   is defined before its use, and that the physics is right.
6. **Outside the guide.** After a moved or renamed heading:
   `grep -rn "docs/guide/<page>" docs/development.md ROADMAP.md README.md`.
   After a page moved in the `nav`: the order of `docs/figures/plan.md`.
