---
paths:
  - "src/dmrgpy/thermal.py"
  - "src/dmrgpy/vevtk/metts*.py"
  - "src/dmrgpy/pyitensor/metts.py"
  - "src/dmrgpy/mpsjulialive/metts.py"
  - "src/dmrgpy/mpsjulialive/metts.jl"
  - "tests/test_audit_*thermal*.py"
  - "tests/test_audit_*metts*.py"
  - "tests/test_metts*.py"
  - "tests/test_thermal*.py"
  - "tests/test_audit_2026_12_18b_session.py"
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

- `Thermal_Spin_Chain.anneal()` is order-8 Taylor steps at `dtau*W <= 2`
  (`test_audit_2026_09_25b_thermal.py`).
- `Thermal_Spin_Chain.get_gs()` returns its stored state only under
  `thermal.purification_key`, which holds `compress_method`; do NOT go
  back to a short circuit on `computed_gs` alone
  (`test_audit_2026_11_21_thermal.py`, `test_audit_2026_12_18b_session.py`).
- A collapse basis METTS cannot sample with is refused
  (`mettsvev._check_basis`), which refuses every fermion chain (the
  author's pick); do NOT go back to a list of diagonal names
  (`test_audit_2026_10_23*.py`, `test_audit_2026_11_21_metts.py`).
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
  first two steps when a term of H skips a site, on `"python"` and v3,
  and the guard sums a large piece sparsely; do NOT expand a
  nearest-neighbour chain (`test_audit_2026_12_10_metts.py`).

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
