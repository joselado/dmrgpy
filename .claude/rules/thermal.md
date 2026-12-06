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
---

# Finite temperature: purification and METTS

These are durable rules the hole hunts left, with the mechanism and the
numbers; CLAUDE.md keeps one line per rule. Each rule names the test that
pins it. Do not undo one without reading its finding in `docs/audit_*.md`
first. The file loads when `thermal.py` or a METTS file is read or edited.

- **`Thermal_Spin_Chain.anneal()` is order-8 Taylor steps** of
  `exp(-dtau(H-E_mid))` at `dtau*W <= 2`, about `2*beta*W` factor
  applications (`test_audit_2026_09_25b_thermal.py`).
- **`Thermal_Spin_Chain.get_gs()` returns its stored state only under the
  key it was purified under** (`thermal.purification_key`: T, the
  `anneal_*` settings, `mode`, the backend and `groundstate.solver_key`),
  read before any solve. Do NOT go back to a short circuit on `computed_gs`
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
  30 spins 1 on "python", killed at 6 GB on 100). Do NOT go back to a
  term-by-term shift count, and do NOT test the parity only as
  prod_i 2O_i (`test_audit_2026_12_06_metts.py`).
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
