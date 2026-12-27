---
paths:
  - "src/dmrgpy/multioperator.py"
  - "src/dmrgpy/multioperatortk/**"
  - "tests/test_multioperator*.py"
  - "tests/test_audit_2026_09_24c_hermiticity.py"
  - "tests/test_audit_2026_09_24_operators.py"
  - "examples/algebra/operator_canonical_form/**"
  - "tests/test_audit_2026_12_23_operators14.py"
---

# The canonical form of a `MultiOperator` and the Hermiticity proof

This is the paragraph CLAUDE.md used to carry under "Operator
representation: `MultiOperator`"; it loads when `multioperator.py` or a
file under `multioperatortk/` is read or edited.

**Canonical form and the Hermiticity proof.**
`multioperatortk/canonical.py` rewrites every term into one spelling
(factors sorted by site, stable so same-site factors keep their order, the
coefficient carrying the sign of every fermionic exchange the sort makes,
identity factors dropped) so that terms which are the same operator have
the same signature and collect in a dict.
`MultiOperator.simplify()`/`is_zero()`/`is_hermitian()`/`is_antihermitian()`
all read off it. It replaced a sympy round trip (`sympymultioperator.py`,
deleted with it, taking sympy out of the dependencies) that collected only
terms already spelled identically: 0.834 s on an n=20 spin-1/2 chain to
report `False` for an ordinary Heisenberg Hamiltonian, now proven Hermitian
in 0.5 ms. The rewrite is exact, so the proof is **one-sided**: an empty
canonical form of `H-H^dagger` means Hermitian, full stop, while a nonempty
one means not proven, since a same-site identity (`Sx Sx = 1/4`) or a name
alias (`Sp = Sx + i Sy`, `Sz = (Nup-Ndn)/2`) needs the site type, which
lives on the chain and not on the operator. Two factors sharing a site are
reordered only when both are diagonal (`_DIAGONAL`), which is what makes the
Hubbard `Nup[i]*Ndn[i]` provable while leaving `Sx[i]*Sz[i]` alone; do NOT
widen that to a general same-site sort, those two are both even and do not
commute. Nor is a term reordered when it names both a pre-transform
`C`-type name and a bare `A`-type one (`_LOCAL_LADDER`): with
`C_j = F_0...F_{j-1} A_j`, `A_i` anticommutes with `C_j` for j>i and
commutes for j<i, so their exchange sign depends on the site order and is
not a parity (2026-09-24 audit finding 1). Do NOT fix that by giving the
`A`-type names no parity: they are also the boson ladder operators, and the
boson and Jordan-Wigner-transformed proofs need them even. So
`Many_Body_Chain.is_hermitian()` takes the proof when it lands and falls
back to its random-witness probe otherwise; do not turn that fallback into
a rejection. Only the names in `canonical.py`'s `_PARITY` table are
reordered; anything else (parafermionic `Sig`/`Tau`, which reorder with a
Z_n phase, or a caller's own name) is left spelled as written, and the
Hermiticity proof refuses outright when any name is off the table, since
`get_dagger()` leaves an unrecognized name untouched (and carries a phase
for a name whose adjoint is a multiple of itself, `_dagger_phase`, so far
only `ISy` -> `-ISy`) and such an operator would otherwise cancel against
its own "dagger". See `docs/development.md` 4.2a,
`tests/test_multioperator_canonical.py` and
`examples/algebra/operator_canonical_form`.

## An H given as an MPO, and long products of Sx and Sy (2026-12-23)

- ED takes an H that was set as an MPO from its recipe
  (`StaticOperator.ed_matrix`), exactly, and restricts it to a sector only as
  a whole, since one factor can leave the sector where the product does not
  (`test_audit_2026_12_23_operators14.py::test_ed_of_a_hamiltonian_given_as_an_mpo`).
- A term with more than four factors Sx or Sy is reduced to one matrix per spin
  site before its charge is read, and all terms of the list together, so that
  what cancels between terms cancels exactly
  (`::test_charge_components_of_a_long_product`,
  `::test_charge_of_a_sum_whose_long_terms_do_not_conserve`). A DMRG session in
  a sector does the same (`mo_terms.h`, `pyitensor/sector.py`,
  `test_holes_2026_12_27_sector.py::test_long_products_of_spins_in_a_sector`).
- In a sector an operator of `toMPO()` that changes the charge has no MPO, only
  its recipe, and a product or a sum with it is built from all the terms of the
  whole recipe when it is read (`staticoperator._build`). Do NOT refuse it when
  it is made: the S^2 of a total spin is a sum of such products
  (`test_holes_2026_12_26_mpo.py`).
