# Momentum-resolved spectral functions of Kondo and Anderson lattices: plan

This file says what is missing in dmrgpy to compute the momentum-resolved
electron spectral function A(k,w) and the spectral function of the
composite fermion of a Kondo or periodic Anderson chain, with matrix
product states, and to compare them with the auxiliary fermion mean field
of pyqula. The reference is Chen, Stoudenmire, Komijani and Coleman,
arXiv:2302.09701 (Phys. Rev. Research 6, 023227). That paper makes two
comparisons between matrix product states and the mean field, and both are
the targets here:

1. The spectral function of the matrix of (c, F) in (k, w), where
   F_a = (2/3) (sigma . S_f)_{ab} c_b is the composite fermion, an
   electron with a spin flip of the moment. The mean field reads it as the
   two hybridized heavy bands, with V rescaled by 3/2.
2. The dynamical spin susceptibility of the moments chi_S(q, w), with a
   magnon below the two-spinon continuum at strong coupling.

The mean-field side exists in pyqula: `get_composite_spectral_function()`
and `get_moment_spinchi()` of `KondoLatticeHamiltonian`, with the
conventions settled in pyqula's `future_development/kondo_composite_fermion.md`
(J = 2J', F = (2V*/3J') f, the sign of the susceptibility). This plan is
the matrix product side, which that file lists as not built.

Nothing in this file is specific to one material or one project: the
targets are generic chains, and the validation is the chain of the paper.

## What exists

- Local and two-point dynamical correlators `name=(A,B)` with `i`, `j`
  in every submode (KPM, CVM, CVM_explicit, TASK, SECTOR, EX).
- TASK (`taskdmrg.py`, `pyitensor/task.py`), the tangent-space Krylov
  poles of Kovalska, von Delft and Gleis, arXiv:2510.07279. Its
  `projected_spectrum` already runs a block Krylov from P O_k|GS> for a
  list of operators and returns the matrices <a|O_k|b> in one basis. This
  is the piece a Green function matrix needs.
- The electron spectrum of one orbital in a conserved (N, 2Sz) sector,
  removal and addition, with the ladder between sectors.
- Spinful native sites with quantum numbers, and MultiOperator algebra,
  so a three-fermion operator like F can be written as a sum of products.

What does not exist: no routine returns G_ij(w) for many i, j at once, no
routine goes from real space to momentum on an open chain, the composite
operator has no builder, and no test compares any of this with the exact
relations of the paper.

## What needs to be developed

1. **One source, many targets.** G_{i,j0}(w) =
   <GS| O_i^dagger (w - H + E0)^{-1} O_j0 |GS> for one source j0 and all
   targets i, from one Krylov run started at O_j0|GS>: the targets are
   projected on the same Krylov (or tangent) basis, so their cost is one
   overlap each. On TASK this is the column of `projected_spectrum` with
   one starting operator and the overlaps of every P O_i|GS>. Removal and
   addition parts, each in its own sector (N-1 and N+1), summed with the
   right signs for fermions.
   Proposed API: `get_green_column(source=..., targets=[...], es=...,
   delta=..., submode="TASK")`, returning an array (n_targets, n_w).
   The full matrix (`get_green_matrix`) is the same with a block Krylov
   over all sources, for small chains and for the tests.
2. **From an open chain to momentum.** With the source in the middle of
   a chain of L cells, A(k, w) = -(1/pi) Im sum_i W(x_i) e^{-ik(x_i - x_j0)}
   G_{i,j0}(w), with a window W (Hann or a Gaussian of a fixed fraction of
   L) that cuts the reflections from the ends. A unit cell of several
   orbitals gives a matrix in the orbital index, with the intra-cell
   positions in the phase. The momentum resolution is roughly 2 pi / (the
   width of the window), and the routine should return it. A standing-wave
   (sine basis) version is the alternative for chains too short for a
   window, and both should agree where they overlap.
3. **The composite operator.** A builder for F_{j,s} =
   (2/3) sum_{s'} (sigma . S_{f,m})_{s s'} sum_b v_b c_{b,s'}, with the
   list of conduction orbitals b and amplitudes v_b given by the user (the
   form factor of the Kondo bond, which can sit on another cell and carry
   signs). It works for a Kondo lattice (spin sites for f) and for an
   Anderson lattice (fermion sites for f, S_f = f^dag sigma f / 2). A
   check returns <{F, F^dag}>, which is not 1, and the weight the mean
   field misses.
4. **The moment susceptibility in momentum.** chi_S(q, w) from
   S^+_{j0} as the source and S^-_i as the targets, through items 1 and 2,
   in the sector of the ground state.
5. **Finite temperature is out of scope.** The paper and the comparison
   are at T = 0.

## Tests

- Exact diagonalization of a periodic ring of 4 sites (4096 states) and an
  open chain of 6 sites: G_ij(w) of every submode against the Lehmann sum,
  for c, F and S.
- The exact relations of the paper for a Kondo lattice, where c couples to
  the moments only through F: G_cc = g_c + g_c v G_FF v g_c and
  G_cF = g_c v G_FF with v = 3J'/2. They hold to machine precision in ED
  (pyqula measured 4e-15), so they are a sharp test of the operator F and
  of the signs.
- Sum rules: the integral of A_cc(k, w) is 1 for every k on a ring, and
  the integral of A_FF is <{F, F^dag}>.
- Translation: on a ring, G_{i,j0} must depend on x_i - x_j0 only, and the
  momentum route of item 2 must give the Bloch result without a window.
- On an open chain of 8 to 12 sites, TASK against SECTOR and against
  CVM_explicit at a few frequencies.

## Benchmark

The one-dimensional Kondo insulator of the paper, half filling, J' = 2t
and J' = 0.9t, on open chains of 40 to 100 sites: A_cc(k, w) and
A_FF(k, w) against the mean field with and without the 3/2 rescale, and
chi_S(q, w) against the mean field in the RPA with U' = -2t. The paper's
figures are the reference for the matrix product side; pyqula's numbers in
`kondo_composite_fermion.md` (4-site ring and infinite chain) are the
reference for the mean field.

## What to certify

- The pole variance of TASK for every target, since targets far from the
  source sit in a part of the tangent space that the Krylov run did not
  aim at.
- The change of A(k, w) between two bond dimensions and between two
  window widths, reported as a number per panel.
- The weight lost by the window, the sum rule of item 2 on the open chain.

## Order of the work

Item 1 on ED and on TASK, with the 4-site tests; then items 3 and 4,
which are operators fed to item 1; then item 2 with the ring test; then
the benchmark. Items 1 and 2 are generic and serve any model; item 3 is
the only one that is about Kondo physics.
