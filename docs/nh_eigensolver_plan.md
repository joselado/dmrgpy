# An iterative eigensolver for non-Hermitian Hamiltonians: plan

This note asks which iterative eigensolver we should add for a
non-Hermitian $H$, on ED vectors or on MPS. It says what we have, what was
measured on 2026-11-30, which algorithm we take and in which order we build
it. Phases 1 to 4 were done on 2026-11-30, and the rest is not implemented. The scripts and the logs of the
measurements are in `docs/nh_eigensolver_plan/`. An Opus agent read a first
version with the brief to refute it, and its findings are in this text.

The bottom line has three parts. First, the Arnoldi route that we have for
several levels (`algebra/arpacktk.py`, behind `get_excited_states(n>1)`)
has four defects that were measured. It returns Schur vectors and not
eigenvectors. It can return a level that is not among the lowest. It does
not send the chain's bond dimension to the session. And when the bond
dimension truncates, it reports a converged bound for a state that is far
from an eigenstate. For the first two a repair was run on ED vectors and
passed, the third is one call, and the fourth can only be made loud. This
is the first phase. Second, on ED vectors there is nothing to gain: the
ARPACK call of scipy found every level in every test. Third, on MPS the
candidate
is a block Davidson method whose small matrices are measured overlaps, and
not the Hessenberg matrix of an Arnoldi recursion. This is the family of
the GPLHR method, which has an MPS version since October 2026
(arXiv:2610.15387). On ED vectors the prototype finds every level. On truncated MPS it
keeps its accuracy: at `maxm=20` its residuals are 1000 times below those
of the Arnoldi route, which was the gate of the third phase. It is 5 to 25
times slower than NH-DMRG per level.

## What we have today

- `algebra.lowest_states` (ED above 2000 states): scipy's `eigs`, the
  ARPACK implicitly restarted Arnoldi, with `which="SR"`, ten extra pairs
  and `tol=0`. The left state comes from a second call on $H^\dagger$.
- `arpacktk.mpsiram` and `arpacktk.excited_states`: a Python port of the
  same ARPACK method on generic vectors, ED states or MPS of any backend,
  `julia_live` included. `get_excited_states(n>1)` of a non-Hermitian $H$
  on DMRG goes here, with `recursive=True`, `ncv=10` and 40 restarts.
- `arpacktk.mpsiram_shift_invert` and `mpsiram_generalized`: the same
  method on $(H-\sigma)^{-1}$ and on $M^{-1}A$, with the approximate
  `applyinverse`. `get_gs_degeneracy` of a non-Hermitian $H$ uses the
  first one, through `degeneracy.py`.
- `nhdmrg()`: two-site NH-DMRG, a biorthogonal pair for the level of
  smallest real part, with a Krylov-Schur solve on every bond.
- `get_nh_levels()`: imaginary time with implicit steps on a logarithmic
  grid, then a Rayleigh-Ritz on the last 24 states. It is the default of
  `gs_energy()` for a non-Hermitian $H$ on v3 and `"python"`.
- `get_krylov_spectrum()`: CLIK-MPS, the spectrum from complex-time
  snapshots, used for Lindbladians.

Only the second and third items are iterative diagonalization in the sense
of Arnoldi. They are the ones this note is about.

## What was measured

Two chains were used, both at 10 and 12 sites. The first is the
PT-symmetric XX chain with $i\,0.3\,(-1)^i S^z_i$, whose four lowest levels
share one real part, two of them exactly degenerate. It is complex
symmetric, $H^T=H$. The second is the non-reciprocal fermion chain of
`tests/test_nh_dmrg.py` (`nh_asymmetric_hopping_chain`) with an interaction
0.5, which has $H^T\neq H$. Its lowest levels are a complex pair, and then
six levels within 0.031 in real part at 10 sites. All runs are one process
with BLAS at one thread. A residual is
$\lVert H\psi-E\psi\rVert/\lVert\psi\rVert$, and "distance" is the distance
of $E$ to the nearest exact eigenvalue.

### On ED vectors, scipy is fine and our port is not

We ask for the four levels of smallest real part
(`baseline_flat.py`, `baseline_flat.out`). The number is the count of
products $H\psi$.

| chain | scipy `eigs` | port, `recursive=True` | port, one search for four |
|---|---|---|---|
| PT, 10 sites | 360, all four, residual 6e-14 | 400, second state residual 0.28 | 102, three of four |
| non-reciprocal, 10 | 278, all four, 3e-14 | 1021, residuals 0.59, 0.41, 0.85 | 130, two of four |
| PT, 12 sites | 427, all four, 4e-14 | 607, second state residual 0.24 | 120, three of four |
| non-reciprocal, 12 | 396, all four, 3e-14 | 904, residuals 0.49, 6e-3, 0.47 | 138, two of four |

The recursive search is the default of `get_excited_states`. It finds one
state, then searches again in the space orthogonal to it. For a
non-Hermitian $H$ this gives the Schur vectors and not the eigenvectors.
The states come back orthogonal to 2e-16, while the true eigenvectors have
overlaps of 0.37 to 0.47. The eigenvalue of the second state is right to
3e-9 and its residual is 0.28. On the non-reciprocal chain the third and
fourth values are also not levels, 0.17 and 0.08 away at 10 sites.

The single search for four levels uses a Krylov space that starts from one
vector. It then finds one copy of a degenerate level, and with `ncv=10` and
40 restarts it leaves the last levels unconverged.

The step that is missing in the recursive search is one small
diagonalization. With $Q$ the returned states, we take the eigenvectors $y$
of $Q^\dagger H Q$ and return $Qy$ (`checks_flat.py`, part A, log in
`checks_flat.out`). On the PT chain the four residuals go from (2e-8, 0.28,
7e-9, 1e-8) to (2e-8, 1e-8, 5e-9, 3e-9). On the non-reciprocal chain the
second state goes from 0.59 to 8e-9, and the third and fourth stay wrong,
since their searches had not converged. The four vectors stay independent,
with singular values of 0.7 to 1.2 (`checks_mps.py`, part C).

scipy's `eigs` was also tested on a level that is 13 times degenerate, a
ferromagnet with a complex coupling on 12 sites (part B). It returned all
13 copies in three seeds, for 4 and for 13 requested states. This matrix is
normal, so the test is a weak one. Still, I could not reproduce the lost
copies that the comment in `lowest_states` warns about.

### On MPS, the route works when the bond dimension does not truncate, and not otherwise

The same port on `"python"` MPS at 10 sites, where the largest bond
dimension of an exact state is 32 (`baseline_mps.py`, logs
`baseline_mps_maxm64.out` and `baseline_mps_maxm20.out`). The residual is
the session's `residual_norm`, which truncates nothing. The cutoff is the
default, 1e-12.

| call, `maxm=64` | time | last Ritz bound | residual | distance |
|---|---|---|---|---|
| PT, one level | 27 s | 1e-8 | 9e-6 | 1e-8 |
| PT, three, recursive | 61 s | 9e-9 for the last search | 9e-6, 0.28, 9e-6 | 1e-8 or less |
| PT, three, one search | 15 s | 6e-10, 9e-10, 2e-8 | 7e-6 to 9e-6 | 6e-10 or less |
| non-reciprocal, one level | 14 s | 3e-9 | 1e-5 | 8e-8 |
| non-reciprocal, three, recursive | 75 s | 8e-8, restarts spent | 1e-5, 0.59, 2e-5 | 3e-7 or less |
| non-reciprocal, three, one search | 39 s | 7e-19, 7e-17, 2e-7 | 1e-5, 2e-5, 2e-3 | 2e-8, 4e-10, 1e-3 |

| call, `maxm=20` | time | last Ritz bound | residual | distance |
|---|---|---|---|---|
| PT, one level | 10 s | 2e-8 | 0.10 | 3e-3 |
| PT, three, one search | 41 s | 2e-15, 1e-14, 1e-7 | 0.09 to 0.10 | 8e-4 to 1e-2 |
| non-reciprocal, one level | 9 s | 8e-9 | 0.05 | 3e-2 |
| non-reciprocal, three, one search | 42 s | 1e-17, 2e-17, 5e-4 | 0.09 to 0.10 | 2e-2 to 3e-2 |

The reference is the right state of `nhdmrg()` on the same chains
(`checks_mps.py`, parts B and D, two runs per case, since its starts are
random). Its stored energy is the biorthogonal one, which is second order
in the error of the states. The energy of an Arnoldi state is one-sided,
$\langle\psi\vert H\vert\psi\rangle$, and first order. So the table has
both.

| `nhdmrg()` | residual of the right state | distance, biorthogonal | distance, one-sided |
|---|---|---|---|
| PT, `maxm=64` | 3e-6 | 3e-12 | 1e-7 |
| non-reciprocal, `maxm=64` | 3e-12 and 6e-12 | 2e-14 | 1e-13 |
| PT, `maxm=20` | 1e-4, and 4e-2 in the other run | 2e-9, and 2e-3 | 1e-6 |
| non-reciprocal, `maxm=20` | 2e-3 in both runs | 2e-7 | 6e-4 |

A run takes 2 to 3 s at `maxm=64` and 13 to 14 s at `maxm=20`, where it
retries. Four things are read from these tables.

When the bond dimension does not truncate the energies are good, 3e-7 or
better. The residual is 1e-5, a thousand times the bound of the search.
This floor is the cutoff of the compressions: for one level of the PT chain the
residual is 9e-6 at the default cutoff of 1e-12, 5e-8 at 1e-16 and 1e-8 at
1e-20, so about ten times the square root of the cutoff
(`checks_repair.py`, part B).

The Schur vectors are there on MPS too: the second state of every recursive
search has a residual of 0.28 to 0.59.

The recursive search can return a wrong level. On the non-reciprocal chain
at `maxm=64` its third state is $-3.48762+0.84640i$, an eigenpair with a
residual of 2e-5. The third lowest level is $-3.52133$.

At `maxm=20` the search for one level stops on a bound of 2e-8 or less,
and the state has a residual of 0.05 to 0.1 and an energy that is off by
8e-4 to 3e-2. The right state of NH-DMRG at the same bond dimension has a
residual of 1e-4 to 2e-3 when it converges, and a one-sided energy that is
off by 1e-6 and 6e-4. So the residual of the Arnoldi state is 30 to 800
times that of a state that the same bond dimension can hold. The reason
for the wrong bound is the following. Arnoldi never measures a residual.
It reads it from the last row of the Hessenberg matrix, which is correct
only if every sum, every orthogonalization and every product was exact.

The defect of the sweep parameters was found by the reader and confirmed
by a run (`checks_mps.py`, part A). Nothing on the path of
`excited_states_non_hermitian` sends the chain's sweep parameters to the
session. A fresh chain with `maxm=64` has a session at 30 after
`set_hamiltonian`. The first `is_hermitian(H)` sends 64 as a side effect.
When that answer is cached and `maxm` is raised afterwards, the session
stays at 30 without a word. My first MPS run had this fault, and its
numbers are not used here.

### One wider search repairs the skipped level, a wider recursive search does not

Two repairs of the skipped level were run on ED vectors at 10 sites, four
levels wanted, three seeds, each followed by the diagonalization of $H$ in
the span of the returned states (`checks_repair.py`, part A, log in
`checks_repair.out`). "Found" counts the four lowest levels of dense `eig`,
copies counted.

| search | PT chain | non-reciprocal chain |
|---|---|---|
| recursive, `ncv=10`, 40 restarts (today) | 400 to 409 products, 4 found | 886 to 1021, 2 found |
| recursive, `ncv=20`, 200 restarts | 517 to 7775, 2 found in two seeds | 5552 to 7775, 2 or 3 found |
| recursive, `ncv=30`, 200 restarts | 323 to 352, 4 found | 6326 to 6877, 2 found |
| one search for six, `ncv=30` | 93 to 95, 3 found | 135 to 137, 4 found, residual 2e-6 |
| one search for ten, `ncv=40` | 132, 4 found, residual 4e-9 | 120 to 121, 4 found, residual 2e-9 |

The recursive search is not repaired by a larger Krylov space. One search
for $n$ plus six levels with `ncv=40` finds the four lowest on both chains
in every seed, with 120 to 132 products. This is three times fewer than
scipy and than the search of today. The second copy of the degenerate level
of the PT chain comes out through rounding, as in ARPACK, and not by
construction: with $n$ plus two levels it is missed in every seed.

### One fixed filter is not enough

The first candidate was a block iteration with one fixed Cayley step of
imaginary time. We apply the step to six vectors, then diagonalize $H$ in
the span of the old and the new vectors, and repeat (`checks_flat.py`, part
C, with exact solves). On the PT chain it needs 180 solves for four levels
at $\beta=2$, and it does not converge in 360 at $\beta=0.5$ or 8. On the
non-reciprocal chain it finds two of four levels at best. The Cayley factor
$(1-\beta z)/(1+\beta z)$ has modulus one for imaginary $z$, and it goes
back to one for large $\lvert z\rvert$ in every direction, so one $\beta$
damps only a part of the spectrum. This test does not rule out a block
version on the logarithmic grid of $\beta$ that `get_nh_levels` uses. That
version was not tried.

### A block Davidson method with measured matrices works on ED vectors

The second candidate keeps a basis $Z$ and the products $HZ$. It
diagonalizes $H$ in the span of $Z$ using the measured matrices
$Z^\dagger Z$ and $Z^\dagger HZ$. It adds the residuals of the wanted Ritz
pairs to the basis, and it restarts on the best Ritz vectors when the basis
is full (`block_davidson.py`, `block_davidson.out`). No Arnoldi relation is
used. Six vectors per block, four levels wanted, three seeds, tolerance
1e-8.

| chain | products, basis of 40 | products, basis of 60 | scipy `eigs` |
|---|---|---|---|
| PT, 10 sites | 426 to 449 | 335 to 341 | 360 |
| non-reciprocal, 10 | 1181 to 1322 | 753 to 800 | 278 |
| PT, 12 sites | 639 to 663 | 464 to 467 | 427 |
| non-reciprocal, 12 | 1887 to 1930 | 1236 to 1339 | 396 |
| 11 copies, 10 sites, six wanted | 2445 to 2516 | 1262 to 1446 | not run |

Every level was found in every seed, with the degenerate copies, at a
distance below 1e-8. The cost is 0.9 to 3.4 times the products of ARPACK at
a basis of 60, and up to ten times those of the single Arnoldi search of
the section before. So on ED vectors Arnoldi is the cheaper method, and the
case for the block method rests on MPS alone: its matrices and its residual
are measured, and it finds degenerate copies by construction.

A random relative error of 1e-6 in every product was also tried, with the
tolerance set by hand at 1e-5. The solver reaches it, and the distance is
2e-7 to 2e-5. This says only that the measured matrices do not lose track
of the vectors. A random error averages out and a truncation does not, so
it says nothing about a truncated MPS. The Arnoldi numbers at `maxm=20`
above are the warning here: the residual vectors of a Davidson basis may
need more bond dimension than the eigenstates, as Krylov vectors do.

A preconditioner was tested in two forms (`block_davidson.py`,
`block_davidson_shift_invert.py`, each with its `.out`, basis of 40). Five
GMRES steps on $(H-\sigma)$ cost more products than they save. An exact
$(H-\sigma)^{-1}$ with $\sigma$ at 2 below the spectrum needs 108 to 192
solves, and one product per added vector, in place of 426 to 1322
products. It tolerates a 10% error in the solve. With $\sigma$ at 0.1
below a first estimate of the spectrum, two seeds of three fail on both
chains, since the estimate is above the true edge and $\sigma$ lands
inside the spectrum. At 0.5 the PT chain converges, and the non-reciprocal
chain fails once the solve has an error of 1%.

## What the papers do

- GPLHR (Vecharynski, Yang, Xue, arXiv:1506.06829): a block method for the
  eigenvalues closest to a shift $\sigma$. The trial space is the current
  Schur vectors, their preconditioned residuals and one history block. The
  projection is a harmonic Schur-Rayleigh-Ritz with an ordered QZ. It
  locks converged vectors softly. It needs $T\approx(A-\sigma)^{-1}$, and
  the paper calls the preconditioner "crucial". It gives no rule for the
  left eigenvectors and no public code.
- MPS-GPLHR (Wu, Yang, Chen, Wang, Chen, arXiv:2610.15387): the same on
  MPS. The small matrices are measured overlaps (its Eqs. 37 to 40), every
  vector is compressed to a fixed bond dimension, and the preconditioner is
  a short global MPS-GMRES. Right eigenvectors only. The runs are 300 to
  500 iterations on a GPU, some states stall at a squared residual of 1e-6
  to 1e-7, and there is no comparison with NH-DMRG. The code is on request
  only.
- Subspace iteration in tensor-train format (Dektor and coworkers,
  arXiv:2502.19578): the same idea of a Rayleigh-Ritz on truncated
  vectors. The basis is not orthogonalized, the Gram matrix and the
  projected matrix are measured, and a generalized problem is solved. Its
  analysis assumes a Hermitian matrix.
- Inexact shift-invert Lanczos on tree tensor networks (Rano and Larsson,
  arXiv:2506.22574): Hermitian. It reports that truncated Krylov vectors
  that are not orthogonalized give an overcomplete basis quickly.
- DMRG[FEAST] (arXiv:2110.00092) and the contour method of Liao
  (arXiv:2409.07354): a block of states filtered by a contour integral of
  the resolvent. Each iteration is one MPS linear solve per state and per
  node of the contour, at complex shifts, and the first paper takes eight
  nodes.
- bbDMRG (Zhong, Pan, Lin, arXiv:2401.15000): a different truncation for
  NH-DMRG, with a two-sided Krylov-Schur solve on each bond.
- CLIK-MPS (arXiv:2509.07709): already in dmrgpy.

The paper of Zwaan and Hochstenbach on the two-sided Krylov-Schur restart
could not be read, since it is behind a paywall and has no arXiv copy that
I found. Nothing below rests on it.

## What we take from this

The MPS papers and our own `nhlevels.py` and `clik.py` agree on one point.
On truncated vectors the projected problem has to be built from measured
overlaps, and the residual that is reported has to be measured too. This
is what the Arnoldi port does not do.

The second point is which vectors go into the basis. A Krylov vector
$H^k\psi$ is not close to an eigenvector, and at `maxm=20` the measured
price is a factor 30 to 800 in the residual against NH-DMRG. A Ritz
vector is close to an eigenvector. Its residual is a smaller vector that
may or may not compress well, and only a run on MPS can say.

We do not take GPLHR as it is published, for four reasons. It selects the
levels closest to $\sigma$, and we want the smallest real part with the
order of `algebra.eigen_order`. For the edge of the spectrum the plain
Rayleigh-Ritz is the usual extraction: the GPLHR paper itself notes that
it tends to the exterior eigenvalues. Its preconditioner is a global
linear solve, which is the weakest primitive we have on MPS (the BiCGSTAB
divergence under truncation is an open lead). And it gives no left vector,
while dmrgpy stores a biorthogonal pair. So we build the member of the
family without preconditioner first, measure it, and add the shift, the
harmonic extraction and the preconditioner only behind a gate.

## The plan

Opus executes the phases in order. Each phase ends with a gate, and a
failed gate stops the plan there and is reported with its numbers. The
physics code and the test bounds of each phase are read by a Fable agent
before the commit.

### Phase 1: repair the Arnoldi route

Done on 2026-11-30, with the default of the third choice below. The gate
passed through `get_excited_states` (`checks_phase1_public.py` and its
`.out`): four of four levels on both chains in three seeds, residuals
4e-6 to 1.5e-5 at `maxm=64`, 45 to 58 s per call. The review of the code
added three things to the items below: the Arnoldi extension wrote 1 in
place of 0 on the subdiagonal after an invariant subspace, tied levels on
MPS were ordered by noise, and the Krylov size needed caps. What was left
open is in the ledger entry of that day in `docs/numerical_changes.md`.

This phase needs no new algorithm. It changes results, so each item gets
its entry in `docs/numerical_changes.md`.

1. Send the sweep parameters at the entry of `excited_states_non_hermitian`
   and of the other public entries that reach `arpacktk` or `arnolditk`, as
   `excited.get_excited_states_dmrg` does. The test is a chain whose
   `maxm` is raised after a first call.
2. In the recursive branch of `arpacktk.excited_states`, after the loop,
   solve $Q^\dagger HQ\,y=\theta\,Q^\dagger Q\,y$ and return the vectors
   $Qy$, ordered by `algebra.eigen_order`. The overlap matrix is needed on
   MPS, where the states are orthogonal only to 1e-5 under truncation. The
   sum is `sum_mps_weighted(method="exact")` where the session has it and
   the generic `+` elsewhere (`julia_live` has no such call). The energy of
   each returned state is its own Rayleigh quotient. For a Hermitian $H$
   with converged searches the step changes nothing beyond rounding, and
   it is skipped there.
3. Replace the recursive search as the default of
   `excited_states_non_hermitian` by one search for $n$ plus six levels
   with `ncv=40`, followed by the diagonalization of item 2 over all the
   returned states, of which the first $n$ are kept. This is the repair
   that passed on ED vectors. It was not run on MPS. `recursive=True`
   stays as a keyword. The default is the third of the author's choices.
4. Check the same defect in `generalized_excited_states` and
   `shift_invert_excited_states`, whose docstrings already name it, and
   repair them the same way with the $M$ inner product where it applies.
   `get_gs_degeneracy` of a non-Hermitian $H$ reads the second one.
5. Measure the residual of every returned state and warn when it is above
   the tolerance, as `excited._warn_unconverged_excited_states` does for
   the Hermitian route. The residuals are stored on the chain, since the
   return value `(es, ws)` has callers that unpack it. The tolerance is
   relative to the scale of `nhdmrg.certificate_scales`, and on MPS it is
   not below 30 times the square root of the cutoff, which is the measured
   floor with a margin of three. This is also what makes the truncated
   case loud: at `maxm=20` the warning reads 0.1.
6. Tests: the two chains at 10 sites on ED vectors, residual of every
   returned state below 1e-6, the returned levels equal to the lowest of
   dense `eig` as a set, and the returned vectors of rank $n$. On MPS the
   same at `maxm=64` with a residual bound of 1e-4. The existing
   `tests/test_arpacktk_iram.py` and the ten scripts under
   `examples/non_hermitian/` that call `get_excited` or
   `get_excited_states` are run again.

The route runs on `julia_live` MPS (`tests/test_julia_live.py`), so the
`julia_live` tests are run for this phase.

Gate: on ED vectors and on `"python"` at `maxm=64`, both chains, four
levels, three seeds: every returned state has a residual below 1e-6 on ED
vectors and below 1e-4 on MPS, and the set of levels is the set of the
four lowest. The ED half was run and passes with 4e-9. The MPS half was
not run.

One more defect is outside this phase and gets its own item. For a
non-Hermitian $H$, `submode="EX"` diagonalizes the projected Hamiltonian
with `scipy.linalg.eigh` (`dcex.py`, the line `esex,vs = eigh(Hred)`),
which reads one triangle of a matrix that is not Hermitian. The repair of
item 2 does not touch it. Repaired on 2026-12-01: with the whole Fock space
as basis, on the 6-site non-reciprocal chain, EX was 0.88 off the exact sum
against a peak of 0.91, and is now 7e-13 off (`ex_non_hermitian.py` and its
`.out`, the ledger entry of that day). A Fable read of the repair found
that the left vectors of the projected problem give wrong residues for the
kept poles on a truncated basis; ED now takes the true left states, MPS
keeps the projected ones with a warning until the left states of the
block Davidson solver are wired, a Fable pick standing in for the author.
Not repaired, and the author's to decide: the three non-Hermitian
submodes return three different quantities. The guide
(`correlator-methods.md`) writes the correlator as
$\langle\psi_L|A(z)B|\psi_R\rangle$; CVM and EX take the conjugate of
the right ground state as the bra, and on the 4-site non-reciprocal chain,
pair $(c_0, c^\dagger_2)$, $\delta=0.3$, the two bras give correlators
0.45 apart against a peak of 0.66. The non-Hermitian KPM takes the left
bra, but `algebra/kpm.py::get_spec_kpm_nh` evaluates a kernel of $z-H$
that sharpens with the number of moments, not the resolvent difference of
the other submodes: on that chain with `E_max=20` it gives 218, 649 and
786 at `n=50`, 100 and 200, against at most 0.685 for the exact sum with
the left bra. These three numbers carried the factor $\pi E_{max}^2/2=628$,
removed on 2026-12-23. The KPM is a density per area of the complex plane,
so its peak still grows with the number of moments. Its tests compare it
only with the same recursion. Measured on 2026-12-01 (`nh_conventions.py`
and its `.out`).

#### The cost of the Arnoldi route, 2026-12-01

Where does the time of the repaired route go on MPS? Almost all of it goes
into MPS sums. On `"python"`, PT chain, 10 sites, `maxm=64`, one call
makes 8529 sums and 137 products, and the sums take 89% of the 55 s. On v3
it is the same share, at about 3.4 ms per sum. About half of the sums are
the Gram-Schmidt step of `arnoldi_extend`, and the other half rebuild the
basis at a restart, $V Q$ in `apply_shifts`.

One change was kept. After $p$ shifts, column $i$ of $Q$ is zero below row
$i+p$, so these terms are now left out of $VQ$. This needs $H$ to be
exactly Hessenberg after every shift, as the bulge chase of ARPACK keeps
it; before, the roundoff below its subdiagonal, divided by a small
subdiagonal next to a converged pair, gave entries up to 2.6e-9 there. On
`"python"`, six seeds per chain, the sums go down by 7 to 14 per cent and
the wall time by 4 to 16 per cent, with the same levels and the same
residuals (`restart_rule_gate.py`, `banded_restart_gate.out`, HEAD in
`restart_rule_gate_python.out`). On v3 the means go from 28.8 to 26.6 s
on the PT chain and from 29.3 to 28.3 s on the other, inside its spread
from seed to seed, so the gain there is not established.

Four other things were measured and give nothing. A sum of many states in
one call costs about as much per term as pairwise sums, on both backends,
and where the bond dimension saturates (14 sites, `maxm=64`) the grouped
exact sum costs twice as much (`sumbench`, not kept). The measured Gram
matrix, which would make one sum do the work of the second Gram-Schmidt
pass, saves no terms, since that pass is rarely taken: $\lVert r\rVert /
\lVert w\rVert$ stays above 0.6. A looser `tol` (1e-6, 1e-5) or a smaller
`ncv` (30, 20) is not faster on v3, and `ncv=20` is slower, 32 to 45 s.

The restart rule of ARPACK was tried and not kept (`restart_rule.patch`).
`znaup2` starts every iteration again from `nev` and counts the converged
values among the `nev` most wanted only. The port lets `kev` grow (10, 14,
20, 26, 33 of 40 on the PT chain) and counts among all `kev` kept values,
so on ED vectors it stopped with 7 of the 10 wanted values converged, the
largest bound 0.2, in six seeds of six on the PT chain
(`restart_rule_early_stop.py` and its `.out`). The four returned levels
were right in every case, since the four lowest were among the seven, and
the measured residual of `excited_residuals` would warn otherwise. With the
patch the cost on `"python"` went down 6 per cent on the PT chain and up 8
per cent on the other, and the test
`test_closed_krylov_space_then_implicit_restarts` failed: when the Krylov
space closes, the split-off Ritz values have estimates of exactly zero,
the rule keeps them, no shift is left after one restart, and an
unconverged state comes back with a residual of 6.5e-3. The count without
the part on zero estimates was not run. This is left for the author.

All of this is at 10 sites and `maxm=64`, where nothing truncates. No full
call was timed with saturated bonds.

### Phase 2: the block Davidson solver on ED vectors

Done on 2026-11-30 (`src/dmrgpy/algebra/blockdavidson.py`,
`tests/test_block_davidson.py`). The gate passed: on the PT chain, the
non-reciprocal chain and a boundary-driven XXZ Lindbladian of 4 sites,
three seeds each, the returned levels are the lowest of dense eig with
their copies, every residual below 1e-8 of the scale, and at most five
times the products of scipy eigs (`phase2_eigs_count.out`). For item 7
the case was built on the interacting Hatano-Nelson chain with open ends
at t_r/t_l = 0.05 (`phase2_below_spectrum.out`): Ritz values down to 1.2
below the spectrum persist for 196 to 268 of 297 to 382 iterations and
then go, at 2.1 to 2.5 times the products of scipy eigs (the column
"found" of that log matches at 1e-6, below the error these levels allow). A Fable agent read the case and advised no
rule; the harmonic extraction about a sigma below the numerical range
gave no gain (`phase2_checks.out`). What the case did show is that the
residual is a backward error: the levels there have condition numbers of
1e5 to 1e7 (`phase2_pseudospectrum.out`), and pairs at r = 2e-8 to 4e-8
are up to 3e-5 from the level, so the result should carry kappa*r once Phase 4
gives the left states. The restart is S-orthonormal in coefficient space:
kept as they are, two converged Ritz vectors of the Lindbladian were
nearly parallel and its double level stalled at 1e-7.

A new module `algebra/blockdavidson.py`, written on the generic vector
operations that `arpacktk.py` uses (`M*x`, `.dot`, `+`, a scalar times a
vector), so that the same code runs on ED states and on MPS.
`block_davidson.py` in the plan folder is the model, 60 lines. It has no
rule for the case marked "open" below.

The state of the solver is a basis $Z$ of at most `mmax` vectors, the
stored products $HZ$, one product per basis vector, and three matrices that
grow by one row and one column per new vector: $S=Z^\dagger Z$,
$A=Z^\dagger HZ$ and $K=(HZ)^\dagger(HZ)$. One iteration is:

1. Drop the directions of $S$ below 1e-10 of its largest eigenvalue, as
   `nhlevels.GRAM_FLOOR` does, and diagonalize $A$ in what is left. This
   gives the Ritz values $\theta$ and the coefficients $c$, with
   $c^\dagger Sc=1$.
2. Take the residual of each pair from the matrices,
   $c^\dagger Kc-2\,\mathrm{Re}(\theta^* c^\dagger Ac)+\lvert\theta\rvert^2$.
   This quadratic form has a floor of about 1e-8 of the scale of $H$, as in
   CLIK. On ED vectors the residual is formed explicitly.
3. Order the Ritz values with `algebra.eigen_order` and take the first $b$,
   with $b$ the number of wanted levels plus two. When the last wanted
   value and the next one are tied, inside the larger of the Ritz tie
   window and the sum of their two residuals, the wanted set grows to the
   end of the tied set, and $b$ grows with it, up to a cap of three times
   the number asked. Beyond the cap the set is cut and a warning says so.
   With residuals of 1e-4 this rule also joins levels that are distinct and
   closer than that, so the solver can return more levels than asked.
4. Stop when every wanted pair is below the tolerance, or when the budget
   of products is spent. In the second case return the pairs with their
   residuals and warn. A pair above the tolerance is never returned without
   that warning.
5. When the basis is full, restart. The converged pairs keep their vectors
   and their stored products as they are. The other first $2b$ Ritz vectors
   are formed explicitly, orthogonalized, and their products are computed
   anew.
6. For every unconverged pair among the first $b$, add its residual vector
   to the basis after two passes of orthogonalization. A converged pair is
   not expanded and stays in the basis (soft locking). If nothing was
   added, add a random vector from a seeded generator, never from the
   global stream.
7. Open: a Ritz value that lies below the spectrum and does not converge.
   The numerical range of a non-normal $H$ is wider than its spectrum, and
   `nhlevels.py` has met such values. The prototype did not meet one in 15
   runs, and no rule for it was tested. The first step of this phase is to
   build a case where such a value persists in a Davidson basis. With the
   case in hand, the rule is chosen with a Fable agent. The candidate is
   the harmonic extraction with $\sigma$ below the lowest Ritz value. A
   rule that drops a pair whose residual stalls is not a candidate, since
   under truncation every true level stalls. If no case can be built, this
   is recorded, and the guard is item 4: a pair above the tolerance is
   never returned without its warning.

The defaults are `mmax=60` and a tolerance of 1e-8 times the scale of
`nhdmrg.certificate_scales` on ED vectors.

Gate, as tests at 10 sites or the equivalent, three seeds each, on the PT
chain, the non-reciprocal chain, one small Lindbladian from `lindblad.py`,
and the case of item 7 if one was built, with a test that first asserts
that the value below the spectrum appears: the returned levels are the
lowest of dense `eig` as a set, copies counted, with a residual below the
tolerance. On the first three, at `mmax=60`, the count of products is at
most 5 times that of scipy `eigs` on the same matrix. The measured ratio
is 0.9 to 3.4. The case of item 7 has no bound on the products. The ED
path of the library does not change: `lowest_states` keeps scipy.

### Phase 3: the same solver on MPS

Done on 2026-11-30 on `"python"` (`block_davidson_mps` in
`src/dmrgpy/algebra/blockdavidson.py`, `tests/test_block_davidson_mps.py`),
not wired into `get_excited_states`, which is the first of the author's
choices. The gate passed on all three settings, three seeds each
(`phase3_gate.py`, logs `phase3_gate_maxm20.out`, `phase3_gate_maxm64.out`,
`phase3_gate_maxm64_cut16.out`). Every level was found, copies counted,
and the residual r is the measured one of the returned state.

| setting | bound on r | r, PT chain | r, non-reciprocal | largest d/r | time | products |
|---|---|---|---|---|---|---|
| `maxm=20`, cutoff 1e-12 | 1e-3 | 2.7e-5 to 7.4e-5 | 1.9e-5 to 3.0e-5 | 1.7 | 116 to 285 s | 610 to 1367 |
| `maxm=64`, cutoff 1e-12 | 3e-5 | 1.1e-5 to 2.9e-5 | 5e-6 to 2.7e-5 | 3.6 | 83 to 113 s | 351 to 505 |
| `maxm=64`, cutoff 1e-16 | 1e-6 | 1.9e-7 to 8.8e-7 | 4e-8 to 8.5e-7 | 2.0 | 89 to 127 s | 436 to 627 |

At `maxm=20` the PT chain is limited by the bond dimension: its pairs come
back after three failed measurements with a warning that names `maxm`, at
residuals below those of the right state of NH-DMRG at the same bond
dimension (1e-4 to 4e-2 over its runs on the PT chain, 2e-3 on the
non-reciprocal one), and 1000 times below those of the Arnoldi route
(0.05 to 0.1). The non-reciprocal chain converges there to the tolerance
itself. The energies are one-sided and the solver stops at the tolerance,
so at `maxm=64` they are 1e-6 to 8e-5 from the levels, where the Arnoldi
search, converged further, gave 3e-7. Per level the solver is 5 to 25
times slower than NH-DMRG, as the cost estimate below said.

Three things were learned on the way.

- The stop of the plan alone does not end at `maxm=20`. The first run
  measured only when every matrix residual was below the trigger; on the
  PT chain they stalled at 1e-5 to 8e-5 from about iteration 60, and the
  run spent its 4000 products in 807 s for measured residuals of 6.7e-5.
  A stall now triggers the measurement too: the largest matrix residual
  of the wanted pairs, at its lowest over the last 15 iterations, above
  half its lowest before. The run then took 282 s.
- The products HZ are formed with the cap of `maxm` lifted and the cutoff
  at 0, so that S, A and K are those of H in the span of the compressed
  basis; a combination of stored products is never used as the product of
  a combination, and a restart forms its products anew. At `maxm=64`
  nothing truncates and the matrix residual equals the measured one.
- The two ways to form a residual vector were compared by wall time
  (`phase3_direction_sum_maxm20.out`, `phase3_direction_sum_maxm64.out`,
  seed 0, run before the repairs of the review below, which do not touch
  how a direction is formed): the sum over the stored Z and HZ needs
  about half the products
  and is slower in all four cases (404 against 282 s, 174 against 168,
  141 against 131, 119 against 97), since its sums of up to 80 states
  cost more than a product. The default is one product on the compressed
  Ritz vector, and `direction="sum"` stays as a keyword.

A Fable agent read the code, the tests and the logs. It found no path
that returns a wrong energy, residual or flag, and three faults in when
the solver gives up and what it then says, all repaired before the gate
logs above were rerun. A stall counted a failure for every pair, so a run
that is only slow could be locked with a warning that blames `maxm`: a
failure now counts toward the lock only when the measured state has
reached `maxm`, and any other pair above the tolerance ends on the budget
with its own message. The failures were counted by position in the
order, which is noise for tied levels: they are now counted per level,
matched by energy. And nothing stopped a run where no direction can be
added. Two of its checks were run (`phase3_review_checks.py` and its
`.out`), on the code before these repairs. On the Hatano-Nelson chain with open ends at t_r/t_l = 0.05, 8
sites, where nothing truncates, the solver converged with no lock (78 s,
residuals 1e-8 to 8e-7). With the Ritz vector summed in one group instead
of groups of four, the largest residual at `maxm=20` was 6.6e-5 against
6.5e-5, so the bond dimension is what limits it and not the grouping. The
tests gained a residual through $\langle x\vert H^\dagger H\vert x\rangle$,
which shares nothing with the solver, the budget path, the locked
path on v3, and an agreement test on pyitensor's JAX backend on the CPU
(the author's pick for the GPU, below). The stop logic as repaired was not
read again by a second model.

The gate matches energies only, so the copies of the degenerate PT level
were checked apart (`phase3_copies.py` and its `.out`, 10 sites, seed 0).
The four returned states are independent, but the two copies have an
overlap of 0.92 at `maxm=20`, smallest singular value of their Gram
matrix 0.08, and 0.61 at `maxm=64`. Any basis of the eigenspace is a
valid answer, but at `maxm=20` this one is ill-conditioned. Making the
copies orthogonal inside their group would multiply their residuals by up
to the inverse of that singular value; it is left as a lead.

The first step of this phase ran the solver on ED vectors at the
tolerance of MPS, 1e-6 (`phase3_ed_tolerance.py` and its `.out`). On the
gate chains the distance to the level is at most the residual. On the
Hatano-Nelson chain with open ends it is up to 38 times the residual at
t_r/t_l = 0.2 (condition numbers up to 1e3), and at t_r/t_l = 0.05
(condition numbers 1e5 to 1e7) up to 2.4e4 times: values 1e-2 from the
level, as large as the level spacing of 0.015, with no warning, measured
against the exact spectrum of the Hermitian chain the open chain is
similar to. The factor 50 of the gate therefore holds only for condition
numbers up to about 1e3. This is what kappa*r of Phase 4 reports, and it
is a question for the author before Phase 4: its window of 50 times the
summed residuals cannot pair the left and right states of such a chain.

v3 runs the same code (one test, 6 sites); the gate was not run on v3. A
conserved sector refuses on MPS, as do v2 and `julia_live`. The author's
pick of 2026-11-30 for the GPU: after this phase, agreement with NumPy on
JAX on the CPU, done (the test passes on a 4-site chain); the count of
transfers on the card of d22 later, inside its device sweep.

The plan of this phase, as it was written before the work:

The rule of this phase is that an approximation is allowed where it costs
only speed, and not where a number is reported.

- The basis does not have to be orthogonal, since $S$ is measured. The
  orthogonalization uses the default compressed sums.
- The residual vectors that expand the basis are search directions. They
  are compressed to `maxm`. Two ways to form one are to be compared by
  wall time: the sum over the stored $Z$ and $HZ$, which has up to twice
  `mmax` terms, or one more product on the compressed Ritz vector.
- A Ritz vector is a sum of up to `mmax` basis states. An exact sum of 60
  states at `maxm=64` does not fit in memory, an estimated 0.5 GB per site
  that was not measured. The sum is done in groups of at most eight by the
  exact method. The basis is close to orthonormal, so the coefficients do
  not cancel as they do in `nhlevels.py`.
- The stop has two steps. When the residual from the matrices is below the
  larger of the tolerance and 1e-7 of the scale, the Ritz vector is formed
  and compressed to `maxm`, its energy is its own Rayleigh quotient, and
  its residual is measured with the session's `residual_norm`, which
  truncates nothing. The pair is converged only if this number passes. If
  it does not, the pair is expanded once more with the residual vector of
  the compressed state. A pair is measured at most three times. After the
  third failure it is locked and returned with its measured residual and a
  warning that names `maxm`, since the bond dimension is then what limits
  it.
- The default tolerance on MPS is the scale times the larger of 1e-6 and
  30 times the square root of the cutoff. Below that floor the compression
  of the returned state alone sets the residual.
- The random starts are seeded MPS, as in `clik.py`.

Backends: `"python"` first, then v3, which has `sum_mps_weighted`,
`residual_norm` and seeded starts. The module is in `algebra/`, it takes no
array namespace of its own, and all its heavy work is in session calls, so
the GPU rule of `pyitensor` is met by construction. What it does in a
conserved sector follows what the Arnoldi route does there today: check
that first, and do not widen it without a test.

Gate, on `"python"`, both chains, 10 sites, the four lowest levels of the
PT chain and the two lowest of the non-reciprocal one, compared with ED as
sets. With $r$ the measured residual of a returned state:

- At `maxm=64`: $r$ below 3e-5 times the scale at the default cutoff of
  1e-12, and below 1e-6 times the scale at a cutoff of 1e-16, with the
  distance to ED below $50\,r$ in both. At the default cutoff the Arnoldi
  route gives 1e-5 and NH-DMRG 3e-6, and the Schur vectors 0.3 to 0.6.
- At `maxm=20`: $r$ below 1e-3 times the scale, about 5e-3 on these
  chains, and the distance to ED below $50\,r$. The right state of NH-DMRG
  has a residual of 1e-4 to 2e-3 there, and the Arnoldi state 0.05 to
  0.1.

The factor 50 is the largest eigenvalue condition number met on these
chains, and the energy of this phase is one-sided, so it is judged by the
residual and not against the biorthogonal energy of NH-DMRG. The wall time
is recorded against the 15 to 75 s of the Arnoldi route, without a bound.
If the second bullet fails, the method loses its accuracy under truncation
as Arnoldi does. The plan then stops, and the penalty in NH-DMRG of "What
is not in the plan, and why" becomes the route to try.

A cost estimate, so that nobody is surprised: the Arnoldi run costs about
0.1 s per product at 10 sites, and the new solver needs 340 to 800 products
for four levels plus the sums of every new vector. This is a minute or
more, against 2 to 3 s for one level by NH-DMRG. The new solver does not
replace NH-DMRG for the ground pair.

### Phase 4: the left states

Done on 2026-11-30 (`pair_left_right` and `block_davidson_pairs` in
`src/dmrgpy/algebra/blockdavidson.py`, `tests/test_block_davidson_pairs.py`),
not wired into `get_excited_states`, since the author's choices 1 and 4 wait
for Phase 5. The gate below passed on MPS and on the non-reciprocal chain,
with one clause missed by a factor 1.7, and on the Hatano-Nelson chain after
a change of the pick that the first run asked for.

The first run on the Hatano-Nelson chain at t_r/t_l = 0.05 (10 sites, ED,
tol 1e-6) put all four levels in one kappa*r group, and the rotation of the
left states alone to $L'^\dagger R=1$ raised their residuals from 1e-6 to
1e-2 (`phase4_variants_ed.py` and its `.out`). The reason is that the
overlaps $\langle l\vert r\rangle$ are 1e-7 there, below their own error
of 1e-6, so the rotation mixes the left states of distinct levels. Three
variants were measured on the same states. The author picked the two-sided
Rayleigh-Ritz inside the group, the eigenvectors of the pencil
$(L'^\dagger HR, L'^\dagger R)$, which rotates both sides: it is
biorthogonal, and in the median over the three seeds its energies are ten
times closer to the levels than the one-sided ones. A group of one level is
left as the runs gave it.

The gate, as measured (`phase4_gate_ed.out`, `phase4_gate_mps_maxm64.out`,
`phase4_gate_mps_maxm20.out`):

- Non-reciprocal chain, ED, tol 1e-8: the biorthogonal energies are 4e-15
  to 4e-14 from the levels, against 7e-10 to 4e-8 for the one-sided ones,
  kappa equals the dense value to three digits, and $L'^\dagger R$ is the
  identity to 2.5e-16. The certificate is 1.1e-8 and 1.7e-8 on two pairs,
  above the tolerance that the gate named. Each run converges its residual
  at its own Rayleigh quotient, and the certificate takes both residuals at
  the biorthogonal energy, about kappa*r away. The tests bound it at three
  times the tolerance.
- Hatano-Nelson chain, ED, tol 1e-6: nothing raises, and the biorthogonal
  energy is closer to its level than the one-sided one in 11 of 12 pairs,
  by up to 1e4 on the lowest level (4e-8 against 1e-5). The clause "within
  kappa*r of a level" holds and says nothing, since kappa*r is 1e3 to 3e5 of
  the scale. The certificates of the group are 5e-4 to 2e-2.
- `"python"` MPS, non-reciprocal chain, 10 sites, two levels: at `maxm=64`
  the certificate is 1.7e-5 to 2.8e-5 (bound 3e-5), at `maxm=20` 1.9e-5
  to 3.1e-5 (bound 1e-3), kappa is the dense 4.752 at both, $L'^\dagger
  R$ is the identity to 6e-16, and the biorthogonal energy is 5e-10 to
  6.5e-9 from the level, against 1.4e-6 to 8.4e-5 for the one-sided one.
  A run takes 138 to 182 s at `maxm=64` and 306 to 367 s at `maxm=20`,
  both sides together.

A Fable agent read the code, the tests and the logs. It found no path that
returns a wrong energy, kappa or certificate for the returned states, and
these faults. All were repaired, and both gates were rerun after the
repairs with the same energies and certificates. The groups
started from the tie window of the returned values, which is 1e-13 when they
share a real part, so the copies of a level were joined only through a kappa
that the noise of their pairing set: a test passed by this accident. They
now start from the larger of the window and the sum of the two residuals.
The two-sided step assumed $L'^\dagger R=1$, which holds on MPS only to the
truncation: the pencil is now built from the overlaps of the uncompressed
states, and each left state is one compressed sum. The left vectors of a
repeated eigenvalue of the pencil were not biorthogonal (0.086 off the
diagonal on a degenerate level), and are now taken as $(M Y)^{-\dagger}$.
A Ritz value whose residual was never formed could grow the wanted set of
the left run. Several test bounds were set against noise or could not fail
on a wrong pairing, and were replaced by bounds on the measured numbers.

The certificate itself is per unit norm of each state, which is the
certificate of `nhdmrg()` divided by the norms; the code does not call
`nhdmrg._certificate`. A pair above the tolerance had no signal of its own.
A Fable agent, standing in for the author that night, picked a warning only
for the pairs whose states were recombined in a group, above ten times the
tolerance. A warning on every certificate above that would fire on a pair
left as the runs gave it at kappa 1.2e3, whose certificate was 30 to 50
times the tolerance with the better energy. `info["converged"]` reports
the rest. What was not run: a group of several levels on MPS beyond the
degenerate pair of the 6-site PT chain in the tests, and any ill-conditioned
chain on MPS.

The author's pick of 2026-11-30: each returned pair carries its residual
r and kappa*r, kappa = 1/|<l|r>| of its normalized left and right states,
next to `excited_residuals`, with no warning on kappa*r. The residual is
a backward error, and on the open Hatano-Nelson chain at t_r/t_l = 0.05
(kappa 1e5 to 1e7) pairs at r = 2e-8 lie up to 3e-5 from the level, where
a warning above the level gap would fire on the correct result.

The pairing follows the author's pick of 2026-11-30 (choice 6): each
right state takes the nearest conjugate left value, each left state used
once, and levels closer than kappa*r of either form one group, inside
which the left states are biorthogonalized. This replaces the window of
50 times the residuals below wherever the two differ.

The solver is run a second time on $H^\dagger$. Its selection is not the
order by real part: it takes the Ritz values nearest to the conjugates of
the right levels that were found. With an independent order, a tied set
that is cut by $n$ gives the left states of the other members, as the
docstring of `algebra.biorthogonal_ground_state` explains. Each right state
gets the left states whose eigenvalues are within a window of $E^*$, the
larger of the Ritz tie window and 50 times the sum of the two measured
residuals, the factor of the gate of Phase 3. The right and left states
that fall in one window form a group, and inside a group the left states
are rotated so that $L^\dagger R$ is the identity, which is what
`algebra._left_in_eigenspace` does for one state. Each pair then goes
through `nhdmrg._certificate`, and its energy becomes the biorthogonal
value. The cost is twice that of the right states. Tests use the
non-reciprocal chain, since on a complex-symmetric $H$ a wrong left state
passes every check.

How the pick is built, written before the first run. The pairing is a pure
function of the right and left values, their residuals and the measured
matrices $L^\dagger R$ and $L^\dagger L$, tested on its own. The kappa of a
pair needs its left state, so the groups are first formed by the Ritz tie
window, the left states are rotated, kappa is read from the rotated pair,
groups closer than kappa*r are joined, and this repeats until the groups
stop changing. Inside a group the rotated left states are the ones of least
norm in the span of the group's left states with $L'^\dagger R=1$, which
for one state is the projection of `algebra._left_in_eigenspace`. The
first run of the gate replaced this last step for groups of more than one
level, see the results below. A group
with fewer left than right states, or with kappa above 1e12, raises. The
left run takes, for every target, one Ritz value, with each value used
once, and grows over further values as close to a target as the sum of
the two residuals, as the right run grows over a tie. Every reported number
is measured on the final states: the residuals of both sides at the
biorthogonal energy (untruncated on MPS), $L'^\dagger R$ and kappa.

Gate, three seeds each:

- ED vectors, the non-reciprocal chain at 10 sites, four levels, `tol`
  1e-8: the certificate below the tolerance, $L'^\dagger R$ within a group
  equal to the identity to 1e-10, kappa equal to the dense value
  $\lVert l\rVert\lVert r\rVert/\lvert\langle l\vert r\rangle\rvert$ to 10%
  on the levels that are not degenerate, and the biorthogonal energy at
  most as far from the level as the one-sided energy, or below 1e-12.
- ED vectors, the Hatano-Nelson chain with open ends at t_r/t_l = 0.05,
  10 sites, four levels, `tol` 1e-6: nothing raises, every biorthogonal
  energy is within kappa*r of a distinct one among the lowest levels, and
  in the median over the pairs it is closer to the level than the
  one-sided energy.
- `"python"` MPS, the non-reciprocal chain at 10 sites, the two lowest
  levels: at `maxm=64` the certificate below 3e-5 and $L'^\dagger R$
  within a group equal to the identity to 1e-6; at `maxm=20` the
  certificate below 1e-3. At both, the biorthogonal energy within 50 times
  the certificate of the level and kappa equal to the dense value to 10%.

### Phase 5: the hard cases

Running on Triton since the night of 2026-11-30 (the record of the runs
is written when they end). One result came first and changed the code.
On the driven XXZ Lindbladian of 4 sites, where nothing truncates, the
MPS solver spent its budget of 4000 products per side in 15 min with
residuals still at 1e-1 (`phase5_local_lind4.out`). The relative
residuals of the first iterations are about 0.5, the sum of two of them
joined every gap of the growth over a tie, and the wanted set sat at its
cap of 11 for 300 iterations, on ED as well. Since 2026-12-01 a residual
widens the window of a tie only once it is at most ten times the
tolerance, a Fable pick standing in for the author, and the MPS budget is
200 times `mmax`, since an added vector costs two products there. On ED
vectors at `mmax=40`, three seeds, every level is still found with its
copies on the five chains of `phase5_tie_growth.py`, and the products go
down: on the Lindbladian from 2467 to 3233 to 1632 to 1913 at tol 1e-8
and from 1858 to 2427 to 797 to 945 at 3e-5, on the non-reciprocal chain
from 922 to 1133 to 709 to 892 (`phase5_tie_growth.out`). On `"python"`
MPS (`phase5_mps_rule.py`, the Phase 3 gate and `phase3_copies.py`, logs
`phase5_mps_rule_task0.out` and `_task1.out`, one Cascade Lake core) the
gate of Phase 3 passes again in all seeds, with 400 to 410 products on the
PT chain at `maxm=64` (351 to 505 before) and its pairs locked by `maxm`
at residuals of 7e-5 at `maxm=20`. The two copies of the degenerate PT
level are less parallel than before, an overlap of 0.63 at `maxm=20`
(0.92 before) and 0.14 at 64 (0.61). The PT chain with `nwant=2` still
grows to its four levels with the copies, and the 4-site Lindbladian now
converges in 2433 to 3155 products and 209 to 323 s, five levels at a
distance of 3e-6 or less, where it spent 4000 products per side before.

Three comparisons, each with operator applications, wall time, peak
memory, success over three seeds and the number of tied levels that come
out:

- The PT chain at 14 and 16 sites, `maxm=30` and 64, against
  `get_nh_levels` (3 of 3 levels at 14, 9 of 9 at 16) and `nhdmrg()`. The
  question is whether one MPS per level passes the certificate at
  `maxm=30` on 16 sites, where the Ritz vector of `get_nh_levels` needs 64.
- The driven XXZ Lindbladian of `tests/test_krylov_spectrum.py` at 4 and 6
  sites against `get_krylov_spectrum` (3 s and 26 s on `"python"`).
- The non-reciprocal chain at 14 sites, three levels, against ED.

One restart at 16 sites is run first with its memory read, before any full
run. A run that does not fit one process and 6 GB goes to Triton, as a job
of at least 30 minutes, with the `sbatch` line proposed to the author
first. The numbers of this phase are what the first of "Choices that are
the author's" is decided on.

#### The record of the runs, 2026-12-01

The runs are on `"python"`, the backend Triton has, one Cascade Lake core
each with BLAS at one thread, at the default MPS tolerance $3\times10^{-5}$.
Two arrays ran the same 15 tasks: job 21970421 on the code before the
growth rule above, and job 21976691 on commit dfa98bf8, which has it. Job
21977554 reran on commit b63b469f the calls that the SVD failure below
ended. The logs are in `phase5_runs/`, the stdout of each array task as
`p5_<job>_<task>.out` (old rule), `p5b_<job>_<task>.out` (new rule) and
`p5c_<job>_<task>.out` (rerun), with the wall time, the peak memory and the
exit status of each call in the matching `.timing` file. The table is the
new rule. A product is one MPO
application; the two numbers are the right run and the left run on
$H^\dagger$. The certificate is relative to the scale of $H$, and the
distance to the nearest exact level is absolute.

| case | seeds done | wall time | products | peak | levels | certificate | distance to ED |
|---|---|---|---|---|---|---|---|
| PT 14, `maxm=64` | 3 of 3 | 4669 to 4801 s | 1164 to 1222 + 1166 to 1172 | 568 MB | 4 of 4, both copies | 2.0e-5 to 6.0e-5 | 1.8e-9 to 2.4e-7 |
| PT 14, `maxm=30` | 3 of 3 | 3020 to 3353 s | 1762 to 1820 + 1708 to 1916 | 486 MB | 4 of 4, both copies, locked by `maxm` | 3.5e-5 to 1.4e-4 | 1.1e-8 to 5.0e-7 |
| PT 16, `maxm=30` | 3 of 3 | 4355 to 5224 s | 1218 to 1546 + 2324 to 2904 | 608 MB | 4, locked by `maxm`, 1 to 3 of them resolved | 1.2e-4 to 2.7e-2 | 8.9e-8 to 2.7e-2 |
| non-reciprocal 14, `maxm=64` | 3 of 3 | 3638 to 5495 s | 889 to 1434 + 864 to 1362 | 606 MB | 2 of 3, the third locked by `maxm` | 1.5e-5 to 7.8e-5; 5.5e-3 to 1.2e-2 | 5e-10 to 3e-9; 8.5e-6 to 7.4e-3 |
| non-reciprocal 14, `maxm=30` | 1 of 1 | 1951 s | 1021 + 1683 | 531 MB | 2 of 3, the third locked by `maxm` | 2.6e-5 to 2.8e-5; 4.4e-3 | 2.3e-9 to 3.9e-9; 2.0e-5 |
| Lindbladian 4, `maxm=64` | 3 of 3 | 670 to 703 s | 2433 to 3155 + 2579 to 3291 | 292 MB | 5, the tied pair grown in | 3.5e-7 to 1.1e-4 | 4.6e-14 to 2.9e-9 |

What we read in it is the following. On the PT chain at 14 sites the
solver gives every one of the four tied levels, the two copies of the
degenerate real level included, with $\kappa$ between 7.1 and 10.1 and the
eigenvalue to $5\times10^{-7}$ or better, also at `maxm=30` where every pair is
locked by the bond dimension. `get_nh_levels()` on the same chain takes 38
to 39 s at `maxm=64` and 23 to 26 s at 30, gives the three distinct levels with
residuals of 1e-6 to 3e-6 at 64, at a distance of 5e-8 to 1e-5, and the
degenerate level once; one seed adds a level at $-3.61766$ with residual
1.9e-4, 2.2e-4 away from the exact one. `nhdmrg()` takes 36 to 88 s for one
level and fails its certificate in two seeds of three at 64 (distance
1.5e-7 and 7.1e-4) and in all three at 30 (3.3e-5 to 7.8e-3). So the new solver is the only route
that gives the copies and the left states, and it is about 100 times slower
per level than the imaginary-time route: about 1200 s per level against
about 13 s. Against `nhdmrg()`, the baseline of choice 5, it is 1200 s
against 36 to 88 s for one level, 14 to 33 times, so the ten times of
choice 5 is passed too.

The question of the plan for 16 sites, whether one MPS per level passes
the certificate at `maxm=30`, has a negative answer. Sixteen levels share
the lowest real part there. The four pairs lock by `maxm` with
certificates of 1.2e-4 to 2.7e-2, and in each seed one to three of them
are 3e-4 to 2.7e-2 away from any level, with a warning. `get_nh_levels()` takes
28 to 32 s at `maxm=30` and gives 8 or 9 of the 9 distinct values, with
residuals of 7e-5 to 8e-4 and distances of 5e-6 to 2e-4. `nhdmrg()` takes
41 to 47 s, gives one level at 2.4e-8 to 7.8e-6, and never passes its
certificate. So at 16 sites the imaginary-time route is both faster and
more accurate. At `maxm=64` the new rule, seed 0, takes 10467 s and 1170
+ 1310 products, and its four pairs still lock by `maxm`, with
certificates of 4.1e-4 to 1.0e-2 and distances of 3.3e-7 to 6.6e-4, with
a warning. `get_nh_levels()` gives 9 of 9 levels at $10^{-7}$ with
residuals of 1e-6 in 65 to 74 s, and `nhdmrg()` one level at $10^{-10}$
in 70 to 81 s. So the bond dimension that is enough for the imaginary-time
Ritz vectors is not enough for the states of the block solver at 16 sites.
The old rule there took 21555 s, grew the tie to its cap of 11 pairs, and
gave certificates of 3.3e-4 to 4.1e-2 and values up to 0.1 away.

On the non-reciprocal chain the conjugate pair of lowest real part comes
out at $10^{-9}$ in every seed. The third wanted level is the degenerate
pair at $-5.170959\mp1.078398i$, and there every run locks by `maxm` with a
certificate of 4.4e-3 to 1.2e-2, and $\kappa$ of 36 to 480. Seed 2 at
`maxm=64` returns it at 8.5e-6; seed 1 returns a value 7.4e-3 from it; seed
0 and the run at `maxm=30` return the level $-5.167718\mp0.931957i$, the
seventh by real part, 0.15 from the wanted one along the imaginary axis.
Every one of these runs warns, so the number is not silently wrong, but the
wanted level is not resolved at `maxm=64`.

The backend does not change the picture. The 14-site PT chain at
`maxm=64`, seed 0, on ITensor v3 (`phase5_v3.py`, log
`phase5_v3_pt14_m64_0.out`, one 4.8 GHz core of a workstation, so its wall
times do not compare with the table) takes 6361 s and 1100 + 1164
products for the same four levels at 7e-9 to 2.2e-7, against 86 s for
`get_nh_levels()` and 368 s for `nhdmrg()`, which fails its certificate.
The ratio to `get_nh_levels()` in wall time is 74, against 123 on
`"python"`. The likely reason v3 is not faster is that the PT chain has a
complex MPO, which was measured to cost v3 3 to 4 times more on the
correlators of 2026-08; it was not measured here.

On the Lindbladian of 4 sites everything converges, with the eigenvalues at
$10^{-9}$ or better. `get_krylov_spectrum()` at its defaults takes 8 s there
and its values are 6e-3 to 9e-2 from the exact levels, with residuals of
0.05 to 0.6, so it is no reference at this accuracy. On the Lindbladian of
6 sites only seed 0 ended, in the rerun: 7660 s, the budget of 8000
products per side spent, four levels at $4\times10^{-8}$ or better, one of
them with a certificate of 1.6e-3 and a warning. `get_krylov_spectrum()`
takes 42 s there, with residuals of 0.16 to 0.98.

The rule of 2026-12-01 is what made the difference on the last two chains.
With the old rule, every level of the non-reciprocal chain and of both
Lindbladians was joined into one group of 6 to 11 pairs, the two-sided
Rayleigh-Ritz recombined all of them, and their certificates were 5e-2 to
1.8: the 4-site Lindbladian spent its 4000 products per side in 903 to
923 s, the 6-site one in 4302 to 4770 s. On the PT chain the old rule found
the same levels with 15 to 25 percent more wall time (5562 to 6353 s at
`maxm=64`).

Sixteen calls of the two arrays ended with `numpy.linalg.LinAlgError: SVD
did not converge`, after 6 minutes to 3 h 9 min each: every run of the PT
chain at 16 sites except the old-rule seed 0 at `maxm=64`, one at 14, the
non-reciprocal chain at `maxm=30` on the old code, and all three
Lindbladians of 6 sites on the new code. Every one was raised in the same place, the MPS sum
$Hx-ex$ of a residual (`compressed_residual`, through `sum_mps_weighted`
and the SVD of `pyitensor/svd.py`). No warning of an overflow or a NaN came
before it, which points to the divide-and-conquer driver `gesdd`, known to
fail on some finite matrices. Commit b63b469f makes the thin SVD of
`"python"` retry with the QR-iteration driver `gesvd` on a finite matrix,
and job 21977554 reruns the six failed calls of the new rule and the
first seed of the PT chain at 14 sites and `maxm=30`, which neither array
had, with `phase5_capture.py` saving every matrix that `gesdd` fails on.
That confirms the mechanism. The nine matrices captured by 06:00 are
finite, complex, between 111x128 and 287x256, with smallest singular
values of 1e-16 to 7e-10, `gesvd` converges on every one, and one run
printed `Intel oneMKL ERROR: Parameter 4 was incorrect on entry to
DLASCL`, so the failure is inside MKL's driver. Four of the five reruns
that ended first met one or two such failures and finished, and the fifth
met none; the two later ones, the PT chain at 16 sites and `maxm=64` and
the Lindbladian of 6 sites, met three and one and finished. Seeds 1 and 2
of the PT chain at 16 sites and `maxm=64` run in job 21978478; seeds 1 and
2 of the 6-site Lindbladian were not rerun.

### Phase 6, only if Phase 5 asks for it

- A shift: `sigma=` with the harmonic extraction, test space
  $(H-\sigma)Z$, for levels inside the spectrum. This is the projection of
  GPLHR.
- A preconditioner: one sweep solve of $(H-\sigma)$ on each residual,
  `implicit.linear_solve` on `"python"`. The measured gain on ED vectors is
  a factor 2 to 3.5 in applications at $\sigma$ well below the spectrum,
  with a solve and a product counted as one each, and
  each solve costs a sweep, so the gate is wall time on MPS and not the
  count.
- The generalized problem $A\psi=\lambda M\psi$: the matrix $S$ becomes
  $Z^\dagger MZ$. Out of scope until a user of `mpsiram_generalized` needs
  it.

### Phase 7: documents

The `docs-sync` skill is the procedure: the "Excited states" page of the
guide, `docs/development.md` (the solver and its dispatch),
`ROADMAP.md` (the row of the non-Hermitian excited states),
`docs/numerical_changes.md`, and one example under
`examples/non_hermitian/` with the `new-example` skill, which plots the
levels of the non-reciprocal chain in the complex plane against ED.

## What is not in the plan, and why

- A new eigensolver for ED: scipy found every level and every copy in the
  tests above, at 1e-14. The single Arnoldi search of Phase 1 is cheaper
  still on these chains, but it has no rule for degenerate copies.
- A two-sided Krylov-Schur solve inside NH-DMRG: the record of 2026-11-15
  shows that the two-sided algorithm of ITensorNHDMRG.jl does not do better
  on the PT chain at 12 sites, and I have no measurement that the local
  solve is what stalls.
- FEAST: several linear solves per state and iteration at complex shifts
  close to the spectrum, with the solver we trust least.
- bbDMRG: a new truncation, so a rewrite of the three NH-DMRG ports.
- A block version of `get_nh_levels` on its logarithmic grid: not tried.
  One fixed step fails, as measured above.

One idea is left for later and is mine, not from a paper I read: excited
states by NH-DMRG itself, with the found pairs moved away by
$H+w\lvert r\rangle\langle l\rvert$, the biorthogonal form of the overlap
penalty. Where NH-DMRG converges this would cost seconds per level, and
the tables above say that its states are close to the best of their bond
dimension. It needs accurate left states and it inherits the stall on
tied levels. It is the route to try if the gate of Phase 3 fails.

## Rules the implementation keeps

- Every threshold is relative to a scale of the problem
  (`.claude/rules/thresholds.md`); the Ritz tie window is the one that is
  already there, not a new one.
- A dispatch is written with `docs/development.md` 4.10 open: no keyword
  that is swallowed, no short circuit ahead of a cache key, and the solver
  choice is part of `method_key` if it becomes a setting.
- No rule of `.claude/rules/non-hermitian.md` is undone: the default of
  `gs_energy()` and the order of an ED spectrum stay.
- The `julia_live` tests run for Phase 1 and for every later change to the
  route behind `get_excited_states`, since that route runs on `julia_live`.
- Locally one Python calculation at a time, BLAS at one thread, 6 GB.
- A test on MPS sends the bond dimension to the session, or goes through
  the public method that does. The first baseline of this note did not.

## Choices that are the author's

Each one has my recommendation first.

1. What runs behind `get_excited_states(n>1)` on a non-Hermitian $H$, once
   Phase 5 has its numbers.
   - The block Davidson solver on `"python"` and v3 if it passed the gate
     of Phase 3, the repaired Arnoldi route elsewhere (recommended before
     Phase 5).
   - The repaired Arnoldi route everywhere, the new solver by keyword only.

   After Phase 5 my recommendation moves to the second option. The new
   solver is the only route that gives the degenerate copies and the left
   states, but it is 50 to 100 times slower per level than
   `get_nh_levels()` at 14 sites, and at 16 sites and `maxm=30` it is
   also less accurate. Note that `get_nh_levels()` is not an option of
   this choice: the repaired Arnoldi route behind `get_excited_states`
   was not run in Phase 5 at 14 or 16 sites, so this recommendation rests
   on the imaginary-time route as the fast reference.
2. Whether Phase 1 goes in alone, before the rest.
   - Yes, as its own commits with their entries in the ledger
     (recommended).
   - Together with Phase 3.
3. The default search of the repaired route, item 3 of Phase 1.
   - One search for $n$ plus six levels with `ncv=40`, then the small
     diagonalization. It found the four lowest levels on both chains in
     three seeds, and a degenerate copy only through rounding
     (recommended).
   - The recursive search of today with the small diagonalization. It
     finds the copies of the PT chain and two of four levels on the
     non-reciprocal chain.
4. How the left states are asked for in Phase 4.
   - A keyword `left=True` on `get_excited_states`, which then returns
     three lists (recommended).
   - A new method next to `get_nh_levels`.
5. Whether the biorthogonal penalty in NH-DMRG is tried.
   - Only if the gate of Phase 3 fails, or if the new solver is more than
     ten times slower per level than NH-DMRG at 14 sites (recommended).
   - In any case.
   - Not at all.
6. How Phase 4 pairs left and right states when the levels are
   ill-conditioned. Asked after Phase 3: on the Hatano-Nelson chain with
   open ends at t_r/t_l = 0.05 a pair at the tolerance of MPS is up to
   1e-2 from its level, as large as the level spacing, and a window of 50
   times the summed residuals cannot pair it.
   - Pair each right state with the nearest conjugate left value, each
     left state used once, then join into one group the levels closer
     than kappa*r of either and biorthogonalize inside the group
     (recommended).
   - Keep the window of 50 times the residuals, and raise when a right
     state has no left partner inside it.
   - Leave such chains out of Phase 4, and say so in the docstring.

   The author picked the first option on 2026-11-30.

On 2026-12-01 the author settled the open items in five groups, by the
rule that results are physically correct and accurate, and that the
interface is consistent, predictable and robust.

- An uncertified result (a level locked by `maxm`, a residual above the
  tolerance, an EX residue on an incomplete basis) is returned with its
  certificate and a `RuntimeWarning` that names it, on every method. This
  keeps `PAIR_WARN` and the warnings of the EX correlator on MPS.
- The default favours speed and completeness comes by a keyword: the
  repaired Arnoldi route stays behind `get_excited_states`, the block
  Davidson solver with the copies and the left states is asked for by a
  keyword. This is the second option of choice 1, and the biorthogonal
  penalty of choice 5 is not tried for now.
- Every non-Hermitian correlator uses the left ground state as its bra,
  $\langle L_0\rvert A(z-H)^{-1}B\lvert R_0\rangle$, the form of the guide.
  KPM has it already; CVM and EX move to it, which changes their numbers
  and needs a ledger entry.
- Left states are asked for by `left=True` on every non-Hermitian method,
  which then returns energies, right states and left states. This is the
  first option of choice 4.
- Random starts stay random, and the spread is reported instead of hidden:
  tests check over several seeds, and results carry their run-to-run
  spread. The `gesvd` retry is kept where it is, and no seed is fixed by
  default.

## Sources

- Vecharynski, Yang and Xue, GPLHR, arXiv:1506.06829, read in full.
- Wu, Yang, Chen, Wang and Chen, MPS-GPLHR, arXiv:2610.15387, read in full.
- Dektor and coworkers, arXiv:2502.19578; Rano and Larsson,
  arXiv:2506.22574; Baiardi and coworkers, DMRG[FEAST], arXiv:2110.00092;
  Liao, arXiv:2409.07354; Zhong, Pan and Lin, arXiv:2401.15000: the first
  40k characters of each were read word by word, and the rest came as a
  summary. Only the first part is used here, so their benchmarks are not
  quoted.
- Westhoff, Moroder, Schollwöck and Paeckel, CLIK-MPS, arXiv:2509.07709.
- `docs/audit_2026_11_15_hole_hunt.md`, finding 3, and
  `docs/development.md` 4.4 for the NH-DMRG and imaginary-time numbers on
  the PT chain.
