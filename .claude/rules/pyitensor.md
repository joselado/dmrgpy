---
paths:
  - "src/dmrgpy/pyitensor/**"
  - "tests/test_mpo_automaton_builder.py"
  - "tests/test_audit_*pyitensor*.py"
  - "tests/test_audit_*mpobuilder*.py"
  - "tests/test_*gpu*.py"
---

# The pure-Python backend (`pyitensor/`)

These are the notes CLAUDE.md used to carry inside its "DMRG, pure Python"
bullet; they load when a file under `pyitensor/` is read, written or
edited. What `pyitensor/` is, and where it sits in the dispatch, is still
in CLAUDE.md.

## A new method also runs on the GPU

New `pyitensor` methods are written to run on the GPU as well, whenever
that is possible, locked by the author on 2026-10-24 ("whenever we
implement a new method, if possible, we should write it so that it also
works on the GPU", for pyitensor). The way we do this is by taking the
array namespace from `pyitensor/backend.py` (`xp = backend.xp()`, once
per function) instead of `np`, moving host data to the backend at one
entry point, bringing back only scalars and small matrices
(`backend.scalar`, `backend.to_host`), and never writing into an array
in place without `backend.setblock`/`backend.setrow`; a new method is
then checked under `backend.set_backend("jax")` against its NumPy
result. `pyitensor/task.py` is a worked example. When a step cannot run
on the device, say so in the method's docstring.

## The MPO builder

MPO construction is not one of the simplifications `"python"` takes:
`pyitensor/mpobuilder.py`'s `to_mpo` assembles the finite-state machine over the terms' partial products directly (the shape ITensor's
own `toMPO(...,{"Exact",true})` produces), O(L^2) instead of the old
O(L^4) sum-and-compress, keeping two sweeps afterwards purely to honour
`cutoff`/`maxdim`, the first exact and only the return one truncating (a
truncating first sweep compressed any operator whose coefficients were
all below about 2e-7 into a different one), and an operator whose largest
coefficient is below 1 is built at unit scale and scaled back, like
v2/v3's `to_mpo_unit()`. Two rules in there are load-bearing and easy to
get subtly wrong: the coefficient goes on the transition into the final
state (so terms differing only by a coefficient still share partial
states), and transitions into that state accumulate while structural
ones are assigned (two syntactically identical terms trace the same path,
so their coefficients must sum while their shared structure must not be
written twice). The old construction is kept as `_sum_of_term_mpos`, the
reference the machine is tested against in
`tests/test_mpo_automaton_builder.py`.

## DMRG mixes noise into its Lanczos starts

This is a durable rule of the hole hunts; CLAUDE.md keeps one line of it.
`pyitensor/dmrg.py`'s `_noisy_start` adds a random vector of relative
weight `noise`, from its own generator reseeded per `dmrg()` call, on the
first sweep of a fresh start only; without it a state that falls into one sector of an exact
symmetry at its first local solve stays there (two equivalent spins,
-4.470573 for -5.917370). Do NOT remove it on the grounds that the random
MPS start is enough, and do NOT widen it to more sweeps, warm starts or
the global random stream without reading finding 11's Status
(`test_audit_2026_10_23_leads.py`).

## A real Hamiltonian runs in float64

Since 2026-12-06 a ground-state solve (`Chain.gs_energy`), the excited
states, the band-edge bound (`_maximum_energy`) and the KPM recursion of
a real H from a real state run inside `backend.real_arithmetic()`, where
`backend.asarray` keeps a real array float64 instead of making it
complex. It is about twice as fast (100-site Heisenberg chain at
maxm=128: 171 s to 59 s). The operator is taken real by `chain._real_mpo`,
which REFUSES a bond whose real span is smaller than its dimension rather
than cutting it (`task.real_mpo` cuts), so no weak channel is lost; the
state is made complex128 again before it leaves the solve, so nothing
downstream ever sees a float64 array. Two rules keep it safe: only turn
real arithmetic on where every input of the sweep is real, and allocate a
store that may receive their values with `backend.zeros_for(shape,
arrays)`, never with a dtype taken from one input, since NumPy drops the
imaginary part of a complex value written into a real array. A dense sector
solve stays complex (its start, `sector.sector_mps`, has complex
coefficients); the block-sparse ground state of a sector (below) runs a
real H in float64 from a real start. `pyitensor.chain.REAL_ARITHMETIC =
False` turns both off
(`tests/test_python_real_arithmetic.py`).

## The DMRG sweep

Four things make a `"python"` ground-state sweep about 1.3x to 1.6x faster
since 2026-12-06, and each has a limit that is easy to cross.

- The Davidson basis lives in two row stores of `niter` rows, written with
  `backend.setrow`, and the Rayleigh matrix grows by one column per step
  (`_davidson_ground_state`). Allocate the stores with `zeros_for`, so that
  a real solve stays real.
- `dmrg()` hands the right environments of its backward half-sweep to the
  next sweep in a dict it owns. Never key such a store by `id()`, since a
  freed tensor's id is reused, and do not pass the dict where H changes
  between sweeps (`dmrg_generalized`).
- The DMRG local solves take the matvec plan in which the vector is never
  transposed (`kernels._plan_vector_in_place`, `two_site_heff(...,
  in_place=True)`). Time evolution keeps the old plan on purpose: the stiff
  Lindbladian of `test_lindblad.py` cancels to 1e-8 of its terms near the
  steady state, a perturbation of 1e-11 of the matvec output moved its
  occupations by 7e-4 to 1e-2 against ED, and the new sums moved them by
  3e-3. Do NOT turn it on for TDVP without fixing that sensitivity first.
- The DMRG split takes the thin SVD with no Gram attempt
  (`_DMRG_SPLIT_GRAM`), since at a cutoff of 1e-12 the Gram route gave up on
  most bulk bonds anyway. Do NOT replace it by the density-matrix split
  (eigh of the Gram matrix on the orthonormal side, no SVD): it was 16%
  faster, but it rotates the kept vectors of small singular value s by about
  eps (s_max/s)^2, and the real-gauge residual of an NRG head
  (`test_nrgmps.py`) went from 8.8e-12 to 1.7e-10.

Aligning every bond basis of a sector solve with the charges of its block
(rotate the kept basis to diagonalize the block charge after each split)
was implemented and measured, and it does not speed up the sweeps: on the
100-site Heisenberg chain at Sz=0 and maxm 64, the sweep at which the
energy is within 1e-8 of its last value was 5, 6, 8, 5, 8 and more than 9
for start draws 2 to 6 and 1 without it, and 5, 6, 7, 6, 7 and more than 9
with it. The 2x of the first prototype came from the start draw: it ran
the aligned solve on the second draw of `sector_mps`, which converges fast
either way.

## The density-matrix apply and sum run on arrays

Since 2026-12-06 `mpsalgebra._apply_densitymatrix` and
`_sum_densitymatrix` run on plain arrays in a fixed layout
(`_apply_densitymatrix_arrays`, `_sum_densitymatrix_arrays`). The ITensor
kernels stay as the reference (`DENSITYMATRIX_KERNEL` and
`SUM_DENSITYMATRIX_KERNEL = "itensor"`), and
`tests/test_pyitensor_densitymatrix_kernels.py` holds the two together to
1e-12. Three things in there are easy to undo by accident.

- The environment of the apply moves by three matrix products, with K and
  K^dag folded into one small matrix Q per site. Do NOT go back to
  contracting K and then K^dag one at a time: each of those small
  contractions copied the whole chi^2 w^2 d intermediate, 29% of a KPM
  correlator on 30 sites at kpmmaxm=64.
- `right_orthogonal=` of the sum skips the self-environment of an input.
  Only a caller that built that input may pass it, as
  `Chain._chebyshev_step` does for the apply output (center 1). A wrong
  flag gives a wrong state, not an error.
- `Chain._chebyshev_norm2` reads <a|a> of a KPM vector off its center
  tensor, which holds only for the outputs of the apply and the sum; the
  energy truncation changes the gauge and takes `inner()`.

The fused Chebyshev step, one density-matrix truncation of 2H|a> - |am>
in place of the apply and the sum, was prototyped twice and not taken: it
is 1.15x at 30 sites and kpmmaxm=50, and it moves the spectrum at the
truncation level, since it is another truncation.

## The ground state of a sector is block-sparse

Since 2026-12-06 `Chain.gs_energy` in a conserved sector can run the
two-site sweep of `pyitensor/qndmrg.py` on charge blocks (off by default,
`qndmrg.ENABLED`, since the same night: a start with no amplitude in a
charge H conserves exactly, the singly occupied impurity of
`ysr.kondo_chain` at Sz=0, gave +1.149 for -2.005), as v3 does with QN
indices, and hands back the graded dense MPS of `grading.py`. It is about
13 times faster than the dense route at 60 sites and faster than v3, and it
needs no charge penalty, since a block tensor has nowhere to store an
amplitude outside the sector. Three things in it are load-bearing:

- The MPO is built from the machine of `mpobuilder._automaton_mpo`, whose
  channels carry definite charges, and compressed block by block
  (`qndmrg._compress`, `grading.block_svd` inside the charge blocks of a
  bond), never taken from `Chain.H`. The compressing SVD of `to_mpo`
  rotates channels of equal weight (S+ and S- of a Heisenberg chain) into
  mixtures of charges, so the channels of `Chain.H` have no definite
  charge. Do NOT build the block operator from the compressed MPO, and do
  NOT drop the block compression: the machine has O(n) channels for a
  long-range term (89 against 21 on a 30-site 1/r chain).
- The block route conserves EXACTLY every charge H conserves, also the
  ones the sector does not fix (S^z on a Hubbard chain at fixed Nf, the
  occupation of a Kondo impurity at fixed Sz). Its fresh start is
  `qndmrg.random_block_state`, Gaussian blocks on every charge of every
  bond that a product state of the sector passes through, so it has
  weight on every block of every such charge. Do NOT go back to
  `sector.sector_mps` for this route: at 2Sz = 0 its plan is all sites
  empty, its permutations keep every site empty or doubly occupied, and
  `ysr.kondo_chain` (5 Wilson sites, J = 0.6, Delta = 0.1) stopped at the
  impurity penalty, +0.86 against -2.41, for every draw. And the first
  sweep of a fresh start solves its local problems with at least
  `qndmrg.FRESH_NITER` = 40 Davidson steps: the first local solve that
  holds the impurity decides its occupation for good, and with 4 steps it
  stopped at +4.18 where the local lowest state was -1.14 (2Sz = 1,
  J = 1.2, Delta = 0, ends at +2.21 against -2.51). Do NOT lower it
  (`tests/test_sector_block_dmrg.py::test_a_kondo_impurity_reaches_single_occupancy`).
  A warm start keeps the blocks it has: a caller's start with no weight in
  the lowest block of such a charge stays out of it.
- It calls `dmrg._davidson_ground_state` through the module, so a test
  that wraps it sees these solves too, and it shares the Davidson budget,
  the stops, `svd._truncate` and the first-sweep noise rule of the dense
  sweep. A change to those in `dmrg.py` reaches both routes.

The route falls back to the dense route, with no warning, for CBE, padded
bonds, a device backend (the code takes `backend.xp()` but was not run
under JAX), an operator with a channel of no definite charge and a start
that cannot be graded; `qndmrg.ENABLED = False` turns it off (it is on by
default). Excited
states, the generalized solve, the band edges and the non-Hermitian solves
of a sector stay dense with the penalty (`tests/test_sector_block_dmrg.py`).
