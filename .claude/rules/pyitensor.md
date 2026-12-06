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
imaginary part of a complex value written into a real array. A sector
solve stays complex (its start, `sector.sector_mps`, has complex
coefficients). `pyitensor.chain.REAL_ARITHMETIC = False` turns it off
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
