# Plan: more of the random sketch across dmrgpy

In the following we see where the random sketch of `pyitensor/sketch.py`
and `mpscpp3/sketch.h` runs today, what is wrong or unchecked around it,
where it does not run yet, and which new methods it makes cheap enough to
build. The design of the sketch itself is in `docs/development.md` 4.17.
The order follows the package priority: correctness first, then the
missing routes, then speed, then new methods.

## Where it runs today

Under `compress_method="auto"` the sketch takes a truncated sum that
contains an MPO-MPS product from the sizes `SKETCH_APPLY_BOND` (3 on both
backends), `SKETCH_SUM_STATES` (3 on `"python"`, 2 on v3) and
`SKETCH_PRODUCT_BOND` (25 since 2026-12-24; on v3 1 since the 2026-12-18b hunt). On `"python"` and v3 this covers KPM, NH-KPM,
BiCGSTAB, the residual of a linear solve, ROOTN's Lanczos basis, the CLIK
residuals, every `apply_operator` (so `A*wf`, `exponential()` and each
factor of the Taylor anneal of the purification), and on v3 also the
companions of `TDVP_GSE` and a sum of two states (`wf1+wf2`), which stays
deterministic on `"python"`.

What stays deterministic on v3 is of three kinds. The sums of two MPO (H
minus lambda A, formed in every sweep of `gs_energy_generalized` and
`nhdmrg_generalized`, the shift of KPM, `sum_mpo`) are small next to the
sweep around them. The sums in a conserved sector, among them the charged
channels of `kpmsector.py` (`Chain::apply_charged_terms`), have no sketch
by design. KPM with `kpm_energy_truncate` takes the sketch in its recursion
since 2026-12-25. `julia_live` has no sketch at all.

## Correctness

**The non-Hermitian certificate is read 5 to 15 times low** (measured
2026-12-18). `nhdmrg._measure` forms `Hc*psir - eu*psir` and the left
residual with the MPS algebra, so the apply and the sum are truncated at
the chain's `maxm`. The residual is the part of H|psir> outside the span
of psir, so it needs more bond dimension than the state has. This is the
mechanism of the 2026-09-24c variance finding (finding 7) and of the old
CLIK route. `excited._measure_nh_residuals` already uses
`residual_norm_untruncated`; `nhdmrg`, `nhdmrg_generalized`, `nhlevels`
and `backward_error` do not. Heisenberg chain plus 0.3i Sz_0, 8 sweeps,
one try, the certificate against the same quantity formed without
truncation:

| backend, sites, `maxm` | `"auto"` | `"deterministic"` | without truncation |
|---|---|---|---|
| `"python"`, 10, 6 | 1.97e-3 | 1.97e-3 | 1.93e-2 |
| v3, 10, 6 | 1.73e-3 | 1.94e-3 | 1.92e-2 |
| v3, 14, 8 | 3.14e-4 | 3.00e-4 | 2.84e-3 |
| `"python"`, 14, 8 | 3.29e-4 | 3.03e-4 | 2.84e-3 |

With the default five tries and the warnings on, a pair passes silently
once the certificate falls below `tol=1e-4`:

| backend, sites, `maxm` | certificate | without truncation | warned |
|---|---|---|---|
| v3, 14, 12 | 9.5e-5 | 1.4e-3 | no |
| `"python"`, 14, 12 | 9.9e-5 | 1.4e-3 | no |
| v3, 14, 16 | 3.2e-5 | 1.6e-4 | no |
| v3, 10, 10 | 1.2e-4 | 1.1e-3 | yes, after 5 tries |

So in practice the threshold is about 1e-3 rather than 1e-4: a pair 14
times above the tolerance is returned with no warning.

The sketch is not the cause, since the deterministic route is as low. The
sketch is the fix: `residual_norm_untruncated` on `"python"` and on v3
outside a sector is the sketched residual (`implicit._residual`,
`Chain::residual_with`), low by less than 1% and linear in the MPO bond.
The column without truncation is the same whichever route solved the pair
(1.927e-2 on `"python"` at 10 sites for both), which checks that sketched
residual here. The fix changes which pairs warn and retry, and which route
`nhlevels` keeps, so it goes through the hole-hunt record with a reviewer,
a test (a truncated pair whose true residual is above `tol` warns) and an
entry in `docs/numerical_changes.md`. Once the residual is honest, `tol`
itself needs a decision, since pairs at working bond dimension will warn
and retry more often. `excited._measure_nh_residuals` already takes
`max(tol, NH_EXCITED_CUTOFF_FACTOR*sqrt(cutoff))` on MPS.

**The same random states at every call.** (Superseded: since the
2026-12-18b hunt, finding 5, a public call carries one generator over its
operations; see `docs/development.md` section 4.17.) Each apply, sum and product
draws its random product states from seed 0 (`sketched_sum` with no
generator, and `std::mt19937_64 rng(0)` in v3's `apply_mpo`,
`sum_mps_weighted`, `combination_norm` and `gse_add_basis`). Inside one
KPM recursion or one BiCGSTAB solve the generator carries over. A
recursion made of separate calls draws the same states at every step: the
8 factors times the steps of the Taylor anneal, the Lanczos steps of
ROOTN, the companions of every `TDVP_GSE` time step on v3, a user's loop
of `A*wf`. Then the error of the sketch can point the same way at every
step and add up linearly. This is read from the code and not measured.
The check is the thermal energy of the Taylor anneal and one ROOTN
frequency, against ED at 12 sites, with seed 0 at every call and with a
fresh seed per call, over 5 seeds. If it matters, the fix is one generator
per session, seeded once and carried over the calls, so a session still
repeats.

**A test over seeds.** The package rule is that random starts stay random
and tests check the spread over several seeds. Only
`test_truncated_sum_is_close_to_the_best_one` varies the seed of the
sketch. KPM, BiCGSTAB, ROOTN and the CLIK residual need one test each over
5 seeds against ED, with the spread as the tolerance. The open error of
KPM at the edge of the Chebyshev window (|x| near 1) belongs here: over
seeds we see whether it is a bias or a spread.

**The crossover at small size.** The thresholds were measured at 30 sites
and bond dimension 128. `"auto"` takes the sketch for an apply from an MPO
bond of 3, so almost always, and the sketch draws chi+10 samples, 1.6 chi
at chi=16. Most calculations run at 10 to 20 sites and `maxm` 16 to 40.
The time and the error of both routes need a measurement there, on both
backends, and the threshold may need the bond dimension too.

**Callers not checked.** The open item of 2026-12-17: the callers of
`multiply_operators` under `"auto"` (the products of `StaticOperator`, the
`product` of `cliksession.py`) were not compared against
`"deterministic"`. Fermions were checked against ED once, with no test
left. One KPM test on a fermion chain with long-range hopping, against ED,
pins it.

The items of this section fit one small hunt with the `hole-hunt` skill:
one lens for residuals formed at `maxm` (the certificate above, and a
search for the same shape elsewhere), one for the seed (the two seed
items), one for `"auto"` (the crossover and the callers not checked).

## Where it does not run yet

**A sketch for conserved sectors.** A sketch mixes the charges of the
directions it drops, so it is off in a sector, except in the KPM of
`"python"`, which projects every vector back. Sectors pay off with size
(4.2x at 60 sites), the same regime where the sketch pays off, so today a
large calculation gets one of the two. A sketch with QN blocks keeps the
charge exactly. The open questions are of design: whether random product
states still work (a product state of definite charge samples one block
per bond) or a random MPS with a QN bond is needed, how many samples each
charge block gets (from the block sizes of the input bonds), and the cost.
This is the design of a new algorithm, so a Fable candidate: a design note
first, then a prototype on `"python"` (dense storage with a charge
grading, where the blocks are known), then v3 on ITensor's QN storage.
Validation: KPM, BiCGSTAB and ROOTN in a sector against ED in the sector,
and against `"deterministic"`.

On `"python"` this is done since 2026-12-24, by the dense sketch and a
projection on the sector (`Chain._sketched_sum`). A sketch inside the charge
blocks was tried there for every sum: it is slower up to a bond dimension of
64 and equal at 100. On v3 it is done since 2026-12-24 inside the charge blocks
(`mpscpp3/qnsketch.h`), where random product states are enough: each state of
a bond sees only the component of its own charge. The products of MPOs and the
subspace expansion of a sector stay open there.

**`julia_live`.** It has no sketch. The elementwise product by RSI already
runs there by sending the site arrays to Python (`mpsjulialive/arrays.jl`'s
`mps_site_arrays` and `mps_from_site_arrays`), and TASK exports the MPO
site tensors the same way. The same round trip runs `sketch.compress_sum`
unchanged for KPM (`kpm.jl`), BiCGSTAB (`bicgstab.jl`),
`mps_residual_norm` and the CLIK residuals. Julia is best effort, so this
is enough. The cost is one copy of the arrays per step, to be measured
against Julia's own SVD route at 30 sites with long-range couplings.

**`kpm_energy_truncate`.** Done on 2026-12-25 on both backends: the steps
from t_2 on take the sketch, and t_0 and t_1 stay as they were. The curve
then has the error of the sketched plain KPM at the same `kpmmaxm`
(`docs/development.md` 4.17). It is experimental and is not ported to Julia.

## Speed

**The CLIK residuals on v3.** At 16 spins the sketch takes 651 s against
152 s for the matrix of G^dag G, and more than 2300 s at 20 spins.
`Chain::combination_norm` and `clik.sketched_residuals` run one whole
sketch per Ritz vector, with the same seed and the same 2m terms. The
first sweep, the left sketches of every G|rho_i> and |rho_i>, does not
depend on the coefficients, so it is the same at every call, and the MPO
and the states are converted to arrays every time. A profile says how much
of the time this is. If it dominates, the first sweep runs once per Krylov
basis and only the last two run per Ritz vector. With the same seed the
residuals are the same to rounding, which `tests/test_krylov_spectrum.py`
checks.

**The V100 timing** of the device kernels, Triton job 22353864, is already
open (`docs/gpu_cpu_performance.md`).

## New methods made cheap by the sketch

What the sketch makes cheap is a sum of many MPS, or of an MPO times many
MPS, in one truncation. Two time-evolution methods are built on exactly
that, and dmrgpy has neither (`tevol_method` is TDVP, TDVP_GSE, TDVP_CBE
or TEBD).

**Global Krylov time evolution**, the global Krylov method of the
time-evolution review of Paeckel, Kohler, Swoboda, Manmana, Schollwock and
Hubig (Ann. Phys. 411, 167998, arXiv:1901.05824). Each time step builds a
Krylov space of whole MPS, as ROOTN's `_lanczos_basis_mps` already does
with one sketched sum per Lanczos step, and exponentiates H in it. It has
no projection error and takes couplings of any range. Its cost is the
entanglement of the Krylov vectors, so it is a method for short times and
long-range couplings. It also gives a reference for the first steps of
TDVP, where the projection error of TDVP is largest.

**Chebyshev time evolution**, of Halimeh, Kolley and McCulloch (Phys. Rev.
B 92, 115130). It is the KPM recursion that exists, with the state summed
along it as sum_n (2-delta_n0) (-i)^n J_n(W t) T_n(H)|psi>, one running
sum per output time, each step one sketched sum of three terms. One
recursion gives the states at all the times of a grid, with no time-step
error. The same running sums, with the KPM coefficients of a resolvent,
give the correction vector G(omega)B|gs> at chosen frequencies, which can
start the sweep solver of `CVM_explicit` and `inverse_solver="sweep"`
close to its answer. So one piece of code serves the Chebyshev evolution
and this warm start.

Done on 2026-12-24 inside `exponential()` and `evolve_WF`
(`mpsalgebratk/chebexp.py`), which already have their row and their tests.
The warm start of the correction vector is open.

Each method goes through the gate of a new physics method: a row in
`src/dmrgpy/capabilities.py`, experimental until it names its tests,
agreement with ED on two models (a long-range XXZ chain and a fermion
chain) and with a second backend at 30 sites, then a guide section.

Of lower value, from the arXiv scan of 2026-12-09: the structure-preserving
compression of arXiv:2611.27408, a scalar correction at the orthogonality
center that restores the energy after a truncation. In the third sweep of
the sketch it is one number. It is open whether it helps or only hides a
drift that serves as a diagnostic.

## How the work is run

Every agent runs on Opus, or on Fable for the design of the sketch with QN
blocks. An agent runs only its own tests and the tests of the files it
touched, and the main session runs the default suite before a push. At
most three Python processes at once across all agents, with BLAS threads
pinned to one.
