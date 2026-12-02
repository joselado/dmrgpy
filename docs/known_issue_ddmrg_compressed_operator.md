# Known issue: the variational correction vector on long chains

**Status**: the operator is FIXED on v3 and `"python"` on 2026-12-01; the
convergence of the weights in `cvm_maxm` is OPEN, so the route stays
experimental. `julia_live` still builds the compressed MPO and is not
fixed. Guarded on 2026-11-27 (`tests/test_ddmrg_operator_guard.py`),
fixed by the operator set (`tests/test_ddmrg_operator_set.py`,
`tests/test_operator_set.py`).

## What went wrong

The variational correction vector (dynamical DMRG, Jeckelmann) minimizes
W(x) = <x|M|x> - 2 Re<b|x> with M = (H-E0-omega)^2 + eta^2 and
b = -eta B|GS>. Its minimum gives the spectral weight, which is not
negative for the pair (B^dagger, B) this route serves. Both v3
(`Chain::ddmrg_correction_vector` in `mpscpp3/chain_session.h`) and
`"python"` (`pyitensor/chain.py`) used to build M as one MPO: the sum
H - c, then the product of that with itself, then the sum with eta^2, all
compressed at the DMRG cutoff.

From about 16 sites this compressed M is not positive any more, so W has
no minimum and the local conjugate gradient meets negative curvature. On
two spins on two Wilson chains (`ysr.spin_chain_on_metal`, Js = 0.3,
Lambda = 2, maxm 64), the error of <GS|M|GS> in units of eta^2 = 4e-4,
at omega = 0 and cutoff 1e-10 on v3:

| sites | 8 | 12 | 16 | 20 | 28 | 36 | 44 |
|---|---|---|---|---|---|---|---|
| error / eta^2 | 0 | 0 | -11 | -75 | -271 | -357 | -381 |

On 44 sites <GS|M|GS> was -0.152 against +4.0e-4. A smaller cutoff was
not a fix: on 44 sites the error was -92, -35, -11.0 and -10.7 eta^2 at
cutoff 1e-11, 1e-12, 1e-14 and 1e-16.

## Which part of the compression breaks it

We measured three operators on `"python"`, the same model, cutoff 1e-10,
no bond limit on the operator, cvm_maxm 32, two sweeps. The scripts and
their logs are in `docs/known_issue_ddmrg_compressed_operator/`: `m1.py`
with `m16.log`, `m20.log`, `m44.log` (44 sites on the ground state only)
and `ladder_8_10_compression_forced.log` (8 and 10 sites with a
compression that truncates); `m2.py` with the bond-dimension ladders
`l8py.log`, `l8v3.log`, `l10py.log`, `l10v3.log`; `cost.py` with the
16-site runs `c16v3.log`, `c16py.log`; `gpu.py` with `gpu.log`.

- the compressed MPO of M (the old route);
- a compressed MPO of H^2 alone, with -2c H and c^2 + eta^2 kept outside
  as a second term and a number;
- two layers of the uncompressed H, with -2c H and the number outside.

| sites | M compressed | H^2 compressed, sum outside | two layers |
|---|---|---|---|
| 16, omega 0 | -11.4 | -1.6e-9 | 6e-10 |
| 20, omega 0.3 | -45.3 | -3.1e-8 | -1e-10 |
| 44, omega 0 and 0.3 | -343, -355 | -21.7 | -6e-10 |

These are errors of <GS|M|GS> in units of eta^2. The compressed H^2 is
-8.7e-3 off in absolute units on 44 sites, so its error grows as 1/eta^2
when eta goes down (-348 eta^2 at eta = 0.005). On 8 and 10 sites a
compression that truncates (cutoff 1e-6, or a bond limit between 9 and
12) makes it fail already: -2.1 eta^2 and one local solve with negative
curvature at cutoff 1e-6 on 8 sites, -1e4 eta^2 and every solve negative
at cutoff 1e-4. So the sum and the product are both at fault: keeping
the sum outside moves the failure from 16 to about 44 sites, and only
the uncompressed product removes it.

Per matrix-vector product inside the sweep, on 16 and 20 sites, the
compressed M costs 9 to 10 ms, the compressed H^2 11 to 14 ms and the
two layers 26 to 31 ms, so two layers are about 3 times the old route
and 2.3 times the compressed H^2.

## The fix

M is an operator set (`pyitensor/mposet.py`, `mpscpp3/operator_set.h`,
`docs/development.md` "The operator set"): H H as two layers of the
uncompressed H, H, and the number c^2 + eta^2. Nothing is compressed, so
the local action at a bond is P (H-c)^2 P + eta^2 with P the projector on
the tangent space of the state, which is at least eta^2 by construction,
at any size and cutoff. The numbers -2c and c^2 + eta^2 are coefficients
outside the tensors, so one set of environments serves every frequency.
b = -eta B|GS> is applied exactly (on v3 in a sector by the
density-matrix apply at cutoff 1e-16), so W of any x is not below the
exact minimum and the weight is not above the exact weight of that ground
state.

What it gives, measured on the same model:

- <GS|M|GS> right to 1e-9 eta^2 on 8 to 44 sites, on both backends.
- No local solve with negative curvature at any size or bond dimension
  tried, cvm_maxm 2 to 32 on 8 to 20 sites; the smallest curvature met
  is 21 eta^2 on 16 sites and 122 eta^2 on 20 sites at omega 0.
- At cvm_maxm 2 to 16 on 8 and 10 sites the weight is between 0 and ED.
  On 8 sites at omega 0 it is 0.0015, 0.0031, 0.19, 0.89 and 0.999999 of
  ED at cvm_maxm 2, 3, 4, 8 and 16 (the old route gives 0.0007, 0.0032,
  0.11, 0.89 and 0.999999).
- v3 and `"python"` agree to the solver tolerance (`tests/test_ddmrg_operator_set.py`).

The cost per sweep, measured on d22 (one core, omega 0, eta 0.02, the
old code built from `master` in the same tree, `cost.py`, logs
`c12old.log`, `c12new.log`):

| sites, cvm_maxm | v3 before | v3 now | `"python"` before | `"python"` now |
|---|---|---|---|---|
| 8, 16 | 0.3 s | 2.9 s | 0.6 s | 2.3 s |
| 12, 32 | 4.4 s | 39.7 s | 12.3 s | 38.0 s |

On `"python"` this is the factor 3 of the matrix-vector products. On v3
it is 9 to 10, and the cause was measured at the middle bond of the
12-site chain: everything is real in both routes, the number of local
iterations is the same (3261 against 3200 per sweep), and one local
action costs 16.3 ms against 0.66 ms. v3's H has a link of dimension 8
there, so H H carries 64 channels where the compressed M had 10, and the
four contractions with the layer tensors take 11.8 ms. It is the honest
cost of the uncompressed product. Most of its channels are linearly
dependent, and an exact reduction (deparallelization) would cut it
without a truncation relative to the Frobenius norm; this is open. The weights on 12 sites are 0.0417907 and 0.0417905
before, 0.0417914 and 0.0417919 now (v3, `"python"`).

The check stays: `cvm.py` compares <GS|M|GS> from the operator set with
||H|GS>||^2 - 2c<H> + c^2 + eta^2 from H applied without truncation, at
every frequency, and raises above a tenth of eta^2 plus 1e-10 of the
terms that cancel. Its two contractions are done once per call. `cvm.py`
also still raises on a weight below -1e-6 of ||B|GS>||^2/(pi eta).

## What stays open

The weights are not shown to be converged. On 8 sites the weight at
omega 0.3 is 0.22 of ED at cvm_maxm 8 and 0.999997 at 16, with W flat
from the first sweep at 8, so the variational sweep is stuck at a bond
dimension that is too small and nothing in it says so. On 16 and 20
sites at cvm_maxm 32, 20 to 32 local solves of the last sweep end at 200
conjugate-gradient iterations, with exit residuals up to 2e-7 against
1e-10: the local system has a condition number of about
(bandwidth/eta)^2. The route now warns when a solve of its last sweep
ends at `cvm_local_maxiter` (default 200), and `info=True` returns the
counts, but it does not grow the bond dimension or check the weight in
`cvm_maxm` by itself. Another investigation runs on this.

The same shows between the backends. On 8 and 10 sites at cvm_maxm 2 to
16 v3 and `"python"` agree to 1e-7 or better. On 16 sites at eta 0.1 and
omega 0, with every local solve converged, the weight is 0.010825 (v3)
against 0.010602 (`"python"`) at cvm_maxm 16 and 0.014323 against
0.014571 at cvm_maxm 32: it moves by a third between the two bond
dimensions, and the two backends stop about 2% apart, each a lower bound
of the exact weight of its own ground state. A Heisenberg chain of 16 sites at cvm_maxm 32 is converged,
and there the two agree to 1e-6.

Also open: `julia_live` (`mpsjulialive/ddmrg.jl`) still squares a
compressed MPO and has no operator check, so it fails as the old route
did from about 16 sites (its capability cell is "partial"); v2 has no
variational route.
