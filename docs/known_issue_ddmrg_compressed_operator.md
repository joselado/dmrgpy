# Known issue: the variational correction vector on long chains

**Status**: the operator is FIXED on v3 and `"python"` on 2026-12-01. The
weights near a pole are a lower bound that converges slowly in `cvm_maxm`,
by the construction of the functional (below); since 2026-12-02 the route
reports how much weight its truncations lose and warns naming `cvm_maxm`,
and it stays experimental. `submode="CVM_explicit"` is the working route
at one frequency. `julia_live` still builds the compressed MPO and is not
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

The weights near a pole are too low at a fixed `cvm_maxm`, and the reason
is the functional, not the convergence of the sweep. The minimum of W over
MPS of bond dimension `cvm_maxm` is above its exact minimum, so the weight
-W/(pi eta) is below the exact one, and near a pole the missing part falls
slowly with the bond dimension. On the Kondo chain at eta 0.02, omega 0.3
and cvm_maxm 32 the weight is 8% low on 12 sites, 31% low on 14 sites and
46% low on 16 sites. Raising `cvm_local_maxiter` does not change this: on
14 sites with a cap of 2000 no local solve ends at the cap and the weight
is still 31% low, so the cap warning was silent. On 8 sites the weight at
omega 0.3 is 0.22 of ED at cvm_maxm 8 and 0.999997 at 16. The direct solve
of `submode="CVM_explicit"` at the same bond dimension is 1.0% off on 12
sites and 3.1% off on 14 sites (`docs/development.md`, the direct solve of
the resolvent).

Since 2026-12-02 the route returns its certificate: half the sum over the
two-site updates of the last sweep of W(after the split) - W(after the
local solve), relative to |W|, the weight the truncations lost relative to
the returned weight (`info=True` key `truncation_loss`). Above
`cvm_weight_tol` (default 1e-2) it warns naming `cvm_maxm` and points to
`submode="CVM_explicit"`. Its ratio to the true relative error, against
ED (`docs/direct_correction_vector/dv.py`, logs `dv*.log` there):

| sites | `cvm_maxm` | omega | weight/ED | certificate | certificate/error |
|---|---|---|---|---|---|
| 8 | 4 | 0.3 | 0.043 | 1.2 | 1.3 |
| 8 | 4 | 0 | 0.19 | 22 | 27 |
| 8 | 8 | 0.3 | 0.22 | 14 | 17 |
| 8 | 8 | 0 | 0.887 | 0.17 | 1.5 |
| 8 | 12 | 0.3 | 0.99972 | 3.5e-4 | 1.2 |
| 8 | 12 | 0 | 0.99991 | 1.2e-4 | 1.2 |
| 8 | 16 | 0.3 | 0.999997 | 2.9e-6 | 0.99 |
| 8 | 16 | 0 | 0.9999993 | 6.9e-7 | 0.99 to 1.01 |
| 10 | 4 | 0.3 | 0.13 | 1.6 | 1.8 |
| 10 | 4 | 0 | 0.42 | 0.92 | 1.6 |
| 10 | 8 | 0.3 | 0.43 | 1.2 | 2.1 |
| 10 | 8 | 0 | 0.81 | 0.26 | 1.4 |
| 10 | 12 | 0.3 | 0.88 | 0.15 | 1.3 |
| 10 | 12 | 0 | 0.985 | 1.7e-2 | 1.2 |
| 10 | 16 | 0.3 | 0.99983 | 1.8e-4 | 1.1 |
| 10 | 16 | 0 | 0.99998 | 3.3e-5 | 1.3 |
| 12 | 32 | 0.3 | 0.918 | 0.13 | 1.55 |
| 12 | 32 | 0 | 0.9929 | 8.6e-3 | 1.2 |
| 14 | 32 | 0.3 | 0.693 | 0.47 | 1.5 |
| 14 | 32 | 0 | 0.9971 | 3.4e-3 | 1.2 |

v3 and `"python"` give the same certificate on every row to the printed
digits. Below an error of 0.2 the ratio is 0.99 to 1.55, so the
certificate is close to the error itself, and above it the certificate
overestimates, up to 27 times. The rows near 1 at 8 sites and
`cvm_maxm=16` are at the error of the ground state.

The cap warning now says that a converged local solve does not certify
the weight. The route does not grow the bond dimension by itself.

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
