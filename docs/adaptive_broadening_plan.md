# Adaptive broadening of the NRG and TASK poles: a plan

We will now see how to give every pole of an NRG or TASK spectrum its
own broadening width, set by how much the pole moves with the twist z.
This is the method of Lee and Weichselbaum (PRB 94, 235127,
arXiv:1609.01248), as NRG Ljubljana 2026.12 implements it (GPL-3, the
license of dmrgpy, so its code may be mirrored). It is item B of
`nrg_ljubljana_methods_plan.md`. Nothing is built yet, and every number
called a target is to be measured.

## 1. What the fixed kernel does, and what adaptivity can cure

Today one mesh z gives discrete poles (w_k, W_k), `nrgspectral.curve`
broadens them with the log-Gaussian `zaverage.log_gaussian` of one
width b, and the nz curves are averaged. A level that follows the mesh
goes as Lambda^-z, so two neighbouring twists put the same pole
ln(Lambda)/nz apart in ln|w|. The fixed width is then the paper's width
for such a pole,

    b = alpha ln(Lambda)/nz,      alpha = b nz/ln(Lambda).

The present defaults are alpha = 1.73 (`impurity_didv` and
`stm_spectrum`) and 1.15 (`zaverage_stm_spectrum`), and the comb rule
of `impurity_didv`, b nz of about 1 at Lambda = 2, is alpha = 1.44. The
paper uses alpha from 1 to 2.

The fixed kernel is right for a pole that moves with the mesh. It is
too wide for a pole that physics pins: a level at eps_d with Gamma far
below b |eps_d|, the Kondo peaks at +-B in a field, a Hubbard band, the
inelastic step of a spin cluster at its exchange Js, the band edge.
Adaptive broadening narrows exactly these poles.

It does not cure everything. A power law xi^p carried by poles that
follow the mesh keeps its bias exp(p(p+1) b^2/4), since those poles keep
the width b. The gap edge of `zaverage.py` (1.27 at b = 0.4) is such a
case: the map to xi = sqrt(w^2 - Delta^2) is already the adaptive
kernel of the BCS dispersion, since a level sqrt(e_k^2 + Delta^2) has
|d ln xi/dz| = ln(Lambda). So the Shiba test below is expected to show
no gain, only no loss.

## 2. The width rule

A pole of the exact route is a pair (a, b) of states of one shell, at
w = E_a - E_b. Each state gets the slope d_a = <a|dH/dz|a>, the
Hellmann-Feynman derivative of its energy. The relative sensitivity is

    r = |d_a - d_b| / (|w| ln(Lambda)),

which is s/ln(Lambda) of the paper: r = 1 for a pole that follows the
mesh and r -> 0 for a pinned one. Only a difference of two slopes of
one shell enters, so the ground energy of the shell drops out. The
kernel of pole k is the present one with its own width,

    K_k(w) = log_gaussian(|w|, |w_k|, b_k),
    b_k = b r_k = alpha s_k/nz,      s_k = r_k ln(Lambda).

This is the kernel of `tools/broaden/adaptive.hpp`, the same function
as `log_gaussian`. It has unit area for any b_k, so the sum rule is
untouched, and r = 1 for every pole gives the fixed curve back. A pole
without a slope takes r = 1: the bin at w = 0, a TASK pole whose slope
we do not trust, a shell below the rounding floor of the slopes. Three
bounds act on the width.

- A cap, r <= R_MAX. The paper takes 2 at T = 0 and 8 at T > 0, NRG
  Ljubljana 8 always. We start from 2 and measure 8.
- A floor of one frequency bin, b_k >= ln(10)/bins_per_decade = 0.0115
  at the default 200. The ripple of the bins under a Gaussian is 1e-4
  at a width of one bin and 0.17 at half a bin.
- A floor from omega0, b_k |w_k| >= omega0. The form of the kernel, with
  its crossover to a Gaussian below omega0, does not change.

At T = 0 nothing else changes in `curve`: |w| below FLOOR omega_N is
read at the floor, one floor for all twists, and omega0 is omega_N. At
T > 0 the result is dI/dV with the Fermi function of the tip
(`thermal_didv`). The paper applies the log-Gaussian first and then a
linear pass with -f' at gamma = T/10 to get A(w). Our pass with -f' at
the true T is that step with the physical width, so the order is
already right. The floor b_k |w_k| >= omega0 = T/4 keeps every kernel
resolved by the grid of `thermal_didv` (T/64) and adds at most 0.5% to the
thermal width. At an omega0 far below T a pole narrower than about one step
of the grid is taken in closed form instead. Above THERMAL_FAR T the fixed
kernel reads A_b itself, since it changes there on the scale b|w| >> T; a
narrow line
does not, so every bias near a pole of width below THERMAL_FAR b T is
convolved with -f' too (phase 2). A(w) at T > 0 without the tip stays
as it is.
The slopes are those of the chain in use, on both meshes and for any
dos; the top interval does not scale with z, so the band edge has r
below 1 and sharpens.

## 3. dH/dz on the chain

dH/dz has the geometry of H, with the derivatives of the coefficients:
(d eps_n/dz) N_n on every site and (d t_n/dz) (f^dag_n f_{n+1} + h.c.)
on every bond. The chain orbitals of two twists are identified by
their index, a choice of frame on which the diagonal of dH/dz in an
eigenbasis does not depend. The hybridization tD and f_0 do not depend
on z.

We take the derivatives by finite differences of `wilson_chain` at
nearby twists, in one new function `wilsonchain.wilson_chain_dz`, as
the paper (a forward step 0.01/nz) and NRG Ljubljana (`adaptive_dz` =
1e-4, `ZStencil`) do. It serves both meshes and any dos. The Lanczos
map is exact to 1e-15, so a central step h = 1e-4 gives about 1e-8
relative, and an analytic derivative of the recursion for the flat
band would give the same numbers for more code. The function returns
the derivatives with respect to x = z ln(Lambda), the shift of the mesh
in ln|w|, so the code forms r = |d_a - d_b|/|w| with no Lambda, which
`spectral_poles` does not know. It takes them as `dz=(deps, dt)`.

The stencil needs care at z = 0, which `twists(nz)` always contains. At
z = 0+ an interval of zero weight is born at the band edge, and deep in
the chain it shifts the sites by two (the remark in `channel_twists`).
So t_n(z) should jump at z = 0+ and be continuous at z -> 1-, which
phase 0 confirms from both sides. We treat z = 0 as Z = 1, as NRG
Ljubljana does with z in (0, 1]: the derivative at z = 0 is the
backward one, from the chains at 1 - h and 1 - 2h, built with nint - 1
intervals so that the remainder is the continuation. For 0 < z <= h the
stencil is forward, for z + h >= 1 backward, and central otherwise.

With several baths each chain is differentiated at its own twist
`channel_twists(z, K)`, and on the interleaved step the derivatives are
merged with the plan of `merge_chains` at z, never merged again. A
chain given by hand (`wilson=(eps, t)`) has no derivative: adaptive
then needs `wilson_dz=(deps, dt)`, and without it the call falls back
to the fixed kernel and says so. Two checks go into info: deep in the
chain d t_n/dx must equal -t_n, and h and h/2 must agree.

## 4. Slopes through the shells

The seed. There are three start shells. A fermion cluster of
`impurity_poles` holds no Wilson site: its seed is zero, and the
derivative lists are (d eps_0, d eps_1, ...) and (0, d t_0, ...), the
zero for tD. A spin cluster (`spin_cluster_shell`, `cluster_shell`,
`channel_spin_shell`) holds the Wilson site 0: its seed is
(d eps_0/dz) N_0, with N_0 = sum_s F_s^T F_s from the annihilator of
that site, zero for a symmetric band. A hand-over shell
(`nrgmps.handover_shell`) takes the block matrix of the derivative MPO
of the head, contracted and rotated as the block Hamiltonian is.

The step. dH/dz is carried like H, not like an operator of `_carry`.
In the product basis of the new shell its block D is the kept block of
the old shell on the diagonal components, plus the site terms. The site
part is `_block_hamiltonian` called with zero old energies and the
derivative coefficients, on the abelian route and on multiplets alike
(dH/dz is a spin scalar with dQ = 0), so no new coefficient is needed.
Then, before `_Lean.trim` drops U,

    d_a = diag(U^T D U)      (all states),
    D_K = U_K^T D U_K        (kept block, for the next shell).

A shell stores one number per state, next to its energies. The cost is
one product D U per block, against the eigh of the same block: the
target is below 15% of the forward pass.

Centering. Our energies are absolute, so an uncentered block has a
diagonal of order D with differences of order omega_n. After every
shell we subtract the slope of its ground state from d and from D_K
(`center()` of `z_derivative.hpp`). With `flip` the slopes of (Q, 2Sz)
and (Q, -2Sz) are averaged together with the energies.

The rounding floor. Centering does not remove the rounding noise that
shell m has put into the block, of order eps omega_m. That noise is a
perturbation with the labels (Q, 2Sz) only. Its relevant part, a field
on a free moment, keeps its absolute size while the true block shrinks
as omega_n (the mechanism behind the flip average of the energies).
The worst case is a relative error of eps D/omega_n times a prefactor,
so slopes good to 1% down to 1e-14 D at best. A screened impurity
should do much better, and the route on multiplets, where SU(2) is
exact, better still. We measure it on the free chain, where the slopes
are sums of single-particle slopes. Below the measured floor a shell
takes r = 1, the right value at a fixed point, and info says from
which shell on.

Degenerate levels. The diagonal of dH/dz inside a degenerate level
depends on the basis only if dH/dz is not a multiple of the identity
there. For every symmetry of H(z) that holds at all z it is one, since
dH/dz is a scalar of that symmetry (Wigner-Eckart, appendix B of the
paper), and so it is for the exchange pairs of free fermions, which a
one-body operator cannot connect. So the eigenbasis as computed, which
NRG Ljubljana uses, is safe there, and only an accidental degeneracy
is open. A basis independent choice exists: the eigenvalues of D
inside the level, reached by rotating its eigenvectors before the
carry. We start without it, with a certificate, `slope_ambiguity`: the
largest off-diagonal element of D between states within the degeneracy
tolerance of `_truncate`, over ln(Lambda) omega_n.

## 5. Poles with a sensitivity: binning and broadening

The Lehmann sum forms w and W per block pair. With slopes it also
forms r from the outer difference of d, and the poles are binned in
(frequency, r), as in eq. 14 of the paper and `AdaptiveBins` of NRG
Ljubljana. This histogram is linear in the weights, which can be
negative, so an average of r per frequency bin is not an option.

- The frequency mesh is the present one. The r axis is geometric, from
  R_MIN = 1/64 to R_MAX, with 32 to 64 bins (the paper needs about 50).
  The count is fixed by the error against raw poles, which carry the
  exact r (`bins_per_decade=None`).
- `_Collector` gets a flat index over (frequency, r) in the same
  `bincount`, and the `idx` cache per block pair still holds. The
  cells are kept sparse, since at T > 0 `_Lean.bins` holds one
  collector per shell and operator, filled before the trim.
- `poles()` returns (omega, weight), one entry per filled cell, and a
  third array `sens` with r. Summed over r they are the old poles to
  rounding, so every present consumer works unchanged on them.
- `broaden`, `curve`, `curves` and `thermal_didv` take `sens=None`. In
  `broaden_poles` and `_half_line_kernel` b becomes one value per
  pole. Today b is a scalar there (its check, the three classes of the
  crossover h and the split by the sign of w all assume it), so b has
  to follow each selection of poles. Until the device collector is
  done, `device=` with adaptive runs the host route with a warning.

The keyword is `adaptive=False` on `spectral_poles`, `chain_poles` and
`impurity_poles` (compute the slopes, return `sens`) and on
`stm_spectrum`, `impurity_didv` and `ysr.get_stm_spectrum` (also use
them). The width keyword stays b, "the width of a pole that follows
the mesh", and info reports alpha = b nz/ln(Lambda). So `curve` needs
neither nz nor Lambda, `didv_from_twists` only has to pass `sens` on,
and no method gets a second width keyword. Adaptive is opt-in until
measured. If it agrees with the fixed kernel where both are valid and
is closer to the reference elsewhere, it becomes the default of
`impurity_didv` and `stm_spectrum`, with an entry in
`docs/numerical_changes.md`.

Certificates, in info and warned. The comb of the twist average
(COMB_TOL) stays: it is the check of b, and so of alpha. New ones:
`narrowest`, the smallest width that carries a share of the curve,
warned when it is below the spacing of es there; `negative`, the most
negative value of the curve over its peak, since weights of both signs
at one frequency no longer share a kernel; `slope_floor` and
`slope_ambiguity`; the two checks of the chain derivatives.

## 6. The TASK side

The slope of a Ritz state is <alpha|dH/dz|alpha>, with dH/dz the MPO
of the derivative coefficients. `task.projected_spectrum` is the model:
one batched `apply_many_flat` of the compressed MPO on the Krylov
store, the overlaps G = Q^H D Q, and diag(U^H G U), with
<GS|dH/dz|GS> from `ts.expectation`. The cost is the tangent-tangent
block of one operator, which `column=True` skips today, so the Krylov
stage may nearly double. Two things limit these slopes.

- The projector of the tangent space depends on z through the ground
  state, and a Ritz vector is not an eigenstate of H, so the slope of a
  Ritz value differs from that of its level by a term of the order of
  the residual of the full H: the Krylov residual, and the part of H|y>
  outside the tangent space, which truncation leaves at zero Krylov
  residual ("Phase 4, measured").
- The fixed kernel hides two combs on TASK: the mesh, and the Krylov
  space, whose unconverged Ritz poles each stand for a group of levels
  (the gap edge in `zaverage.py`). The slope knows only the first.

So the rule we propose is a gate, not a smoothing: a Ritz pole whose
residual is below its adaptive width b r |w| takes that width, and
every other pole keeps b (five widths since the review of phase 4,
"Phase 4, measured"). `kondo.md` forbids smoothing the T = 0 steps
of `get_kondo_spectrum` by the residual. A floor from the residual and
the pure rule are measured next to the gate, with nkry and nz raised.
In `zaverage.stm_poles` the kernel acts in xi, so the sensitivity is
r = |w dw/dz| / ((w^2 - Delta^2) ln(Lambda)), and subgap poles stay
Lorentzians. The pairing does not depend on z.

The head of `nrgmps` and `nrgclustermps`. The pinned lines of a
cluster sit here (its steps at Js are above w_join), so the head gains
only with TASK slopes, and the exact tail from its own carry.
`task_inputs` gains the arrays of the derivative MPO. Whether they are
there is a property of the saved inputs, so we propose a flag in
`_tip_task_key` (unlike the backend and precision of a run, which
`kondo.md` keeps out). A `PendingTask` saved without them finishes
with r = 1 and says so.

The join. `join_share` weights poles and each pole keeps its width, so
the fade works unchanged and the sum rule holds. A side without slopes
has r = 1. With slopes on both sides, the weighted mean r of the tail
and of the TASK poles inside the window is a new certificate without a
reference, next to `overlap`. The Krylov stop and basis_change are
certified on a curve at CHECK_B = 0.5 and say nothing about narrower
lines, so an adaptive call also reads the stop at its own b.

## 7. Tests

Every reference is computed in the test. The bounds of phase 2 below
are measured ones ("Phase 0, measured").

- Slopes against dense ED on two models (an Anderson orbital with
  U > 0, a Heisenberg cluster with a Kondo coupling), short chains
  with keep=None: d_a equals <a|dH/dz|a> of the dense matrices and the
  central difference of the dense eigenvalues at z +- h, as traces
  over degenerate levels (1e-7).
- U = 0 against the one-body slopes. At keep None every pole of d^dag
  sits at a level e_k of the one-body matrix and its slope is
  <k|dh/dx|k>, signed (1e-12). Truncated, r is compared with the exact
  r_k of the nearest level of the shell: the |W|-weighted mean of
  |r - r_k| below 1e-2 at keep 400 and z = 1/2, and at keep 1000 and
  z = 1/16 in the full suite. r is the sensitivity of the exact level,
  so the motion of a truncated pole is not a reference ("Phase 1,
  measured").
- dz = 2 (eps, t) on a start shell of zero energy: dH/dx = 2 H, so
  d = 2 e exactly under truncation, on both kinds of start shell with
  the seed, and over 60 shells, which pins the centering (1e-10 of
  omega).
- A free moment below omega 1e-16: d/e + 1 of the low levels below 0.1
  (1e-2 measured); without the flip average of the slopes it is 19 to
  6e4.
- The wrappers at keep None against the motion of their poles, where
  the motion is exact: a seed in `chain_poles` and `channel_poles`,
  and two baths in `impurity_poles` with a density of states, on both
  steps and at a wrapped twist.
- A decoupled tail (t = 0 after three sites, at a small keep, at T > 0
  and in a field): the poles weighted by their sensitivity give the
  resolvent of the untruncated short chain (1e-10).
- All r = 1 gives the fixed curve to 1e-12, and `sens` summed away
  gives the old poles.
- The resonant level, U = 0, eps_d = -0.05, Gamma = 1e-3 in units of
  D, against the continuum spectrum per spin,

      A(w) = (Gamma/pi) / ((w - eps_d - (Gamma/pi) ln|(D+w)/(D-w)|)^2
             + Gamma^2),      |w| < D,

  from the hybridization function of the flat band (not the Green
  function of the discrete chain, a comb), at Lambda = 2.5, nz = 4,
  alpha = 1. The measure is the relative rms within 6 Gamma of eps_d,
  NRG Ljubljana's benchmark. At keep 256, by default: adaptive below
  0.5 and below 0.65 of the fixed one. At keep 1000, in the full
  suite: adaptive below 0.12, fixed 0.80 +- 0.01. The peak height
  within 15%. No test asks that more twists improve the curve: at a
  fixed keep they do not.
- The Kondo peak in a field (one spin, B of 10 to 100 T_K), adaptive
  at nz = 4 against the fixed kernel at nz = 32 with b nz constant, on
  peak position and height. A small default case, the full size in
  `tests/full_suite.txt`.
- The gap edge of a classical spin against the Shiba formula, from the
  BdG levels and their slopes: the bias exp(3 b^2/2) for both kernels
  (1.270 fixed, 1.256 adaptive at b = 0.4, nz = 4).
- A second route at larger size, which is abelian against multiplets
  on one and two baths (target 1e-12 of the peak), the head-tail route
  against the exact one on 3 spins, and a v3 head against a "python"
  head, bounded by their distance to the exact route.
- The fall-back of `wilson=` without `wilson_dz=`, once, and the
  refusals: the hand-over tail, and the curves until phase 2.

## 8. Phases

Builders run on Opus, and a different agent reviews. An agent runs its
own tests only, and runs above a few minutes go to the queue of D22.

0. A single-particle prototype, about 200 lines, no change to
   `nrgspectral`: star levels with exact slopes for the resonant level
   and the BdG classical spin. It fixes the stencil at z = 0, R_MAX,
   the floors and the range of alpha, and checks the claim on the gap
   edge. Fable reviews the width rule on its numbers.
1. `wilson_chain_dz` and the carry on the abelian route, slopes on
   raw poles, the tests against dense ED, the rounding floor. About
   400 lines. Fable reviews signs, centering, the flip and the seed.
2. Binning, `_Lean` at T > 0, the broadening functions, the keywords,
   the certificates, the resonant level and Kondo tests, the documents
   (development.md 4.8j, the guide through `docs-sync`), and gate tests
   on the capability rows "stm.nrg" and "stm.nrg_cluster". About 500
   lines. Opus reviews.
3. Multiplets, two and three baths, the device, the disk store, the
   agreement of the routes. About 300 lines. Opus reviews.
4. TASK: `ritz_slopes` in `task.py`, `zaverage` in xi, the heads, the
   hand-over seed, the keys, the three width rules measured. About 600
   lines. Fable reviews Hellmann-Feynman on Ritz states and the gate.
5. The measurement for the default at production sizes (Lambda = 2,
   nz = 8, keep 2000 and above), an example that plots fixed against
   adaptive, and the ledger entry if the default changes.

## 9. Risks

- The rounding floor of the carried block, which NRG Ljubljana
  carries in the same absolute, centered form. If it is high on free
  moments, slopes are limited to the route on multiplets there.
- Near z = 0+ the chain has a sharp crossover where the new interval
  is absorbed, and d t_n/dz is large there.
- The paper finds spikes of under-broadening below alpha/nz of about
  0.2 to 0.25. The comb certificate and `narrowest` are the guards.
- The kernel has up to the number of filled r bins times more poles.
  Grouping by width with a cutoff of 8 widths is the remedy.

## 10. Picks for the author

The author's picks of 2026-12-19, the recommended option of each: keep
b with the width b r; opt-in, then the default after phase 5 with a
ledger entry; the eigenbasis as computed with `slope_ambiguity`
warned; the gate on the residual for TASK poles; phase 4 on
`zaverage` and both heads.

The first option of each is the one we recommend.

1. The width keyword.
   - Keep b, width b r: one keyword, old calls keep their meaning,
     `curve` needs no nz.
   - alpha, width alpha r ln(Lambda)/nz: the paper's keyword, follows
     nz by itself, but nz and Lambda must reach every `curve`.
2. The default.
   - Opt-in, then default after phase 5 with a ledger entry.
   - Default from phase 2 on: every NRG curve moves at once.
   - Opt-in for good: nothing moves.
3. Degenerate levels.
   - The eigenbasis as computed, `slope_ambiguity` warned: the present
     shells bit for bit.
   - Rotate each degenerate level to diagonalize dH/dz: exact slopes
     for accidental degeneracies, eigenvectors move by a rotation.
   - The mean slope of the level: basis independent, no spread.
4. TASK poles.
   - The gate on the residual: narrow only what is converged.
   - A floor from the residual: smoother, against a measured rule.
   - Pure adaptive: sharpest, shows the Krylov comb.
5. The scope of phase 4.
   - `zaverage` and both heads: the heads hold the pinned lines.
   - `zaverage` only: half the work, the head-tail routes gain little.
   - None: the exact route only.

## 11. Phase 0, measured

We will now see what phase 0 measured, and the width rule it leaves
for phases 1 and 2. The prototype lives in `docs/adaptive_broadening/`:
`prototype.py` computes, `phase0.npz` keeps the numbers, `plot.py`
draws `phase0.png`. Its poles are the one-body levels of an impurity
plus the whole Wilson chain, with no shells and no truncation, and the
slopes are exact by Hellmann-Feynman, d e_k/dx = <k|dh/dx|k>. A second
read (Fable) then ran the same resonant level on our own NRG, with the
slopes from differences of the raw poles at z +- h. Both are below.

The chain at z = 0. `wilson_chain_dz` was checked on both meshes, for
the flat band and for the tilted density 1 + 0.8e + 0.5e^2 on
(-0.7, 1), at n = 30, nint = 50, Lambda = 2, h = 1e-4. The rule of
"dH/dz on the chain" is right on both sides. From above, t_n jumps:
deep in the chain |t_n(0+) - t_n(0)|/t_n(0) = 1.00 for z from 1e-3 to
1e-9, which is t_n(0+) = Lambda t_n(0), the shift by two sites. From
below, the chain at 1 - d with nint - 1 intervals reaches the chain at
z = 0 linearly in d (9e-10 at d = 1e-9). Near 0+ the chain moves on
the scale of z itself, |dt/dx|/t of order 0.3/z, so a forward step
h > z fails its own check (h against h/2 off by 2e3), and h against h/2
degrades as z -> 0 also for a central step (2.5e-2 of t at z = 1/256).
dt_n/dx = -t_n holds to 2e-4 deep in a chain of 30 sites and to 1e-8
only on the last bond. Hellmann-Feynman agrees with the differences of
the levels to 5e-8 in units of r (1e-7 on BdG).

The resonant level (U = 0, eps_d = -0.05, Gamma = 1e-3, zp, alpha = 1).
The measure is ||A - A_exact||/||A_exact|| within 6 Gamma of eps_d,
on the mesh of ratio 1.004 of NRG Ljubljana's benchmark.

| poles | Lambda, nz | fixed | adaptive |
| --- | --- | --- | --- |
| one-body, ideal | 2.5, 4 | 0.799 | 0.060 |
| one-body, ideal | 2, 8 | 0.609 | 0.059 |
| our NRG, keep 64 | 2.5, 4 | 0.84 | 1.0 to 1.1 |
| our NRG, keep 256 | 2.5, 4 | 0.80 | 0.41 |
| our NRG, keep 1000 | 2.5, 4 | 0.80 | 0.078 |
| our NRG, keep 3000 | 2.5, 4 | 0.80 | 0.061 |
| NRG Ljubljana, keep 256 | 2.5, 4 | 0.801 | 0.417 |

So 0.06 is the limit of ideal poles and of a large keep, and the 0.42
of NRG Ljubljana is the cut by keep: at keep 256 the d pole of one
twist is split into several poles 0.6 to 0.8 Gamma off. The width rule
is not the cause, since the rule of NRG Ljubljana (s >= 0.01, cap
8 ln Lambda) gives the same numbers. At a fixed keep more twists hurt:
at Lambda = 2 and keep 1000 adaptive gives 0.335, 0.427 and 0.593 at
nz = 4, 8 and 16, because b r |w| falls below the scatter of the NRG
pole energies. A floor b_k >= 0.015 cures most of it (0.335, 0.249,
0.293). On the slopes, the peak pole has r = 1 - W to 1e-3, W its
weight: its slope is that of its bath part, which follows the mesh. A
forward stencil at z = 0 alone makes the ideal 0.060 into 0.249.

alpha. Phase 0 first read a best alpha of about 1 at every nz. That
was a cancellation. With the twist average converged, the adaptive
peak is 11 to 16% high at b = 0.09 to 0.12 and 16 to 40% low at
b = 0.23 to 0.35, since r = 1 - W ties the width of the peak to its
weight. The error is a function of b once alpha >= 1, and the default
b = 0.15 of `impurity_didv` is not too wide. The comb of the tail,
where r = 1, sets in below alpha of about 0.8 at every nz.

The comb certificate as it stands fires on every pinned line: 0.29,
0.18 and 0.17 at nz = 4, 8 and 16, where the true error is 0.06, 0.11
and 0.02. With the two halves of the twists each broadened at 2b it
reads 0.11, 0.03 and 0.009.

The bins. The cost that phase 0 gave to a floor of one bin is the
position of the bin centre. With the |W|-weighted mean of ln|w| in each
(frequency, r) cell, 200 bins per decade give the curve of 20000.

The gap edge of a classical spin (Lambda = 4, n = 24, Delta = 1e-3,
b = 0.4, the spin of `test_ysr_zaverage.py`). A/A_Shiba at xi =
0.03 Delta is 1.270 fixed and 1.256 adaptive, at nz = 4 and 8 and on
both meshes, against exp(3 b^2/2) = 1.271; at xi = 0.1 and 0.3 Delta
adaptive is a little lower (1.221 against 1.257, 1.144 against 1.178).
The poles near the edge follow the mesh in xi, r = 0.86 to 1.19. So
"What the fixed kernel does" holds: no gain and no loss.

R_MAX. No one-body pole has r above 1.24, and on the NRG of the level
at keep 256 the weight with r > 2 is 1e-6. R_MAX needs poles of an
interacting shell.

The width rule for phases 1 and 2, decided on these numbers. It
replaces the bounds of "The width rule" and the stencil branches of
"dH/dz on the chain".

- Stencil: z = 0 as Z = 1, the backward three-point form from 1 - h
  and 1 - 2h at nint - 1; every other twist central with
  h = min(1e-4, z/100); no forward branch; a raise when z + h >= 1.
  Certificates: h against h/2 in units of max(|t_n|, |dt_n/dx|), and
  dt/dx = -t on the last bond only.
- r = |d_a - d_b|/|w| in x = z ln(Lambda), clipped to [1/64, R_MAX],
  and r = 1 without a slope. R_MAX = 2 to start, measured in phase 1
  (the share of |W| against r on raw poles at U > 0, the curve at cap
  2 against cap 8) and at T > 0 in phase 2.
- b_k = max(b clip(r), min(b, max(B_MIN, omega0/|w_k|))), so all r = 1
  gives the fixed curve exactly. B_MIN = 0.015 is its own constant and
  keyword, and `narrowest` reports when it acts.
- Bins: 200 per decade stays. Each (frequency, r) cell keeps sum W,
  sum |W| and sum |W| ln|w|, and its pole sits at the weighted mean
  (signed weights to be measured in phase 2). The r axis has 32
  geometric bins.
- alpha: no tuned default in phases 1 and 2; the default is phase 5.
  Certificates: the comb with the halves at 2b, `narrowest`, and the
  adaptive curve at keep against keep/2.

## 12. Phase 1, measured

We will now see what phase 1 built and measured. `wilson_chain_dz`
has the stencil of "Phase 0, measured". `iterate(dz=, seed=)` carries
dH/dx through the shells on the abelian route (`_shell_slopes`), and
`spectral_poles(adaptive=True, dz=, seed=)` returns `sens` next to the
raw poles. `impurity_poles`, `chain_poles` and `channel_poles` take
`adaptive=True` and build the derivatives of their chains, or take
`wilson_dz` with `wilson`. The route on multiplets, the bins and the
device are refused or fall back, with a warning.

The carry. In the product basis of a shell dH/dx = BD + deps N +
dt Hop, with BD the kept block of the previous shell on the diagonal
components, while H = diag(h0) + t Hop. With c = dt/t this is
dH/dx = BD + diag(deps N - c h0) + c H, and H U = U diag(E) on the
eigenvectors. So the only product of the size of the block is BD U,
about d^3/2 against the 2d^3 of the dense D U. The start shell gives
the seed deps_0 N_0 of the Wilson site it holds (zero for a fermion
cluster). After every shell the slopes are centered on the ground
state, and at B = 0 the slopes of (Q, 2Sz) and (Q, -2Sz) are averaged
with the energies, on the diagonal of the kept block too.

| check | measured |
| --- | --- |
| slopes against <a\|dH/dx\|a> of dense ED, keep None | below 1e-7 of the largest level trace |
| against the dense levels at z +- 1e-5, traces over clusters | below 1e-7 |
| U = 0, keep None, poles against the one-body slopes, signed | 5.2e-14 of the largest slope (3.3e5 poles) |
| dz = 2 (eps, t): d - 2e, keep 30 and 100, n = 14 and 60 | 3e-14 to 5e-13 of omega |
| decoupled tail at keep 33 and 130 against the short chain | below 1e-10 (resolvent) |
| U = 0, r against the exact r_k, keep 64, 200, 400 (z = 1/2) | 0.052, 0.022, 0.0017 |
| the same at keep 400 (z = 0), at keep 400 and 1000 (z = 1/16) | 0.00056; 0.099 and 0.0021 |
| forward pass with slopes, keep 500, 1000, 2000 | +13%, +12%, +10% |
| R_MAX = 8 against 2, Kondo siam, nz = 4, keep 256 | 2.4e-6 of the peak |

The dense models are an Anderson orbital with U > 0 on a flat band at
z = 1/2, and a Heisenberg dimer Kondo coupled to a chain of the tilted
density at z = 0, where the seed counts; their rows give the bounds of
the tests. At U = 0 every pole of shell m sits near a level e_k of the
one-body matrix of the first m sites, whose slope <k|dh/dx|k> is exact,
so a resonant level gives the reference also under truncation. With a
decoupled tail, and with dz = 2 (eps, t), the truncation cannot move
the slopes, so these checks hold the bookkeeping of the kept block
under truncation, the centering over many shells, the flip average and
the branch of a site with t = 0.

What r is. r is the sensitivity of the exact level, and the carried
slope <a|dH/dx|a> on the NRG state is its estimate. The motion of a
truncated pole is a second estimate, which also follows the kept basis
as it turns with z. A second read measured both against the exact
slopes of a resonant level (Lambda = 2.5, n = 10, Gamma = 0.01 and
1e-3). At keep 64 to 200 both are off, the pole motion more: the
carried slope is closer by 1.5 to 2 times at z = 1/2 and by 3 to 12
times at z = 1/16. From keep 400 the two are alike, and the carried
slopes are within 0.3% at z = 1/2 and z = 0; at z = 1/16, where the
first bonds move fastest (|dt/dx| up to 6 t), only from keep 1000.
Where the two differ the truncated pole itself is misplaced (the
centroid of the d level 19 to 21% off at keep 64 to 200 at z = 1/16),
and no width repairs that. The curve does not see the choice: on the
resonant level at nz = 4 and keep 256 the rms error is 0.801 with the
fixed kernel, 0.408 with the carried r, 0.411 with r of the pole
motion and 0.456 with r of the exact levels. So the adaptive curve at
keep against keep/2 of phase 2 stays the certificate of a run.

The fixed point. At a fixed point every energy of shell m goes as
omega_m, so (d_a - d_g)/(E_a - E_g) = -1 there if the spectrum of the
fixed point does not depend on z. On the levels below 10 omega_m
(Lambda = 4, n = 96, keep 300) the deviation is 2e-7 to 1e-6 on a
resonant level, which holds it. On the Kondo siam it stays at 5e-4 to
5e-3, and on a free moment (a spin with a ferromagnetic Kondo
coupling) at 2e-2, from omega_m = 1e-8 down to 1e-27 D. These are not
rounding: for an impurity without particle-hole symmetry the spectrum
of the fixed point depends on z, and the second read found the same
5.1e-3 on the siam carried and by differences of the levels at
z +- h, at every shell down to 4e-18 (Lambda = 4, n = 60). So there is
no rounding floor, `SLOPE_FLOOR` is 0, and r = 1 below a floor would be
right only to 5e-3 to 1e-2. The flip average of the slopes is needed:
without it the partner slopes of the free moment run away below
omega_m = 1e-11 (19 to 6e4 below 1e-16), the mechanism of "Slopes
through the shells". `slope_ambiguity` is 8e-6 on the free chain,
7e-7 on the siam and 0 on the Kondo run at Lambda = 2.5.

R_MAX. On the raw poles of the Kondo siam of NRG Ljubljana's example
(U = 0.1, eps_d = -0.079, Gamma = 0.0052, Lambda = 2.5, nz = 4,
keep 256, T = 0) the shares of |W| are 0.052 below r = 0.5, 0.931
from 0.5 to 1, 0.017 from 1 to 1.5, and 3.3e-5 above 1.5, of which
3.0e-6 above 4. Single poles reach r = 1.2e3 with no weight. The curves
with the width rule of "Phase 0, measured" at cap 2 and cap 8 differ by
2.4e-6 of the peak. At the first twists of nz = 16, where the chain
moves fastest, the share above r = 2 is 4.3e-4 (z = 1/16) and 1.1e-4
(z = 1/8) at keep 256, and 1.4e-6 and 3.9e-7 at keep 1024. So
R_MAX = 2 stays at T = 0, measured on this siam only; phase 2 measures
it at T > 0.

The hand-over route of `nrgclustermps` (`tail_poles`,
`head_tail_poles`, `cluster_poles`) refuses adaptive, dz and seed
before any solve, since its shell has no seed yet, and `impurity_didv`
and `stm_spectrum` refuse adaptive until their curve reads `sens`.
`wilson_chain_dz` takes the backward form from z - h and z - 2h for a
z within its step of 1, which `channel_twists` reaches on two baths.
Left for later phases: the bins with r, the broadening and the
certificates (phase 2), multiplets and two or three baths on them
(phase 3), the device, and the seed of a hand-over shell (phase 4).
The bounds of the resonant level of "Tests" came from slopes of pole
differences; the curve above (0.408 carried, 0.411 by differences)
says phase 2 will meet them with the carried slopes.

## 13. Phase 2, measured

We will now see what phase 2 built and what it measured. The script is
`docs/adaptive_broadening/phase2.py`, with one log per part.

What was built. `zaverage.broaden_poles` takes one b per pole, and then
`_half_line_density` sums each pole only within `KERNEL_CUT` = 8 of its
widths (`_sparse_half_line_density`), with the entries of the fixed
kernel at the width of that pole, its crossover h included;
`_half_line_kernel` keeps one width. `broaden`, `thermal_didv`, `curve` and `curves` take `sens` and
`b_min`, with the widths of "The width rule for phases 1 and 2"
(`adaptive_widths`). `_Collector(cells=True)` bins in (frequency, r)
cells, 200 bins per decade and 32 geometric bins of r on [1/64, 2],
kept sparse, also in the forward bins of `_Lean` at T > 0.
`impurity_didv`, `stm_spectrum` and `ysr.get_stm_spectrum(submode="NRG", head="exact")`
take `adaptive` and `b_min`, the first two `keep_check`, and report
alpha and the certificates. The route on multiplets falls back to the
abelian one with a warning, the device to the host, and a gapped bath
and the hand-over of a DMRG head refuse it (phases 3 and 4).

| check | measured |
| --- | --- |
| resonant level, raw poles, keep 256: fixed, adaptive | 0.801, 0.408 |
| the same, keep 1000 | 0.799, 0.076 |
| binned cells, keep 256 and 1000: adaptive | 0.410, 0.076 |
| peak over the exact one, keep 256 and 1000: fixed, adaptive | 0.138 and 0.141, 0.780 and 0.994 |
| binned against raw curve, fixed and adaptive (keep 256) | 6.8e-5, 4.8e-3 of the peak |
| cell at the bin centre, the abs mean, the signed mean | 7.7e-2, 4.8e-3, 4.9e-3 of the peak |
| share of |W| with W < 0: resonant level, siam | 2.3e-3, 2.4e-2 to 2.9e-2 |
| fixed routes against master, `np.array_equal` | 33 of 33 arrays equal |
| R_MAX 8 against 2 at T = 1e-4 and 1e-6 (A(w), raw) | 5.0e-5 and 5.8e-7 of the peak |

The rms is within 6 Gamma of eps_d against the continuum, at Lambda =
2.5, nz = 4, alpha = 1, n = 30, the numbers of "Phase 0, measured" and
of the second read. The adaptive peak needs keep: at keep 256 it is 22%
low, at keep 1000 within 1%, so the test of the peak height runs at
keep 1000 in the full suite.

The position of a cell. The weights W = M(M R + R M) of the full
density matrix are not all positive, since R is not diagonal on the kept
states: 0.23% of |W| is negative on the resonant level and 2.4 to 2.9%
on the siam (U = 0.1, T = 0 and 1e-4, raw poles, keep 256), and 97 to
99% of |W| sits in cells that hold both signs, small negative weights
next to large positive ones. The signed and the |W|-weighted means give
the same curve on the resonant level (4.9e-3 and 4.8e-3 of the peak
off the raw poles), but the signed one runs away where weights cancel.
The centre of the frequency bin is 16 times worse than either, since a
cell of narrow poles holds them in a part of its bin. So a cell sits at
the |W|-weighted mean of ln|w|, and its r is the |W|-weighted mean of
ln r, which gives r = 1 exactly when every pole has r = 1.

The Kondo peak in a field. One spin, J = 0.3 on the zp mesh at Lambda =
4, Wilson's T_K = 4.4e-4 from the thermodynamics of the same chain. The
spin-flip peak near B, against nz = 32 with b nz the same:

| keep, B | fixed nz 4: position/B, height | adaptive nz 4 | fixed nz 32 |
| --- | --- | --- | --- |
| 100, 100 T_K | 1.118, 0.485 | 1.010, 0.608 | 1.010, 0.587 |
| 400, 100 T_K | 1.118, 0.486 | 0.969, 0.589 | 1.010, 0.586 |
| 400, 10 T_K | 0.858, 1.396 | 0.858, 1.512 | 0.834, 1.532 |

At keep 100 and B = 10 T_K the reference itself moves (1.045, 1.628),
so the default test takes B = 100 T_K at keep 100, and the full suite
both fields at keep 400.

The cost, on the siam at Lambda = 2.5, n = 30, one twist:

| T, keep | poles, fixed and adaptive | kernel, bins and cells |
| --- | --- | --- |
| 0, 500 / 1000 / 2000 | +48%, +29%, +20% | 0.02 s on 2.6e3 bins, 0.09 to 0.12 s on 2.4e4 to 3.8e4 cells |
| 1e-4, 500 / 1000 / 2000 | +87%, +49%, +30% | 0.5 s on 3.5e3 bins, 2.8 to 3.2 s on 4.9e4 to 7.4e4 cells |

The extra cost of the poles holds the slopes (10 to 13%, "Phase 1,
measured") and the cells. Each frequency bin holds about 10 to 20 cells.
At T > 0 the kernel runs on the grid of the thermal convolution, 64
points per T, where it costs six times the fixed one; it was 20 to 30
times before the cut of each pole to its widths.

The certificates on the cases of the tests:

| case | comb (halves at 2b) | narrowest: width over spacing | keep_change |
| --- | --- | --- | --- |
| resonant level, keep 256, fixed / adaptive | 0.017 (at b) / 0.097 | 3.8, b_min acts | 0.13 / 0.48 |
| resonant level, keep 1000, fixed / adaptive | 0.009 (at b) / 0.095 | 3.8, b_min acts | 0.011 / 0.30 |
| Kondo spin at 100 T_K, keep 100 / 400 | 0.080 / 0.057 | 2.8 / 3.3 | 0.13 / 0.032 |

negative is 0 on all of them, slope_ambiguity below 1e-4, the step check
of the chain derivative below 1e-7 and last_bond below 2e-8. The comb of
the halves at 2b warns on every adaptive case, at 0.06 to 0.10, also at
keep 1000 where the curve is within 0.076 rms of the continuum. It is
not a false alarm in size: the narrow lines of two twists sit at their
own discrete energies, and the rms of the full average is of the same
order. The fixed kernel does not see that error, since it smooths it
away with its bias. Whether COMB_TOL = 0.05 is the right bound for the
adaptive comb is a question for phase 5, with the default. The keep
check moves much more on the adaptive curve than on the fixed one,
since the fixed one is wrong in the same way at both keeps: it is the
certificate that says when the adaptive curve has its keep.

The thermal cut, found by the second read. `thermal_didv` leaves out the
-f' convolution above THERMAL_FAR T = 60 T, where the fixed kernel is
wide; a pinned pole there has the width b_min |w|, 0.9 T at 60 T. On the
resonant level at T = 3e-4 (the peak at 167 T, keep 1000, nz 4) the
adaptive peak was 1.196 of the exact thermal dI/dV, rms 0.159, against
0.995 and 0.065 for the same poles convolved by hand. Now every bias
near a pole with b_k < b and a width below THERMAL_FAR b T is convolved,
and the library gives 0.995 and 0.065 (`phase2_far.log`). The halves of the comb are
broadened at 2b and 2 b_min, so that alpha is the same for a pole at
b_min too, and its warning names more twists at the same b, or a larger
b: a narrow line at a small b keeps the bias r = 1 - W of the width rule,
which no comb sees.

Left for phase 3: multiplets, two and three baths beyond the tests of
phase 1, the device collector and the agreement of the routes.

## 14. Phase 3, measured

We will now see what phase 3 built and what it measured. The script is
`docs/adaptive_broadening/phase3.py`, with one log per part
(`phase3_<part>.log`), and the tests are in
`tests/test_nrg_adaptive_routes.py`.

What was built. The route on multiplets carries dH/dx by multiplet
(`nrgsu2._shell_slopes`). dH/dx is a spin scalar with dQ = 0, so in the
coupled basis of a block (Q, 2S) its old part is the reduced kept block
of the previous shell on the diagonal components, and its site part is
that of H with the derivative coefficients. This is the form
BD + diag(deps N - c h0) + c H of "Phase 1, measured", with no new
coefficient and no flip average, since the members of a multiplet share
one slope. The seed of a spin cluster is the abelian seed read on the
highest-weight member of each multiplet (`nrgsu2._start_slopes`). Every
pole of a pair of multiplets gets one r, raw or in the cells, also for
the discarded pairs at T > 0, and `su2="auto"` takes adaptive with one,
two and three baths. The disk store puts the slopes and the cells of
each shell into its file, and on every store the cells of a shell are
summed at the end of its trim, with the same sums in the same order as
before. For two and three baths nothing changed in the code: the tests
pin what phase 1 had not tested.

| check | measured |
| --- | --- |
| stores lean and disk against full, resolvents of W and W r (one and two baths, T = 0 and 2e-3, raw and binned) | 5.8e-18 to 1.4e-15 |
| three baths at keep None, a dos, a chain of one site, z = 5/6 (the second twist wraps to 0): \|r - r_fd\|, weighted | 3.7e-9 |
| one spin with two Kondo channels, pair step, keep None | 3.8e-10 |
| dz = 2 (eps, t), zero cluster energy, two baths on both steps and three baths, keep 60: \|d - 2e\|/omega | 7.1e-14 to 1.2e-13 |
| a last bath at Gamma = 0 against the run without it, keep None, T = 0 and 0.01 | 2.4e-14 to 4.3e-14 |
| multiplets against abelian, raw, keep 120 to 200, one, two (both steps) and three baths, T = 0 and 2e-3 | 9e-15 to 1.1e-13 |
| the same binned, keep 1000 (one bath) and 800 (two baths, pair) | 3.4e-13 to 3.8e-13, 4.4e-14 to 4.5e-14 |
| two spins with the seed on a tilted band, multiplets against abelian | 1.6e-14 |
| a second bath at Gamma = 0 on multiplets (a site added with t = 0), against abelian | 7.5e-14 |
| dI/dV of impurity_didv, multiplets against abelian, one and two baths (pair), T = 0 and 1e-3 | 1.2e-14 to 5.6e-14 of the peak |
| the same, two and three baths on the interleaved step, T = 0 | 2.7e-14 and 4.6e-15 of the peak |
| fixed and adaptive routes against master 2edb0327, `np.array_equal` | 308 of 308 arrays equal |

The model of the comparisons on multiplets is a cluster of two orbitals
away from particle-hole symmetry. There `slope_ambiguity` is 0 to
1.9e-15 of omega_n at keep 120 to 200, and 1.2e-7 at keep 1000, the same
on both routes, so the abelian slopes inside a degenerate level do not
depend on its basis here. The two routes are compared by resolvents and
curves only, as `kondo.md` asks for the route on multiplets.

The cost on multiplets, against the abelian route, with and without
adaptive (one twist, one core, D22):

| model, keep, T | abelian, adaptive | multiplets, adaptive | multiplets faster by |
| --- | --- | --- | --- |
| siam, 500, 0 / 1e-4 | 0.56, 0.83 s / 0.67, 1.24 s | 0.24, 0.43 s / 0.31, 0.74 s | 1.9 / 1.7 |
| siam, 1000, 0 / 1e-4 | 1.96, 2.55 s / 2.39, 3.66 s | 0.64, 0.98 s / 0.82, 1.62 s | 2.6 / 2.3 |
| siam, 2000, 0 / 1e-4 | 8.65, 10.50 s / 10.29, 13.64 s | 2.12, 2.83 s / 2.61, 4.01 s | 3.7 / 3.4 |
| two orbitals, two baths, 500, 0 / 1e-4 | 5.29, 6.29 s / 7.80, 10.40 s | 1.58, 1.96 s / 2.35, 3.61 s | 3.2 / 2.9 |
| two orbitals, two baths, 1000, 0 / 1e-4 | 29.3, 33.3 s / 42.5, 49.9 s | 6.47, 7.42 s / 9.51, 12.45 s | 4.5 / 4.0 |

The siam is that of the cost table of "Phase 2, measured" (U = 0.1,
eps_d = -0.079, Gamma = 0.0052, Lambda = 2.5, n = 30), the two-bath
cluster that of the tests on the pair step with n = 16. So adaptive
keeps the gain of the multiplets, 1.7 to 4.5 times. In absolute terms
adaptive costs less on multiplets, 0.43 s against 0.57 s on the siam at
keep 500 and T = 1e-4, and 1.40 s against 3.35 s at keep 2000. In
relative terms it costs more there, +15 to +139% against +14 to +85%,
since the run without adaptive is 2 to 4 times shorter on multiplets.

Memory of the disk store (siam, keep 1000, T = 1e-4). Before, the cells
of the discarded pairs of every shell waited, unsummed, for the Lehmann
sum: 77 MB at their peak, and a peak memory of 381 MB on the lean store
and 299 MB on disk, against 202 MB and 117 MB without adaptive. Summed
at the end of each trim they hold 11 MB on the lean store and nothing on
disk, and the peaks are 315 MB and 249 MB (`phase3_memory.log`). What
is left above the fixed route is the Lehmann sum, whose index of a block
pair holds three numbers per pole instead of one.

The device. The slopes stay on the host: with adaptive, `device=` runs
the host route with a warning, as in phase 2. No PyTorch is installed on
D22 or on the machine of this phase, so no device code with cells could
be run, also not on `"torch:cpu"`, and we did not commit device code that
never ran. The build, when a card with PyTorch is at hand, is in two
parts. The forward pass can stay on the device with the slopes on the
host, since the eigh of the device returns the eigenvectors on the host
too; this is a small change to `iterate`, `_Lean.trim` and `_lean_poles`
(the cells binned on the host). A device collector with cells needs the
sparse sums of `_Cells` on the device (torch.unique and four index_add
per flush), which is a second collector beside `_DeviceCollector`.

Left for phase 4: TASK (`ritz_slopes`, the gate on the residual),
`zaverage` in xi, the heads of `nrgmps` and `nrgclustermps` with the seed
of a hand-over shell (the block of the derivative MPO of the head) and
the flag in `_tip_task_key`, and the three width rules measured. Also
open: a gapped bath on Route A (the sensitivity in xi) and on Route B,
where the pairing term of a step breaks the form c H and its derivative
has to be subtracted, and the device route above.

## 15. Phase 4, measured

We will now see what phase 4 built and what it measured. The script is
`docs/adaptive_broadening/phase4.py`. Its logs are `phase4_task.log` and
`phase4_head.log`, one line per twist and nkry, `phase4_table.log`,
the tables below, and `phase4_stop.log`, the Krylov stop. The poles it
saves (50 MB) stay out of git.

What was built. The slope of a Ritz pole is
<alpha|dH/dx|alpha> - <GS|dH/dx|GS> (`task.ritz_slopes`): the Ritz
vectors are formed from the Krylov store, dH/dx is applied to them in
stacks, and the diagonal is read off. dH/dx is the MPO of the
derivatives of one `wilson_chain_dz` of the whole chain, which TASK, the
block of the hand-over and the tail share (`nrgmps.chain_dz`,
`chain_derivative`), summed over the baths of a chain of several
(`nrgmps.bath_derivative`). Every pole also gets its Ritz residual, from
`block_krylov` on the heads and from the last Lanczos step on TASK
alone. TASK alone (`zaverage.stm_poles(slopes=True)`,
`zaverage_stm_spectrum(adaptive=True)`) reads r in xi above a gap, and a
pole whose xi^2 is below the error of its energy, the larger of its
rounding and its Ritz residual, takes r = 1. The hand-over shell of both
heads gets the block matrix of dH/dx as its seed (`handover_shell(dH=)`),
so the tail carries its slopes from its first shell. A TASK pole takes
its r through the gate: when its Ritz residual is below
`zaverage.GATE_WIDTHS` = 5 of its adaptive widths, and the fixed width b
otherwise. The gate is applied where the poles are broadened, so a result
keeps the raw r and the residual of each pole, and no TASK pole at or
above the largest hopping of the Wilson chain is narrowed (the edge,
below). The Krylov stop of an adaptive call reads the change of the
adaptive curve of the result, with its omega0 (`_TaskStop`).
`window_sens` is the |W|-weighted geometric mean of r of the tail and of
the TASK poles in the window of the join. Without adaptive every route
is that of before bit for bit, and so are the key and the pending object
of a deferred TASK. `docs/development.md` 4.8j has the details.

| check | measured |
| --- | --- |
| `ritz_slopes` with dH/dx = H, block Krylov and Lanczos, not exhausted | 2.5e-15 and 1.4e-15 of the largest Ritz energy |
| TASK slopes against the BdG slopes at J = 0, 6 sites, exhausted | 8.7e-9, slopes up to 0.31, residuals up to 6e-7 |
| TASK slopes against dense ED at saturation, a Kondo spin and 3 sites | below 1e-8 of the largest W s, the bound of the test |
| TASK slopes against dense ED at the full bond dimension, a Kondo spin in a field, 4 and 5 sites | below 1e-8 of the largest W s; r of the Zeeman pole 0.274 |
| the same at maxm 28, 24, 20 and 16 of 32 (5 sites), Krylov space exhausted | r of the Zeeman pole 0.281, 0.332, 0.366, 0.455 |
| r in xi against the normal level, 24 and 30 sites, Delta = 1e-3 | 8.8e-7 and 5.4e-7; on 30 sites six levels unresolved, at r = 1, their normal levels at 1 within 3e-9 |
| r in xi of TASK at J = 0, 16 sites, Delta = 1e-3, maxm 64 | below 0.05 of the normal levels with the residual in the guard; 0.779 and 1.133 for 1 without it |
| dH/dx of two baths against (H(z+h) - H(z-h))/(2h ln Lambda) | below 1e-6 of its largest coefficient; with the first bath alone the W-mean r of TASK was 0.339 for 0.454 |
| seed of a complete hand-over against the exact route, 1 and 2 spins | 1.6e-12 and 2.1e-14 of the resolvent of W r |
| seed of a whole-block cluster hand-over against the exact route | 4.3e-14 at T = 0, 6.3e-12 at T = 0.03 |
| head and tail against the exact route, 3 spins, one twist, b = 0.4, largest over all energies | adaptive 0.018 to 0.020, fixed 0.008 of the peak, over six solves on v3 and "python" |
| v3 against "python" on that head, adaptive (gate at one width) and fixed | 3.9e-3 and 8e-4 |
| without adaptive, `np.array_equal` against master | 4348 of 4348 arrays |

The width rules were measured on two cases with a reference, at b = 0.4
and nz = 4 and 8, all on v3.

- TASK alone: a Kondo spin in a field (J = 0.3, B = 0.05, zp mesh,
  Lambda = 4, 16 Wilson sites, maxm 64). The Zeeman step at B is a
  pinned line. TASK is `zaverage.stm_poles` at nkry 20 to 300 (20 to 60
  from the review of this phase), and the curves are read above 30 times
  the last hopping.
- The head: three spins on a metal (Js = 0.1, rho JK = 0.15 on the zp
  mesh, the metal under the end spin, a head of 10 Wilson sites at maxm
  96, m = 4, keep 800). The steps of the spins sit near Js, in or next to
  the window of the join (w_join is 0.034 to 0.12 over the twists).

The reference is the continuum: the exact NRG route with the fixed
kernel at nz = 32 and b = 0.05, the b nz of nz = 4. The error is the
largest difference over the peak of the continuum, read in the window
of the pinned lines, where TASK acts: 0.03 < |w| < 0.1 on TASK alone and
0.03 < |w| < 0.4 on the head. The maximum over all energies sits
elsewhere (on the head at |w| = 4e-5 to 8e-5, in the tail), so it cannot
rank the rules; a first version of this section read it and found the
rules equal on the head. The exact route with adaptive broadening at the
same nz is the scale of what can be reached. "gate" is the gate at five
widths, the rule of the library (with the edge of the Krylov stop
paragraph below it gives the same numbers to four digits, the columns
gate and gate5 of `phase4_table.log`), "gate1" the gate at one width.

TASK alone, nz = 4, window 0.03 < |w| < 0.1. The exact route with
adaptive broadening is 0.053 off.

| nkry | fixed | gate | gate1 | floor | pure |
| --- | --- | --- | --- | --- | --- |
| 20 | 0.186 | 0.146 | 0.186 | 0.186 | 0.207 |
| 40 | 0.207 | 0.107 | 0.209 | 0.226 | 0.260 |
| 60 | 0.210 | 0.098 | 0.237 | 0.224 | 0.098 |
| 100 | 0.211 | 0.043 | 0.210 | 0.225 | 0.043 |
| 300 | 0.211 | 0.045 | 0.043 | 0.046 | 0.045 |

The head, window 0.03 < |w| < 0.4.

| nkry, nz | fixed | gate | gate1 | floor | pure | exact route adaptive |
| --- | --- | --- | --- | --- | --- | --- |
| 60, 4 | 0.022 | 0.013 | 0.020 | 0.017 | 0.013 | 0.006 |
| 60, 8 | 0.022 | 0.018 | 0.022 | 0.021 | 0.018 | 0.004 |
| 120, 4 | 0.022 | 0.009 | 0.024 | 0.019 | 0.009 | 0.006 |
| 120, 8 | 0.022 | 0.015 | 0.025 | 0.019 | 0.015 | 0.004 |

What the tables say. The gate at one width is the fixed curve or worse
until the Krylov space is far larger than the curve needs (nkry 300 on
TASK alone). The residual of a Ritz vector is its energy spread, which
scales with the band and not with the pole, so at nkry 100 the poles of
the Zeeman step had a residual 2.3 to 2.6 times their width while their
r was already right: between 0.045 and 0.06 the |W|-weighted geometric
mean of r is 0.607 on the TASK poles at nkry 100 (0.556 at nkry 300)
and 0.617 on the poles of the exact route. The floor from the residual
widens those lines and does no better. The pure rule is right once the
Krylov space resolves the step (0.043 at nkry 100) and wrong before it
(0.260 at nkry 40, where poles that stand for groups of levels get the r
of one of them). The gate at five widths takes the best of both: below
the fixed curve at every nkry, equal to the pure rule from nkry 60 on,
and 0.043 to 0.045 at nkry 100 and 300, as close to the continuum as the
exact route (0.053). On the head it equals the pure rule and halves the
error of the fixed kernel at nz 4 (0.022 to 0.009 at nkry 120). Over all
twists of both cases, the pinned weight (r < 0.9) whose residual is
below one, two, three and five widths is 0.75 to 0.99, 0.96 to 1.00,
0.99 to 1.00 and 1.00; the largest ratio of a pole above 1e-3 of the
largest weight is 2.2 to 3.7. So the gate is at five widths
(`GATE_WIDTHS`, decided on the review of this phase): a gate, the
author's pick, with a bound that the residual of a converged pole
meets.

What is left on the head: in its window the adaptive curve is 0.009 to
0.018 off the continuum, where the exact route is 0.004 to 0.006. Part
of it is the slope of a truncated head: a Ritz vector is not an
eigenstate of H, and the part of H|y> outside the tangent space enters
its slope at zero Krylov residual (the Kondo spin of 5 Wilson sites
above: r of the Zeeman pole 0.274 at the full bond dimension, 0.455 at
half of it). No gate on the Krylov residual sees it. The mean r of the
TASK poles between 0.09 and 0.12 is 0.50 and 0.53 at nkry 60 and 120,
against 0.54 on the exact route.

The Krylov stop. The stop read the fixed curve at b, whose lines have
the width b where the adaptive curve has b r, so on the head the fixed
curve moved by 1.3e-4 between checks where the adaptive curve moved by
2e-3 to 1.8e-2, and on the cluster route that stop ends the run. Now an
adaptive call reads the change of the adaptive curve, with the slopes of
the poles of each check, from the first check at which the fixed curve
passes on (the slopes cost one application of dH/dx per Ritz vector at
each such check). The log is `phase4_stop.log`.

- Three cluster heads with no join (a dimer on 5 and 7 Wilson sites, a
  trimer on 6, one spin, b = 0.4), first read with the omega0 of the
  poles and no edge: the fixed stop ended at 30, 45 and 25 blocks with
  the adaptive curve 0.49, 0.028 and 0.23 of its peak off that of 80
  blocks, and the adaptive stop ran to its cap of 60 on all three
  (0.03 to 0.49 between checks). With the edge and the omega0 of the
  result (the last hopping here), the adaptive stop ends at 35, 45 and
  35 blocks, below 5e-5, 2e-4 and below 5e-5 off 80 blocks, and the
  poles of the fixed stop are below 5e-5, 2e-4 and 7e-4 off.
- The dimer of the tests through `cluster_poles`, with its join
  (w_join 0.287, D = 0.5): the stop fired at 35 and 30 blocks, its
  curve 1e-4 off that of 80 blocks below |w| = 0.25 and 0.11 off at
  the band edge, where 80 and 120 blocks differed by 0.10. That 0.11 was
  read with the omega0 of the stop in play, see the next item.

The design that followed (a Fable designer, scripts and logs in the
scratch folder `edge_design` of 2026-12-20, its patched tree on D22)
found two things. First, the stop read another curve than the result:
`adaptive_change` took omega0 from the smallest TASK pole with a share,
about 0.15 on the test dimer, while the result takes the scale of the
last shell of the tail, 2.8e-3 to 4.7e-3. omega0 floors every width, so
the stop saw widths of 0.30 at |w| = 0.5 where the result has 0.015 to
0.1, and it accepted a curve it never drew. With the omega0 of the
result and the gate alone the stop never fires: the curve still moves by
0.15 to 0.20 above the largest hopping hmax. Second, the lines there are
groups of levels the Krylov space has not resolved, whose signed slopes
cancel: a Ritz pole at -0.842 has r = 0.036 where its two members have
0.125 and 0.150, so it is drawn 2 to 3 times too tall. Their residual,
1.5 to 3.6 widths, overlaps that of the right Zeeman poles, 2.3 to 3.5,
so no bound of the residual gate separates them.

The rule. After the gate, no pole at or above
`zaverage.EDGE_HOPPINGS` = 1 times hmax is narrowed
(`task_sensitivity(edge=)`), hmax the largest hopping of the Wilson
chain of the head (of the whole chain on TASK alone); the result carries
it as `task_edge`. The stop broadens with the omega0 of the result,
never one read from the poles: T/4 at T > 0, and at T = 0 the scale of
the last shell of the tail with a join, the last hopping with none
(`_TaskStop(omega0=)`, `tip_task_poles(omega0=)`); omega0 joins the key
of a TASK result. `krylov["edge"]` and `krylov["edge_share"]`, the
weight share of the poles above the edge with r < 1, are information
with no warning. Measured with it, on the design:

- The windows of the tables above sit below the edge (hmax is 0.63 on
  the head of three spins), so they keep what the gate at five widths
  gained: with the edge every number of the two tables is the same to
  four digits (the columns gate and gate5 of `phase4_table.log`). The
  design read 0.114, 0.104, 0.044, 0.046 on the Zeeman step at nkry 40,
  60, 100, 200 and 0.0072 to 0.0130 on the head, on its own runs.
- The test dimer through `cluster_poles` at nkry 90: all four twists
  stop at 35 to 50 blocks and end 1.2e-5 to 8.1e-5 off 120 blocks at
  every energy, where before two ended converged at 0.18 and 0.11 off
  and two ran to the cap. Other dimers (seeds 1 to 3, D = 1,
  Lambda = 3, Gamma = 0.2) stop at 35 to 70 blocks, at most 4.5e-5 off.
- The margin: 0.7 to 1.0 hmax give the same windows, though at 0.7 the
  dimer at Lambda = 3 and z = 0.75 ended 4.4e-3 off 120 blocks with
  converged True, above `TASK_TOL`; 1.4 hmax already fails (8e-3 off on
  the dimer at D = 1).
- With no join, the dimer head stops at 35 and 45 blocks, 8.9e-7 off
  120 blocks; the 0.49 of the first item was the omega0 of the poles and
  the lines above the edge.

Open for the author: the residual condition of the stop
(`TASK_RESIDUAL`) fails in 3 of 10 such dimer runs whose curve is within
4e-5, because the adaptive stop now ends later, so those runs report
converged False and warn naming nkry. It stays as it is, a run that is
not certified is warned (the coordinator's decision of 2026-12-20).
- Three spins on a metal (spin route, the head of 7 Wilson sites at
  maxm 64, m = 3, keep 200), where the certificate only observes: the
  adaptive change at the last check is 4.3e-2 at nkry 60 and 2.5e-2 at
  120 with the edge (4.9e-2 and 2.6e-2 before it), so an adaptive call
  reports converged False and warns naming nkry, where the fixed curve
  moved by 2e-6 and 6e-8; the design found the same on a head of 10
  Wilson sites at maxm 96 (6.2e-2 at nkry 60, 3.2e-2 at 90). The
  observer forms slopes at the last two checks only (`slopes_from`);
  with slopes at every check the call took 68.5 s at nkry 120, now
  26.7 s against 14.4 s fixed (15.3 s against 9.0 s at nkry 60). The
  dimer through `cluster_poles` at nkry 60 takes 3.2 s adaptive (45 and
  35 blocks) against 2.3 s fixed (25 and 25).

`window_sens` on the eight twists of the head: 0.85 to 0.99 for the
tail and 0.63 to 0.87 for TASK. The window holds the pinned steps near
Js, mostly on the side of TASK, so the two numbers differ while the
curves agree. It carries no bound yet.

The cost of the slopes, against the Krylov stage of the same run (the
tangent space, the Krylov space and the Ritz pairs), summed over the
twists:

| case | Krylov stage | slopes | share |
| --- | --- | --- | --- |
| TASK alone, nkry 100, 4 twists | 148 s | 63 s | 43% |
| TASK alone, nkry 300 | 550 s | 195 s | 36% |
| head, nkry 60, 8 twists | 142 s | 110 s | 77% |
| head, nkry 120 | 349 s | 223 s | 64% |

The slopes are one application of dH/dx per Ritz vector with weight, 244
vectors at nkry 60 and 455 to 480 at nkry 120 on the head, and the MPO
of dH/dx is used uncompressed. On the head one call of `head_tail_poles`
took 33 to 39 s at nkry 60 and 72 to 81 s at nkry 120, the slopes about
40% of it. These were measured before the stop read the adaptive curve;
the certificate now forms the slopes twice more (at its last two
checks), and on the cluster route at every check after the fixed curve
passes, so these shares are lower bounds.

At the gap edge adaptive broadening gives nothing on TASK alone (phase
0: 1.270 fixed and 1.256 adaptive), since every pole there follows the
mesh in xi; `zaverage_stm_spectrum` says so in its docstring.

Left for phase 5, besides its own items: the false alarms of
`TASK_RESIDUAL` under the adaptive stop (above); the bound of the gate
and the cost of the adaptive stop at production sizes; the head case at the size of
`docs/new_methods/kondo_nrg_mps/README.md` (12 Wilson sites, maxm 160,
keep 1600, nkry 90 and 150; about 45 minutes per twist, so a Triton
array of eight twists); the slopes of a truncated head, which no
residual sees; the default at production sizes with TASK at nkry 300 or
more on the head; the derivative arrays of `julia_live`
(`session_poles(terms_d=)`), built but never run; a compressed dH/dx for
the cost; and a bound for `window_sens`.

## 16. Phase 5, measured

We will now see the measurement that decides the default, and the
decision. The script is `docs/adaptive_broadening/phase5.py`, the run at
keep 1000 on D22 is `phase5_small.log`, and the production sizes ran on
Triton (`docs/adaptive_broadening/triton/`, job 22410059, 122 cases,
`phase5_full.log`). Each model is a call of the public function at its
own defaults, fixed and adaptive at the default b and at alpha = 1,
1.44 and 2, both at twice the default nz, and the fixed kernel at
nz = 32 and 64 with b nz the same as the reference where no exact curve
exists. The models: the resonant level (U = 0, Gamma = 1e-3) at
eps_d = -50, -10 and -3 Gamma and at the Fermi level, and at -50 Gamma at
T = Gamma/2, all against the continuum; an Anderson orbital (U = 0.1,
U/Gamma = 16) at B = 0 and in a field of 10 and 100 T_K; the orbital
with an exchange Js = 30 T_K to a second spin; and for `stm_spectrum` a
Kondo spin in a field of 10 and 100 T_K and two spins with Js = 30 T_K.

The rms in the window of the feature, at the default b, fixed then
adaptive. `impurity_didv` is at Lambda = 2, nz = 8, b = 0.15; the
reference is exact for the levels and fixed at nz = 64 for the others.

| model | keep 2000 | keep 4000 |
| --- | --- | --- |
| level at -50 Gamma (peak, exact 1) | 0.73 → 0.22 (0.20 → 0.74) | 0.73 → 0.088 (0.20 → 0.96) |
| level at -10 Gamma | 0.29 → 0.14 | 0.29 → 0.039 |
| level at -3 Gamma | 0.067 → 0.059 | 0.065 → 0.032 |
| level at the Fermi level | 0.017 → 0.014 | 0.022 → 0.016 |
| level at -50 Gamma, T = Gamma/2 | 0.65 → 0.15 | 0.65 → 0.076 |
| Kondo peak, B = 0 | 0.036 → 0.037 | 0.047 → 0.049 |
| Zeeman 10 T_K | 0.029 → 0.026 | 0.026 → 0.024 |
| Zeeman 100 T_K (peak at B x, reference 0.90, 0.95) | 0.068 → 0.046 (0.99 → 0.93) | 0.085 → 0.066 (1.00 → 0.96) |
| orbital and spin, step at Js | 0.094 → 0.059 | 0.100 → 0.063 |

`stm_spectrum` at its defaults (Lambda = 4, nz = 4, b = 0.6), at keep
2000 there, and at Lambda = 2, nz = 8, b = 0.15:

| model | keep 400 | keep 2000 | Lambda 2, keep 2000 |
| --- | --- | --- | --- |
| Zeeman 10 T_K | 0.080 → 0.041 | 0.081 → 0.053 | 0.024 → 0.024 |
| Zeeman 100 T_K (peak at B x, reference 1.01) | 0.160 → 0.061 (1.14 → 1.01) | 0.161 → 0.062 | 0.053 → 0.039 |
| two spins, step at Js | 0.279 → 0.166 | 0.279 → 0.165 | 0.073 → 0.046 |

The reference. Fixed at nz = 32 and 64 differ by 0.010 to 0.034 rms on
every model but the level at -50 Gamma, which is their error bar. On
that level they differ by 0.15 to 0.24, and nz = 64 is 0.37 (keep 2000)
and 0.21 (keep 4000) off the exact curve, worse than adaptive at nz = 8:
at b = 0.019 the fixed kernel is still 2 Gamma wide there. So a fixed
reference at high nz is biased on every pinned line, toward the fixed
curve, and "closer to the reference" understates the gain in a field.

Where both kernels are valid they agree within the keep error: the
Kondo peak at B = 0 (keep_change 0.03; pi Gamma A(T_K/100)/2 = 0.989 and
0.990 against 0.988, and 0.997 and 1.000 against 0.997), the level at
the Fermi level and the Zeeman peaks at 10 T_K. Elsewhere adaptive is
closer, beyond the keep error on the pinned lines: on the level at
-50 Gamma the gap is 0.5 to 0.64 against a keep_change of 0.25 to 0.30,
and on `stm_spectrum` at its defaults 0.04 to 0.11 against 0.003 to
0.07. The gain grows with keep, since the adaptive curve converges with
keep and the fixed one is converged to the wrong curve (keep_change of
fixed 0.01 to 0.04 on the level at -50 Gamma). The Hubbard bands of the
Kondo orbital are closer too (0.112 → 0.085 at keep 2000).

The comb. The adaptive comb certificate is about the true change of the
curve with nz: it is 0.6 to 2.1 times the largest change between nz and
2 nz on the fifteen cases with both runs (for the fixed kernel it is 1.1
to 6 times). So it is no overestimate, and a looser bound would let a
real comb through. At the default keep it is above COMB_TOL = 0.05 on
the level at -50 Gamma (0.107, the curve moves by 0.094 with nz), at
T = Gamma/2 (0.079), and for `stm_spectrum` at nz = 4 on the Zeeman peak
at 100 T_K (0.078) and on the two spins (0.057). At twice the nz it is
0.027, 0.020, 0.033 and 0.031, and every other model stays below 0.035.
Doubling nz does not change the accuracy (0.224 → 0.222, 0.149 → 0.133,
0.061 → 0.058, 0.166 → 0.161): more twists do not hurt at a fixed keep
since B_MIN. At keep 4000 the comb of the levels falls below 0.05 at
nz = 8, but the Zeeman peak of `stm_spectrum` at keep 2000 stays at
0.060 at nz = 8.

The cost. A default call at keep 2000 takes 1.3 to 1.7 times the fixed
one at T = 0 and 1.4 to 2 times its peak memory (65 s and 0.80 GB against
47 s and 0.48 GB on the Kondo orbital, 176 s and 1.39 GB against 122 s
and 0.97 GB on the orbital in a field, abelian), and about twice that at
twice the nz. At T > 0 the kernel on the grid of the thermal convolution
dominates: 231 s against 44 s at nz = 8, 469 s at nz = 16 (with the cut
at 9 T; the floor of 36 T adds 1.6 to 2.2 times to the kernel). At
keep 4000 the abelian orbital in a field took 1244 s and 4.1 GB.

The decision, by the plan's rule and the standing decisions of the
coordinator:

- Adaptive broadening is the default of `impurity_didv`,
  `shared_bath_didv`, `stm_spectrum` and `ysr.get_stm_spectrum(submode=
  "NRG")` on the exact head, as `adaptive="auto"` (`adaptive_route`); on
  the DMRG head "auto" takes the fixed kernel, as `cluster_didv` does,
  until the head is measured at production sizes. It is
  taken for every nz >= 2 where the route carries the slopes. One twist,
  a gapped bath (gap, bound) and the pairing of Route B (delta) keep the
  fixed kernel with no warning, since adaptive broadening is not defined
  there; shells, device and a chain given by hand without its derivative
  keep it with one warning naming `adaptive`. An odd nz runs adaptive,
  with no comb and a warning asking for an even nz. `info["adaptive"]`
  says which ran, on the two nrgspectral functions. The ysr route keeps
  its default nz = 1, so its default call does not move.
  `nrgclustermps.cluster_didv` keeps `adaptive=False`.
- After the review of the two commits: an odd nz first took the fixed
  kernel silently, and the level at -50 Gamma had a peak of 0.20 of the
  exact one at nz = 3, 5 and 7 against 0.92 to 1.07 with adaptive, a jump
  by 5 between nz = 4 and 5 in a scan of nz; now it runs adaptive. The
  comb at 2b at T > 0 was 44% of a default call, since it convolved every
  twist with the tip a second time; it is now taken without the tip,
  which bounds the comb of dI/dV, and the default call at T = Gamma/2
  takes 169.6 s against 292.6 s (31.1 s with the old fixed default).
- The default nz doubles: 16 for `impurity_didv` and
  `shared_bath_didv`, 8 for `stm_spectrum`. That is what the comb asks at
  the default keep, at twice the cost, and COMB_TOL stays 0.05 with
  adaptive.
- b stays the width of a pole that follows the mesh, 0.15 and 0.6, so
  alpha is 3.46 at the new nz. A smaller b sharpens the Zeeman peak of
  `stm_spectrum` (0.023 at alpha 1 against 0.052 at 1.73, keep 400) but
  widens the comb and the error of the levels, and the fixed curves of
  a call with adaptive=False keep their meaning.
- `narrowest` reads the poles narrowed below b/2 only (NARROW_PINNED),
  and at T > 0 a width of at least the full width of -f', 3.53 T
  (TIP_FWHM). Before, it warned on every default call on a grid of 60
  points over 8 decades or 201 points on a line, also with no pinned line
  (the Kondo peak, the level at the Fermi level), since it counted poles
  of the fixed width below the spacing. Now it warns where a narrowed
  line falls between two points of es.

Left open. `slope_ambiguity` warns at keep 4000 on the level at
-10 Gamma (3.2 omega_n, a free-fermion degeneracy), where the curve is
the best of the table (0.039); the eigenbasis as computed is the
author's pick 3, so it stays. The cost at T > 0 is 5 to 10 times the
fixed call, in the kernel on the thermal grid. The comb of the Zeeman
peak of `stm_spectrum` at keep 2000 is 0.060 at nz = 8. At small keep
the default is not better than the fixed kernel: on a level at
-10 Gamma with keep 100 to 400 and nz = 2 and 4, the rms is 0.12 to 0.36
adaptive against 0.12 to 0.32 fixed, both far from converged, since the
gain of adaptive grows as the truncation error falls. Phase 5 ran no
DMRG head. On the Anderson level of the guide (`ysr.anderson_spin_chain`,
12 Wilson sites, maxm 160, nz = 2) the default call now takes 733 s
against 385 s with the fixed kernel, gives pi Gamma A(0) = 1.001 against
1.000, and its TASK stop does not pass at nkry = 90 on either twist (the
curve changes by 0.015 and 0.048 at the last check); the fixed call
warns there too (0.021 and 0.008).

On a log grid of 60 points from 1e-8 to the band edge, a default call
warns `narrowest` on a line near the band edge: `stm_spectrum` (one spin
at rho J = 0.2, B = 0) at w = -0.71 (width 0.092, spacing 0.22) and
`impurity_didv` (the Kondo orbital) at 0.47 (width 0.033, spacing 0.13).
Those lines are narrowed with reason: in [0.3, 1] the adaptive curve of
`stm_spectrum` is 0.020 rms of the peak off the fixed curve at nz = 64,
and the fixed one at nz = 8 is 0.038 off. So the warning stays, since es
misses a line there. `examples/kondo/kondo_resonance_nrg` now ends its
grid at 0.1, 30 T_K, the scale of the resonance it shows.

The cut of the thermal convolution changed during this phase. Above
THERMAL_FAR T, `thermal_didv` now convolves only the poles that adaptive
broadening narrows below max(THERMAL_FAR b, NARROW_FLOOR) T, with
NARROW_FLOOR = 36, and reads the other poles as they are, like the fixed
kernel. Before, it convolved every pole on a grid that spans most of the
band, 30 times the cost of the fixed curve at T > 0. A first version cut
at THERMAL_FAR b T alone, 9 T at b = 0.15, where a pole read without the
tip is about 4% high at its own peak; the second read found 2.6e-2 of
the peak on one twist and a step at 60 T. The floor keeps that error
below 2.5e-3 of the peak of the pole. The Triton run started with the
cut at 9 T, so its T > 0 cases are off by about 1e-2 of the peak on one
twist at most, far below the differences between the kernels that it
decides.

After phase 5 the kernel sums with a numba loop, with the same numbers
to the bit on d22 (`.claude/rules/kondo.md`, "The kernel of one width per
pole on numba"). A default call at T = Gamma/2 on the resonant level went
from 178 s to 122 s on one core there, and the Kondo orbital at T = 0
from 104 s to 93 s. The fixed calls were not timed again, so the ratio
of 5 to 10 at T > 0 above is the one before the loop.

## 17. What was read

The NRG Ljubljana sources and the dmrgpy functions named above were
read. Only searched: `matrix-chain.cc`, `capabilities.py`, and
`nrgclustermps.py` beyond its TASK key. Not read: `broaden.cc`,
`broadening_core.hpp`, the lean code and `_poles` of `nrgsu2`,
`block_krylov`. The paper came through a fetch agent: the main text
verbatim, appendix B and the end of appendix A as a summary. Its eq.
17a came back with a prefactor that has no unit area, so the kernel
here is that of `adaptive.hpp`.
