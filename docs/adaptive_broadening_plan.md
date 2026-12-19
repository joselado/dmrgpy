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
resolved by the grid of `thermal_didv` (T/64) and adds at most 0.5% to
the thermal width. Above THERMAL_FAR T the curve is A_b itself and
shows the narrow lines. A(w) at T > 0 without the tip stays as it is.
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
  state, so the derivative of a Ritz value has an extra term bounded
  by its residual: the slope is good only for a converged pole.
- The fixed kernel hides two combs on TASK: the mesh, and the Krylov
  space, whose unconverged Ritz poles each stand for a group of levels
  (the gap edge in `zaverage.py`). The slope knows only the first.

So the rule we propose is a gate, not a smoothing: a Ritz pole whose
residual is below its adaptive width b r |w| takes that width, and
every other pole keeps b. `kondo.md` forbids smoothing the T = 0 steps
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

Every reference is computed in the test. All bounds are targets.

- Slopes against dense ED on two models (an Anderson orbital with
  U > 0, a Heisenberg cluster with a Kondo coupling), short chains
  with keep=None: d_a equals <a|dH/dz|a> of the dense matrices and the
  central difference of the dense eigenvalues at z +- h, as traces
  over degenerate levels (target 1e-7). With a decoupled tail the
  truncated run gives the slopes of the short chain.
- `sens` summed away gives the old poles to rounding, all r = 1 gives
  the fixed curve, and the sum rule holds at small keep.
- The resonant level, U = 0, eps_d = -0.05, Gamma = 1e-3 in units of
  D, against the continuum spectrum per spin,

      A(w) = (Gamma/pi) / ((w - eps_d - (Gamma/pi) ln|(D+w)/(D-w)|)^2
             + Gamma^2),      |w| < D,

  from the hybridization function of the flat band (not the Green
  function of the discrete chain, a comb). The relative rms within
  6 Gamma of the peak is NRG Ljubljana's benchmark (0.80 fixed, 0.42
  adaptive at Lambda = 2.5, nz = 4). The target is about half the
  error of the fixed kernel at equal nz, to be measured.
- The Kondo peak in a field (one spin, B of 10 to 100 T_K), adaptive
  at nz = 4 against the fixed kernel at nz = 32 with b nz constant, on
  peak position and height. A small default case, the full size in
  `tests/full_suite.txt`.
- The gap edge of a classical spin against the Shiba formula, the
  measurement of `zaverage.py`, from the BdG levels and their slopes.
  We expect the bias exp(3 b^2/2) for both kernels, and the adaptive
  curve within a few percent of the fixed one.
- A second route at larger size, which is abelian against multiplets
  on one and two baths (target 1e-12 of the peak), the head-tail route
  against the exact one on 3 spins, and a v3 head against a "python"
  head, bounded by their distance to the exact route.
- The fall-back of `wilson=` without `wilson_dz=`, once.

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

## 11. What was read

The NRG Ljubljana sources and the dmrgpy functions named above were
read. Only searched: `matrix-chain.cc`, `capabilities.py`, and
`nrgclustermps.py` beyond its TASK key. Not read: `broaden.cc`,
`broadening_core.hpp`, the lean code and `_poles` of `nrgsu2`,
`block_krylov`. The paper came through a fetch agent: the main text
verbatim, appendix B and the end of appendix A as a summary. Its eq.
17a came back with a prefactor that has no unit area, so the kernel
here is that of `adaptive.hpp`.
