# KPM in a conserved sector for a pair that changes the charge

Status: implemented on 2026-12-15 (`kpmsector.py`, `docs/development.md`
4.8a). The code review after it changed four details, recorded there:
the window cache is tied to the H object, the window is at least 10 delta
wide, `get_dynamical_correlator_moments` refuses a charged pair, and ED
measures a set state from <psi|H|psi>.

The author's pick of 2026-12-15: on every backend, block-sparse where the
backend has blocks. Today `submode="KPM"` in a conserved sector works only
for a pair that keeps the charge (Sz-Sz in Sz=0, N-N in Nf=4). A pair that
changes it (`(C, Cdag)` in Nf, `(S-, S+)` or `(Sx, Sx)` in Sz) raises a
ValueError on `julia_live`, v3, `"python"` and `mode="ED"` alike, from the
sector check of the operator build. `submode="SECTOR"` gives such pairs
through a Lehmann sum over a few eigenstates of each sector; KPM gives the
whole spectrum at a fixed broadening.

## The physics

Let the ground state |0> sit in sector q, and let B carry the charge dq.
Then B|0> lies in sector q+dq, and since H conserves the charge, every
Chebyshev vector T_k(H~) B|0> stays there. The correlator

    S(w) = sum_n <0|A|n><n|B|0> delta(w - (E_n - E_0))

runs over the states n of sector q+dq only, and A must carry -dq for a
nonzero term. So one channel is the ordinary KPM recursion with three
changes:

1. the vectors live in sector q+dq,
2. the Chebyshev window is the band of H in sector q+dq, [Emin_T, Emax_T],
   since that sector's spectrum is what the scaled H must keep in [-1,1],
3. the frequency origin stays E_0 of sector q, the energy of the measured
   state (`dynamical_correlator_from_moments(origin=)` already separates
   origin and window).

A pair with no definite charge is split into channels of definite charge
by `multioperatortk/charge.py::charge_components`, as `SECTOR` does
(`sectordc._homogeneous_pairs`): Sx = (S+ + S-)/2 gives an Sz+2 and an
Sz-2 channel, and a cross product of a +dq part of A with a +dq part of B
vanishes term by term. Each channel has its own window, so the channels
are summed as curves on `es`, never as moments.

## The design after the review

The Fable review of 2026-12-15 changed the plan in four places: the
recursion is the existing `general_kpm`, so each backend needs only one
new primitive; `"python"` projects every Chebyshev vector into its sector,
which also fixes a bug of the dq=0 route; v3 normalizes the terms before
it applies them; ED maps the operator between two sectors without the
full space.

### The shared layer (`kpmsector.py`, every backend)

Called from `kpmdmrg.get_dynamical_correlator` and
`dynamical_correlator_moments` when the chain holds a sector and the pair
is not charge-neutral. The dq=0 case never reaches it, so the pairs that
work today stay byte-identical on v3, julia_live and ED.

- The channels come from `_homogeneous_pairs`, moved from `sectordc.py`
  into `multioperatortk/charge.py` with the caller's name in its errors.
  Charges of A and B that do not cancel raise, as SECTOR does. A target
  outside the sector range (`sector_dimension` = 0) is a zero channel,
  and so is a channel whose B|0> has zero norm (no recursion, since the
  moment bound would trip on rounding). `kpm_energy_truncate` raises
  (it runs since 2026-12-25, `docs/development.md` 4.8a).
- The window of a target sector is two reduced-effort solves on a clone
  in that sector, the lower edge too (a bound is all the window needs, and
  `kpm_scale` gives 0.2 of the bandwidth of margin on each side), cached
  on the chain per (H, target, maxm, nsweeps), dropped by
  `set_hamiltonian`.
- vi = B|0> and vj = A^dag|0>, both of charge dq, are applied by the
  backend primitive below at a lifted bond dimension and a cutoff of
  1e-14, then the moments of the scaled H, `scale*(H - (emin+emax)/2)`,
  come from the session's `general_kpm` at `kpmmaxm` and `kpmcutoff`,
  called directly, with the doubling and first-moment checks of
  `general_kpm_moments_cpp_ext`. The moments are cut to the calibrated n,
  `kpm_extrapolate` applies, and the curve is
  `dynamical_correlator_from_moments(..., origin=E_0)`; channels are
  summed as curves. An H set as an MPO raises.
- `get_dynamical_correlator_moments` returns the moments of a single
  channel with its window and raises for several.

### The one primitive per backend

`apply_charged_terms(terms, wf, maxm, cutoff)`: the state `terms|wf>`,
where `terms` is a `to_terms()` list already normalized by
`combine_terms(expand_xy_terms())` and checked in Python to carry one
charge dq on every term (a new `allow_charge=` of the sector check; the
default check, which `vev` and the Hamiltonian go through, is unchanged).

- **julia_live.** The flux MPO of OpSum on the QN sites (fermion
  operators in their dressed form, already what `mpo.py` sends), applied
  with `apply`.
- **v3.** Term by term: each factor is a single-site operator of definite
  flux on the QN site set, same-site factors composed rightmost first,
  applied to a copy of the state, each term brought to one orthogonality
  centre before the terms are summed at maxm and cutoff. No AutoMPO, which
  aborts on a flux term.
- **"python".** The dense MPO of the terms applied to the state, then
  projected into the target sector by its grading.
- **ED.** The block of the operator from sector q to sector q+dq, built
  from `sectorbuild._apply_terms` mapped onto the columns of the target,
  and the H of the target from a clone in that sector; the moments of
  the same window formula, from the exact extreme levels of the target.

### The "python" leak, a bug of the dq=0 route too

The `"python"` recursion runs on dense storage, and every truncation puts
weight into other sectors, which sit outside the window when H has a
chemical potential or a field and grow as Chebyshev polynomials do outside
[-1,1]. Measured by the reviewer on a 10-site t-V chain at Nf=5 with
H + mu N: v3 and ED give the mu=0 curve at mu=12, `"python"` raises
"KPM moments diverging" at kpmmaxm 30 and 6, and at mu=3 <(Q-q)^2> of the
vectors grows from 6e-15 to 12 within 30 steps. The fix is a projection
of every Chebyshev vector into its sector after the sum (a Grading built
for that sector, keeping the centre the norm reading relies on, and not
restoring the norm), in `kpm_dynamical_correlator` and in `general_kpm`
when a sector is given.

## Tests (physics only)

- Exact moments: at 8 sites, the Chebyshev moments of the target sector
  from a dense diagonalization, at the window the route returns, against
  every backend, for (C_i, Cdag_j) with i != j on a t-V chain at Nf=3 of 8
  (off half filling) and (Sx_i, Sx_j) on an XXZ chain in a field at Sz=0.
- The shift test: H + mu*N at Nf fixed gives S_mu(w) = S_0(w - mu*dq) for
  C/Cdag, on every backend; it pins origin, window and the leak. The same
  test at dq=0 pins the `"python"` leak fix.
- An operator of several terms: c^dag_k = sum_j e^{ikj} c^dag_j.
- The sum rule <A B> for C Cdag, and the native spinful chain at
  (Nf, Sz) with (C_up, Cdag_up).
- v3 against `"python"` and julia_live at 20 to 24 sites, in
  `tests/full_suite.txt`, with one julia_live case.
- The refusals that flip are rewritten as physics tests:
  `tests/test_sector_conservation.py` (v3 and julia_live) and
  `tests/test_sector_conservation_python.py`. `vev` of a charged operator
  still raises.

## What changes elsewhere

`capabilities.py` (the KPM row names its gate tests for this case),
`ROADMAP.md`, the guide page of the dynamical correlator (one paragraph on
KPM in a sector), `docs/development.md` (the dispatch), and
`docs/numerical_changes.md` for the pairs that raised before (a new
answer, no number moved).

## The GPU

Later, as the author said. ITensors.jl runs dense tensors on CUDA well and
block-sparse ones experimentally and usually slower, so the GPU route of a
sector will be on dense sites, and `kpm.jl` keeps no CPU-only array
assumption.

Done on 2026-12-16 (`mpsjulialive/device.py`, `docs/development.md`, the
section on `julia_live` under the GPU section). `kpm.jl` runs unchanged on
the card, and dense recursions gain 2.2x and 5.5x on a V100 at kpmmaxm
128 and 256 with real tensors (1.3x to 9.4x from 64 to 256 with complex
ones). The block-sparse tensors of a sector also run on the card, with
the same moments, but about ten times slower than on one CPU core, and the
CPU sector run beats the dense run on the card, so a sector recursion
stays on the CPU with a `DeviceFallbackWarning`. A dense route of a sector
on the card, with a projection of each Chebyshev vector as `"python"`
does, was not built. Open for the author: whether to build it, and whether
the fallback stays the rule (it was picked overnight by an agent in place
of the author, from measurements at kpmmaxm 64 to 512).

A lead found on the way, not fixed. `julia_live` solves the upper band
edge again on every KPM call (`mpsjulialive/dynamics.py`,
`_max_energy_bound`, a cold solve of -H at maxm 20 and 5 sweeps from a
random start), while `"python"` keeps it per session (`_bandwidth_max`).
On a 30-site Heisenberg chain at Sz=0 and kpmmaxm 64 three calls on the
same state gave 7.2249, 7.2184 and 7.2265 for a true top of 29/4 = 7.25,
and the curves of <Sz_15 Sz_15> moved by up to 1.6e-3 of the peak, above
the 1e-3 tolerance of the truncation check (the run also warned of a
truncation error of 3e-3 there). An edge below the top is the documented
design, covered by the margin of `kpm_scale`; the spread between calls is
not. The author picked the cache on 2026-12-16:
`mpsjulialive.dynamics.band_edge` keeps both edges on the chain, keyed on
the Hamiltonian object and the sector, dropped by `restart()`, as
`"python"` keeps its own (`tests/test_julia_live_band_edge.py`).
