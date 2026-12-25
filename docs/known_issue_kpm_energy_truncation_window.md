# Known issue: `kpm_energy_truncate` with too small a `kpm_scale`

**Status**: the part of the error that came from the recursion is fixed,
the part that comes from the local filter is guarded, not fixed
(2026-12-19). Every Chebyshev vector is filtered now, `t_0 = B|GS>` and
`t_1` included, so an exact filter gives ED on the window. The error that
remains at small windows is the local Krylov projection itself, which
removes weight inside the window: 0.4% to 3.5% of the peak on 14 sites at
`kpm_scale=0.45`, also at a bond dimension that cuts nothing (below). A
filtered run checks itself and warns naming `kpm_scale` when its moments
are not those of one spectrum (`src/dmrgpy/kpmwindow.py`,
`tests/test_kpm_energy_window_check.py`). Affects `itensor_version=3` and
`itensor_version="python"`, only with the opt-in, off-by-default
`kpm_energy_truncate=True`. `itensor_version=2` and `mode="ED"` raise
`NotImplementedError` under the flag, and with them `mode.py`'s fallback
for a 2-site `itensor_version=3` chain (2026-09-24 second-pass audit,
finding 4).

Since 2026-12-25 the default filter is one sweep (`kpm_truncate_nsweeps=1`, it
was 3), and the steps of the recursion take the random sketch. The numbers
below are those of three sweeps with density matrices, unless they say
otherwise. The two tolerances did not change. They were measured again on the
new filter, on the 6- and 10-site Heisenberg and J1-J2 (J2=0.3) chains, sites
0 and n/2, `kpm_scale` 0.5 to 0.8, `delta` 0.1 and 0.2, `kpmmaxm` 8, 16 and
64 (528 runs on both backends): the largest silent error is 1.9% of the peak,
at `kpmmaxm=8`. The old filter gives 2.6% on the same grid on v3. The curve of
`<Sz_0 ; Sz_0>` on 6 sites at `delta=0.1` is 0.2% off at `kpm_scale=0.7`,
1.7% at 0.75 (silent), 3% at 0.65, 5% at 0.6 and 8.5% at 0.5.

## What happens

KPM energy truncation (Holzner et al., PRB 83, 195115 (2011), Sec. III-B)
expands the correlator on the window `[E0, E0+Ws]` that `kpm_scale` sets,
and projects the high-energy part out of every Chebyshev vector by a local
Krylov projection, site by site. The premise is that the weight of the
correlator lies inside the window. Shrinking `kpm_scale` buys resolution,
and it is also what breaks the premise.

Two errors add up when the window is too small. The first was in the
recursion and is fixed. Up to 2026-12-19 the filter acted from `t_2` on,
so `mu_0` and `mu_1` kept the weight outside the window while every later
moment had lost it, and the doubling formula of the accelerated recursion
carried that difference into every moment: a line at the window edges,
even with an exact projector. On a 4-site Heisenberg chain with a decoupled
fifth spin in a field of 20, where the local filter is exact and the
window at `kpm_scale` 0.08 and 0.065 leaves 1.1% of the weight of
`<Sz_0 ; Sz_0>` out, the curve was 6.7% to 11% (accelerated) and 2.3% to
3.6% (full recursion) of the peak off ED on its window, and it is ED to
1e-12 now, on both backends.

The second is the local filter itself, which is not a projector. When the
window is too small it removes weight inside the window as well as
outside it, and every moment stays below its bound, so the bound check
cannot see it. On the 6-site Heisenberg chain, `<Sz_0 ; Sz_0>` at
`delta=0.1`, the accelerated recursion (the default) is 0.4% to 0.8% off
ED on its own window at `kpm_scale=0.7`, 3% at 0.65, 9% at 0.6, 16% to 17%
at 0.58, 17% to 21% at 0.55, 22% to 24% at 0.5 and 36% to 38% at 0.45,
with the largest error at the window edges at 0.6 and below; the fix of
`t_0` and `t_1` did not change this (9.4% before and 9.2% after at 0.6 on
`"python"`). The audit's own case is `<Sz_2 ; Sz_2>` at `delta=0.3` on
the same chain: 92.4% of its weight lies inside the window at
`kpm_scale=0.60` and 90.3% at 0.55. At the end of the band the filter
wipes out a whole vector and the call raises.

The same holds on larger chains. On 14 sites at `kpm_scale=0.45`,
`maxm=32`, `<Sz_7 ; Sz_7>` at `delta=0.1`, where only 3e-6 to 4e-6 of the
weight lies outside the window, the curve is 0.4% off on the J1-J2 chain
(J2=0.3) and 1.5% to 2.6% on the Heisenberg chain, and the full recursion
was as far off before the fix (1.0% at `maxm=32`, 1.6% at 64, on
`"python"`), so it is not the doubling formula. The filter removes 6e-5 to
4e-3 of `B|GS>`, 20 to 1500 times the weight outside, and the same chain at
`kpm_scale=0.7` is within 3e-4 of its exact curve. The error does not
fall with `maxm`: at `maxm=128`, where no bond of the 14-site chain is
cut, it is 3.5% (Heisenberg) and 2.7% (J1-J2) on v3, and 1.5% and 0.6% on
`"python"`, and all were silent before the tolerances of 2026-12-19
(below). So the remaining error is the local Krylov projection itself,
not the bond dimension and not the recursion.

Raising `kpm_truncate_dK` and `kpm_truncate_nsweeps` does not help: at
`dK=30` and 10 sweeps the 6-site chain is 0.7% off at 0.7 and 21% at 0.6.
Inside the band the result also changes from run to run: two runs of the
same script on the same v3 build gave 6% and 21% at 0.58.

Note that "off" here is against ED on the route's own window: the poles
inside the window, through the same kernel and the same number of
moments, which is what an exact filter returns. The untruncated curve at
the same `kpm_scale` is not a good reference at this level. Its window
is twice as wide, so the Jackson kernel has another width at the same
energy, and an exact filter is already 9% (6 sites) to 47% (10-site
J1-J2) of the peak away from it at `kpm_scale=0.7`. Read without the
kernel, the two agree there: the main peak sits within one or two points
of the energy grid, and the weight in the window agrees to 1e-3.

## What is guarded now

The call reads its accuracy three ways, after the moments are computed,
without changing them.

- The first two moments of the unfiltered `t_0` and `t_1`, applied at
  `kpmmaxm` and `kpmcutoff` as the route applies them, against the exact
  brackets: the `kpmmaxm` check of every KPM route
  (`kpmdmrg.check_kpm_first_moments`). It warns naming `kpmmaxm`.
- What the filter did to the first two moments: the weight it removed,
  `|<t0'|t0> - mu_0|`, and the change of the first moment,
  `|<t0'|H'|t0> - mu_1|`, with `mu_0` and `mu_1` the route's own filtered
  moments, relative to `||t0|| ||t0'||` (`weight_removed`,
  `first_moment_change`), and for a cross pair the share of the norm the
  filter removes from each vector (`filter_change`). For an exact
  projector the weight removed is the weight of the correlator outside the
  window, which the curve misses, so a warning there is right also when
  the curve is exact on its window. It warns above 1e-4
  (`kpmwindow.KPM_WINDOW_WEIGHT_TOL`).
- The doubling gap of the accelerated recursion of an autocorrelator, the
  same reading as on the unfiltered route. With every vector filtered it
  is zero for an exact projector (1e-14 on the decoupled chain, 2.7e-2 to
  6.5e-2 before the fix), so it reads the error of the local filter and a
  `kpmmaxm` that cuts the later vectors. A healthy filtered curve has a
  gap of order 1e-2, because the local filter has an error of its own, so
  the tolerance is 1.5e-2 (`kpmwindow.KPM_WINDOW_GAP_TOL`).

The two tolerances, 1.5e-2 on the gap and 1e-4 on the weight, are the
author's picks of 2026-12-19. They were 3e-2 and 1e-3 for the first
hours, when curves 3.5% off on 14 sites stayed silent, and then 1.5e-2
and 3e-4, when two runs 2.9% off stayed silent (below).

The warning is a `RuntimeWarning` that says which reading fired. It
names `kpm_scale` first when the weight readings fire, and `kpmmaxm`
first when the gap fires alone: the filter then removed almost nothing,
and the gap comes from the bond dimension of the vectors, which a larger
window cannot help (10-site J1-J2 chain at `kpm_scale` 0.85 and 1.0, the
filter removing 1e-14 of the weight, 2.2% to 96% off at `kpmmaxm` 4 to
12; 14 sites at 0.7 with `kpmmaxm` 6 to 8). The numbers are kept as
`chain.kpm_window_certificate`, with the readings that fired (`fired`)
and the error of the unfiltered first moments (`first_moments_error`).
It is set by a filtered KPM call, and set to None at the start of every
dynamical correlator and distribution call of the chain:
`get_dynamical_correlator` on DMRG and ED, whatever the submode,
`get_dynamical_correlator_moments`, `get_distribution` and
`get_distribution_moments`. So a certificate never answers for a later
call. The vectors of the readings are applied as the route applies them,
by density matrices for `t_1` on both backends and for `t_0` on
`"python"`; a sketched `t_1` moved `first_moment_change` by up to 2.1e-5
on v3 at 14 sites.

Measured with the fix, on both backends, on the 6-site Heisenberg chain at
`delta` 0.05, 0.1 and 0.2 (10 to 40 starts at the edge cases), the 10-site
J1-J2 chain at J2=0.3 (`<Sz_4 ; Sz_4>`), the 10-site spinless chain with
first- and second-neighbour hopping and a nearest-neighbour V
(`<C_4 ; Cdag_4>`), the cross pair `<Sz_0 ; Sz_1>` on the 6-site chain and
the two 14-site chains above at `maxm` 16 to 128, 611 runs and starts in
all, of which 290 are within 1% of ED: the largest silent error is 1.7%
(the 6-site chain at 0.75 on the full recursion), and the only silent
curves 2% or more off are those of the full recursion where `kpmmaxm`
cuts the later vectors (below). The 14-site J1-J2 chain at `maxm=32` on
v3 was 0.5% to 2.9% off over 7 runs, with the larger errors at the window
edges (0.8% in the bulk), and the filter removed 1.2e-4 to 2.3e-4 of the
weight there, so it warns in every run. At a weight tolerance of 3e-4 the
two runs 2.9% off were silent. The check also warns on some curves 0.1%
to 1% off: the t-t'-V chain at 0.4 and 0.45 (the filter removes 2e-4 to
6e-4), the J1-J2 chain at 0.5 and 0.6 (0.1% to 0.2% off at 0.6, weight
1.1e-4 to 1.9e-4), the 6-site chain at 0.8 (0.9% off, gap 2.1e-2) and
the 14-site J1-J2 chain at 0.45 at `maxm` 32 and 128 (0.4% to 0.9% off).
The tolerance of 1e-4 newly warns on 10 of the 290 runs within 1%, five
of them starts of the 14-site case whose other starts are 2.9% off.

At the default `kpm_scale=0.7` the 6-site chain is silent at `delta=0.2`
(gap 3.7e-3 to 4.1e-3 over 20 starts on v3). At `delta=0.1` the gap is
8.8e-3 to 1.8e-2 over 80 starts on v3 and 9.6e-3 on `"python"`, so the
curve, 0.4% to 0.75% off, warns in at least 2 of the 80 v3 starts and
never on `"python"`. The healthy gap grows with the number of moments: at
`delta=0.05` it is 2.8e-2 to 3.6e-2, so the 6-site chain at 0.7 warns
there in every start on both backends, with the curve 1.0% to 1.2% off.
The cross pair is 8% to 47% off from 0.7 down and warns there.

The error of the filter is not monotonic in `kpm_scale`: on the 6-site
chain at `delta=0.1` the curve is 0.6% off at 0.7, 2.9% at 0.75, 0.9% at
0.8 and 4e-6 at 0.85. At 0.75 the gap is 1.8e-2 and the filter removes
1.7e-5 of `B|GS>`, so that curve warns through the gap, in 10 of 10
starts on v3; at the tolerance of 3e-2 it was silent.

## What is still open

- The full recursion (`kpm_accelerate=False`) and a cross pair have no
  doubling gap, and only the first two moments read them: the 6-site
  chain at 0.75 is 1.7% off and silent there, and the 10-site J1-J2 chain
  at `kpmmaxm=8` 11% off and silent, since `kpmmaxm` cuts the later
  vectors and not `t_0`. The unfiltered full recursion has the same limit.
- The readings do not measure the error of the local filter at the
  window edges, only the weight it removes: the 14-site J1-J2 chain at
  `maxm=32` on v3, up to 2.9% off, warns because the filter removes 40 to
  80 times the weight outside, 1.2e-4 to 2.3e-4, just above the
  tolerance.
- The gap tolerance is 15 times the one of the unfiltered route, so an
  error from `kpmmaxm` alone is judged more loosely here. No gap
  tolerance alone keeps the healthy 6-site run at `delta=0.05` silent and
  catches the 14-site curves at 1.5% to 3.5%: the J1-J2 chain at
  `maxm=128` is 2.7% off with a gap of 9.3e-3, and warns only through the
  weight the filter removes (5.9e-4). Scaling the gap tolerance with the
  number of moments was measured and leaves 5.5% silent.
- Where the local filter removes weight inside the window, filtering
  `t_0` and `t_1` made some curves worse, over 10 starts on v3: the
  t-t'-V chain at 0.3 was 2.3% to 5.2% off before and is 5.2% to 8.5%
  off now, the J1-J2 chain at 0.45 1.2% to 2.1% and now 1.9% to 2.4%, the
  6-site chain at 0.5 20% to 22% and now 23.5%. All of them warn, before
  and after.
- The check warns, it does not fix the curve. In the band the answer is
  to raise `kpm_scale`, or to set `kpm_energy_truncate=False`. The
  filtered route is no faster than the plain one at 20 sites (see the
  ROADMAP entry), so it is a regime feature, not an accuracy knob.

## Where the code is

- `src/dmrgpy/pyitensor/chain.py::_kpm_filter_start` and
  `src/dmrgpy/mpscpp3/chain_session.h::kpm_filtered`: the filter of every
  vector, `t_0`, `t_1` and the bra of a cross pair included, in
  `_kpm_moments_full`/`_kpm_moments_accelerated` and
  `kpm_moments_truncated_full`/`kpm_moments_truncated_accelerated`.
- `src/dmrgpy/kpmwindow.py`: the readings, the check and the
  certificate, called from `kpmdmrg.dynamical_correlator_moments`.
- `src/dmrgpy/pyitensor/chain.py::_maybe_energy_truncate` and
  `chain_session.h::check_kpm_truncation`: the raise when one truncation
  removes more than half of a vector.
- `src/dmrgpy/pyitensor/kpm_energy_truncation.py` and
  `chain_session.h::kpm_energy_truncate`: the local projection.

Found by the 2026-08 cross-backend audit; the full reproduction is in
`docs/audit_2026_08_hole_hunt.md`.
