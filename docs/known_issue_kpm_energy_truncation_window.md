# Known issue: `kpm_energy_truncate` with too small a `kpm_scale`

**Status**: guarded, not fixed (2026-12-19). The curve is the same as
before. What changed is that a filtered run now checks itself and warns
naming `kpm_scale` when its moments are not those of one spectrum
(`src/dmrgpy/kpmwindow.py`, `tests/test_kpm_energy_window_check.py`).
Affects `itensor_version=3` and `itensor_version="python"`, only with the
opt-in, off-by-default `kpm_energy_truncate=True`. `itensor_version=2`
and `mode="ED"` raise `NotImplementedError` under the flag, and with them
`mode.py`'s fallback for a 2-site `itensor_version=3` chain (2026-09-24
second-pass audit, finding 4).

## What happens

KPM energy truncation (Holzner et al., PRB 83, 195115 (2011), Sec. III-B)
expands the correlator on the window `[E0, E0+Ws]` that `kpm_scale` sets,
and projects the high-energy part out of every Chebyshev vector from
`t_2` on, by a local Krylov projection, site by site. `t_0 = B|GS>` and
`t_1 = H' t_0` are not filtered. The premise is that the weight of the
correlator lies inside the window. Shrinking `kpm_scale` buys resolution,
and it is also what breaks the premise.

When the window is too small, the local projection removes weight inside
the window as well as outside it, and the moments no longer belong to one
spectrum. The curve gets spikes at the window edges and wrong amplitudes,
while every moment stays below its bound, so the bound check cannot see
it. On the 6-site Heisenberg chain, `<Sz_0 ; Sz_0>` at `delta=0.1`, the
accelerated recursion (the default) is 0.4% to 0.7% off ED on its own
window at `kpm_scale=0.7`, 3% at 0.65, 9% at 0.6, 20% at 0.58 and 0.55,
21% at 0.5 and 51% at 0.45. At 0.4 the filter wipes out a whole vector
and the call raises. The audit's own case is `<Sz_2 ; Sz_2>` at
`delta=0.3` on the same chain: 92.4% of its weight lies inside the window
at `kpm_scale=0.60` and 90.3% at 0.55, and with the defaults
`kpm_truncate_dK=10`, `kpm_truncate_nsweeps=3` it is 1% to 8% off at 0.7,
33% to 37% at 0.65, and raises from 0.6 down on `"python"`.

Raising `kpm_truncate_dK` and `kpm_truncate_nsweeps` does not help: at
`dK=30` and 10 sweeps the 6-site chain is 0.7% off at 0.7 and 21% at 0.6.
Inside the band the result also changes from run to run: two runs of
the same script on the same v3 build gave 6% and 21% at 0.58.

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

- The first two moments against the exact brackets, the `kpmmaxm` check
  of every KPM route (`kpmdmrg.check_kpm_first_moments`). It warns naming
  `kpmmaxm`.
- The weight outside the window. The route's own filter is applied to
  `t_0 = B|GS>` with the route's own rescaled H. Three numbers are read:
  the weight it removes (`weight_removed`), the change of the first moment
  (`first_moment_change`), both relative to `||B|GS>||^2`, and the share
  of the norm it removes from each vector of the pair (`filter_change`).
  For an autocorrelator and an exact projector the three are the weight
  of the correlator outside the window. The local filter is not exact: it
  removes 0.6 to 27 times that weight. It warns above 1e-3
  (`KPM_DOUBLING_TOL`).
- The doubling gap of the accelerated recursion of an autocorrelator, the
  same reading as on the unfiltered route. The curve error is 0.3 to 5
  times the gap, as there. A healthy filtered curve has a gap of order
  1e-2, because the local projection has an error of its own, so the
  tolerance is 3e-2 (`kpmwindow.KPM_WINDOW_GAP_TOL`). On v3 the filtered
  loop computes the gap since this change, which needs a rebuild of the
  extension (`python install.py --extension-only`).

The warning is a `RuntimeWarning` that names `kpm_scale`, and also
`kpmmaxm`, since a bond dimension that cuts the later vectors raises the
gap too. The numbers are kept as `chain.kpm_window_certificate`, which is
None until a filtered call and is cleared at every KPM call.

Measured with the accelerated recursion on both backends, on the 6-site
Heisenberg chain at `delta` 0.05, 0.1 and 0.2 (30 starts at the edge
cases), the 10-site J1-J2 chain at J2=0.3 (`<Sz_4 ; Sz_4>`), the 10-site
spinless chain with first- and second-neighbour hopping and a
nearest-neighbour V (`<C_4 ; Cdag_4>`), at `delta=0.1`, and the cross
pair `<Sz_0 ; Sz_1>` on the 6-site chain: no curve within 0.8% of ED on
its window warns, every curve 2.9% or more off warns, and in between it
goes either way. At the default `kpm_scale=0.7` the 6-site chain never
warns at `delta` 0.1 and 0.2 (gap 7.7e-3 to 1.6e-2 over 30 starts on each
backend at 0.1). At `delta=0.05` the healthy gap is larger, since it grows
with the number of moments, and the 6-site chain warns at 0.7 in 26 of 30
starts on v3 and 2 of 30 on `"python"`, with the curve 0.9% to 1.3% off.
The cross pair is 5% to 9% off at 0.7 and warns there.

The error of the filter is not monotonic in `kpm_scale`, and the gray
zone has one case that is the same in every start: on the 6-site chain at
`delta=0.1` the curve is 0.5% off at 0.7, 2.8% at 0.75, 0.9% at 0.8 and
4e-6 at 0.85. At 0.75 the gap is 1.9e-2 and the filter removes 1.4e-5 of
B|GS>, in 10 of 10 starts on each backend, so that curve stays silent.

## What is still open

- The full recursion (`kpm_accelerate=False`) and a cross pair have no
  doubling gap, and only the weight outside the window reads them. It
  sees `t_0` only, so curves up to 4.6% off stay silent there, and so
  does one 11% off when `kpmmaxm` cuts the later vectors and not `t_0`
  (10-site J1-J2 chain, `kpmmaxm=8`). The unfiltered full recursion has
  the same limit.
- Nothing above 10 sites was measured, and only one run has a `kpmmaxm`
  that cuts. The gap tolerance is 30 times the one of the unfiltered
  route, so an error from `kpmmaxm` alone is judged more loosely here.
- The accelerated recursion forms its moments by the doubling formula
  with the unfiltered `mu_0` and `mu_1`. Even with an exact projector,
  this shifts every later moment by the weight outside the window, which
  shows up as a line at the window edges. Fixing it changes the curve, so
  it was left as a lead: filter `t_0` and `t_1` too, or use the filtered
  `mu_0` and `mu_1` in the doubling formula.
- The check warns, it does not fix the curve. In the band the answer is
  to raise `kpm_scale`, or to set `kpm_energy_truncate=False`. The
  filtered route is also slower than the plain one on both backends (see
  the ROADMAP entry), so it is a regime feature, not an accuracy knob.

## Where the code is

- `src/dmrgpy/kpmwindow.py`: the probe, the check and the certificate,
  called from `kpmdmrg.dynamical_correlator_moments`.
- `src/dmrgpy/pyitensor/chain.py::_maybe_energy_truncate` and
  `src/dmrgpy/mpscpp3/chain_session.h::check_kpm_truncation`: the raise
  when one truncation removes more than half of a vector.
- The doubling gap: `pyitensor/chain.py::_kpm_moments_accelerated` and
  `chain_session.h::kpm_moments_truncated_accelerated`.
- `src/dmrgpy/pyitensor/kpm_energy_truncation.py` and
  `chain_session.h::kpm_energy_truncate`: the local projection.

Found by the 2026-08 cross-backend audit; the full reproduction is in
`docs/audit_2026_08_hole_hunt.md`.
