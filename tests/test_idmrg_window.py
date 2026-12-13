"""Coverage for pyitensor/idmrg_window.py -- the infinite-boundary-condition
(IBC) heterogeneous window construction (arXiv:1804.09163, Sec. V.1) built
on top of pyitensor/idmrg.py's converged HL/HR environment snapshot (see
IDMRGResult's own docstring). This is Phase 0-1 of a larger, still-in-
progress feature (real-time dynamical correlators via IBC windows); see
idmrg_window.py's own module docstring for what's implemented so far
(build + validate the capped window) versus what's follow-up work
(perturb/evolve/overlap/Fourier-transform).

There is no ED oracle for a genuinely infinite system (same situation as
test_infinite_chain.py), so the validation here is the finite-difference
self-consistency check `window_energy_density` documents: growing the
window by one more unit cell's worth of sites should change the window's
own total energy by exactly `e0` per site, cancelling the (large,
n_window-independent) baseline that env_HL/env_HR themselves carry from
every macro-iteration already absorbed before the snapshot.
"""
import pytest

from dmrgpy.pyitensor import idmrg, idmrg_window


def _run(site_types, n_uc, h_intra, h_inter, maxm=20, maxiter=300,
         etol=1e-12, niter=150, attempts=3):
    """idmrg_ground_state's own local-solve warm start draws from
    np.random.default_rng() (a fresh, OS-entropy-seeded generator every
    call -- unaffected by np.random.seed(), see idmrg.py's
    _local_two_site_solve), so run-to-run convergence quality genuinely
    varies (occasionally landing on a poorly self-consistent U_list despite
    reporting .converged=True, a pure energy-density criterion -- see
    IDMRGResult.state_overlap's own docstring). Keep the best of a few
    attempts by state_overlap, mirroring the "best-of-6-seeds" pattern
    test_infinite_chain.py's own comments describe using for the same
    underlying reason, rather than chasing this with looser and looser
    downstream tolerances."""
    best = None
    for _ in range(attempts):
        result = idmrg.idmrg_ground_state(site_types, h_intra, h_inter, n_uc,
                                           maxm=maxm, cutoff=1e-12, maxiter=maxiter,
                                           etol=etol, niter=niter, verbose=False)
        assert result.converged
        if best is None or (result.state_overlap or 0) > (best.state_overlap or 0):
            best = result
        if (best.state_overlap or 0) > 0.99:
            break
    return best


# A field close to (but safely inside) the transverse-field-Ising critical
# point (field=1) keeps the ground state genuinely entangled (several
# relevant Schmidt values), so bond dimension saturates *uniformly* at
# maxm across every cut -- confirmed directly: with a strongly polarizing
# field (e.g. 2.0, an almost-product ground state), the actual required
# Schmidt rank is small and borderline-sensitive to Lanczos noise, which
# intermittently produced a non-uniform (2 vs 3-ish) bond dimension at the
# periodic wraparound cut across otherwise-identical repeated runs --
# exactly the self-consistency gap build_window's own RuntimeError guards
# against, not a bug in this test or in idmrg_window.py.
_FIELD = 1.4


def test_window_energy_density_matches_e0_n_uc2():
    """Same check for n_uc=2 (an alternating on-site field, no frustration)
    -- exercises the n_uc>1 tiling path in _tile_periodic/build_window,
    which a real off-by-n_uc bug in an earlier version of
    window_energy_density (n_window+n_uc copies instead of n_window+1)
    only showed up for: it inflated every n_uc=2 result by exactly a
    factor of 2, invisible for n_uc=1 where the bug's own n_uc*n_uc==n_uc
    coincidence hid it."""
    result = _run([2, 2], 2,
                  h_intra=[[_FIELD, ["Sz", 0]], [_FIELD + 0.3, ["Sz", 1]]],
                  h_inter=[[1.0, ["Sx", 0], ["Sx", 1]], [1.0, ["Sx", 1], ["Sx", 2]]])
    for n_window in (3, 5):
        density = idmrg_window.window_energy_density(result, n_window)
        assert density == pytest.approx(result.e0, abs=0.15)


# -- Phase 2: TDVP evolution of the window -----------------------------

def test_local_expectation_is_uniform_before_perturbation():
    """A converged, translation-invariant ground state must read exactly
    uniform everywhere on the window -- the check that caught a real bug:
    an earlier version of local_expectation used a bare trace on *both*
    boundary legs (mirroring inner(ket,ket)'s own auto-contraction), which
    is only correct on the left (env_HL_ket, since U_list is
    left-canonical) -- the right boundary needs the dominant right
    transfer-matrix fixed point instead, exactly like idmrg.py's own
    onsite_expectation/two_point_correlator. The bare-trace version
    produced a visibly non-uniform profile (-0.484 in the interior,
    drifting to -0.10 near the right edge) for this same test model."""
    result = _run([2], 1, h_intra=[[_FIELD, ["Sz", 0]]],
                  h_inter=[[1.0, ["Sx", 0], ["Sx", 1]]])
    win = idmrg_window.build_window(result, 8)
    sz = [idmrg_window.local_expectation(win, result, i, "Sz") for i in range(1, 9)]
    for v in sz:
        assert v == pytest.approx(sz[0], abs=1e-6)


# -- Phase 3: shifted overlaps -> S(x,t) --------------------------------

def test_dynamical_correlator_td_matches_exact_static_correlator_at_t0():
    """S(x, t=0) = <psi|A_x B_0|psi> with no time evolution applied yet must
    reproduce idmrg.py's static `two_point_correlator` -- the tightest
    available check of the whole shifted-overlap/padding machinery
    (snapshot_correlator, _padded_arrays, _close_array_chain), since it has
    an independent reference (unlike the dynamical, t>0 values, which have
    no closed form to check against here -- see
    test_perturbation_spreads_causally_and_symmetrically for the qualitative
    dynamical check, and the module's own docstring for the planned Phase 6
    ED cross-check). Uses connected=False: two_point_correlator itself is
    the *raw* correlator, not background-subtracted.

    Both sides now tile the same gauge-consistent cell -- `build_window`
    tiles `IDMRGResult.cell_raw` and `two_point_correlator` tiles
    `cell_list`, which are the same state in two gauges (cross-checked
    directly: equal energy density to 1e-10..1e-15 at equal bond
    dimension). While this module still tiled `U_list`, the two disagreed by
    1e-7..1e-4 and this comparison had to be loosened; it does not any
    more."""
    result = _run([2], 1, h_intra=[[_FIELD, ["Sz", 0]]],
                  h_inter=[[1.0, ["Sx", 0], ["Sx", 1]]])
    ts, xs, S = idmrg_window.dynamical_correlator_td(
        result, n_window=12, opname_A="Sz", opname_B="Sz", dt=0.05, nt=2,
        cutoff=1e-10, maxdim=40, niter=50, x_values=range(-4, 5),
        connected=False)
    assert ts[0] == 0.0
    for x in xs:
        exact = idmrg.two_point_correlator(result, "Sz", 0, "Sz", abs(int(x)))
        got = S[0][list(xs).index(x)]
        assert got.real == pytest.approx(exact.real, abs=1e-7)
        assert got.imag == pytest.approx(0.0, abs=1e-9)


def test_dynamical_correlator_td_connected_decays_with_x():
    """connected=True (the default) subtracts the disconnected background
    <A><B> -- confirmed directly to matter: the *raw* S(x,t=0) approaches
    <Sz>^2 (~0.234, not 0) at large |x| for this field-polarized-ish test
    model instead of decaying, which (before this fix) swamped
    dynamical_correlator_komega's own spatial DFT with a spurious,
    dominant k=0 contribution and no discernible dispersion structure.
    The connected correlator should be visibly smaller in magnitude at
    large |x| than the raw one."""
    result = _run([2], 1, h_intra=[[_FIELD, ["Sz", 0]]],
                  h_inter=[[1.0, ["Sx", 0], ["Sx", 1]]])
    ts, xs, S_raw = idmrg_window.dynamical_correlator_td(
        result, n_window=12, opname_A="Sz", opname_B="Sz", dt=0.05, nt=1,
        cutoff=1e-10, maxdim=40, niter=50, x_values=range(-5, 6),
        connected=False)
    _, _, S_conn = idmrg_window.dynamical_correlator_td(
        result, n_window=12, opname_A="Sz", opname_B="Sz", dt=0.05, nt=1,
        cutoff=1e-10, maxdim=40, niter=50, x_values=range(-5, 6),
        connected=True)
    ix_far = list(xs).index(5)
    assert abs(S_conn[0][ix_far]) < 0.1 * abs(S_raw[0][ix_far])
