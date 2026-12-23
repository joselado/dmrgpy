import warnings
import numpy as np
from .twotime import kondo_term_from_two_time

# DMRG construction of the two-time third-order Kondo term (twotime.py),
# replacing edtwotimeref.py's exact eigenbasis time evolution with real
# TDVP time evolution -- avoiding excited-state enumeration/
# diagonalization entirely, as requested. Reuses the exact same kernel
# machinery (theta0_filter, K_F) already validated against the
# excited-state-sum third_order_kondo_dIdV via edtwotimeref.py, since
# that machinery only ever consumes a discretely-sampled G(t2,tau) array
# -- it does not care how G was computed.
#
# Backend-generic by construction: every call below goes through
# chain._session/chain.toMPO/MPS's cpp_handle-based dispatch (see
# CLAUDE.md's "In-process pybind11 extension" section and
# mpsalgebra.py/mps.py), never anything itensor_version==3-specific, so
# this module works unmodified for itensor_version in (3, "python") --
# confirmed directly, running it against a pyitensor
# (itensor_version="python") chain matches the ED reference to ~1e-14 (no
# compiled extension needed at all), even tighter than the ~1e-9-1e-10
# match against the compiled v3 backend below (pyitensor's Krylov-based
# TDVP appears to be closer to exact for a system this small/weakly
# entangled). See examples/kondo_third_order_timing_ED_v3_pyitensor for a
# three-way timing comparison.
#
# VALIDATED (see test_kondo_spectrum_dmrgtwotime.py): after a compiled
# itensor_version=3 backend became available, this module's G(t2,tau)
# matched the ED reference (edtwotimeref.py) to ~1e-9-1e-10 pointwise,
# and the full eV-swept third-order Kondo term matched a grid-consistent
# ED reference to ~1e-10. Getting there surfaced three real bugs, none of
# which had shown up in the ED-only testing this module was originally
# written against -- see _tdvp_trajectory's and
# twotime.kondo_term_from_two_time's docstrings for the details (in
# short: tdvp_step silently renormalizes every step to unit norm, which
# discards Sj|GS>'s true amplitude unless corrected for explicitly; a
# forward/backward time-stepping bug meant "backward" checkpoints never
# actually reached negative times; and a per-chunk np.trapz integral is
# exactly 0 for the single-t2-point chunks this module's real-time
# evolution necessarily produces). A 1-site test chain also hit an
# internal ITensor v3 error unrelated to any of the above (pyitensor
# handles a 1-site chain fine -- this is specifically an ITensor v3
# limitation, see CLAUDE.md) -- see _build_chain in the test file for why
# these tests still use >=3 sites regardless (kept uniform across both
# backends for a fair timing/correctness comparison).
#
# Algorithm (the "checkpoint-and-branch" construction from the design
# discussion): for each j in {Sx,Sy,Sz} (the eq. "3rd-normal" vertex
# applied at t=0):
#   1. build |psi_j(0)> = Sj|GS>
#   2. step |psi_j(0)> forward AND backward in time (tdvp_step with
#      +dt2/-dt2) to get a trajectory of checkpoints |psi_j(t2)> across
#      the full t2_grid (both signs, since G(t2,tau) is needed for
#      negative t2 too -- see twotime.py's K_F kernel, defined for all
#      real t2, and step 6, which reads the trajectory at -s)
#   3. at each checkpoint, apply each k in {Sx,Sy,Sz}: |phi_jk(t2)> =
#      Sk|psi_j(t2)>
#   4. step |phi_jk(t2)> forward AND backward across the full tau_grid,
#      taking the overlap with each of the three fixed reference states
#      <GS|Sl (l in {Sx,Sy,Sz}) at every tau checkpoint -- this directly
#      gives G_jkl(t2,tau) for that (j,k,l) triple
#   5. combine via the Levi-Civita contraction (as edtwotimeref.py does)
#      into the single coeffG(t2,tau) twotime.py's kernels consume.
#   6. the exchange diagram's sheared function (twotime.py's module
#      docstring), Gx(s,tau) = G(-s,tau+s) = <psi_l(-s-tau)|Sk|psi_j(-s)>
#      with psi_l(t) = exp(-i(H-E0)t) Sl|GS>: at each row s, step
#      psi_l(-s) -- already a checkpoint of step 2's trajectory for l --
#      across the tau_grid, and overlap every checkpoint with
#      Sk|psi_j(-s)> (also from step 2). No new long evolution is needed:
#      the shear only picks which checkpoints meet.
#
# G is read off three bra trajectories exp(+iH' tau) Sl|GS> computed once
# (the overlap <Sl GS|exp(-iH' tau)|branch> moves the evolution onto the
# fixed bra), so per t2 checkpoint (of which there are len(t2_grid)) G costs
# only 6*len(tau_grid) overlaps, and Gx one tau-direction trajectory per l
# (three): O(len(t2_grid)) short TDVP trajectories, each O(len(tau_grid))
# steps. Before 2026-11 G took six ket trajectories per checkpoint on top.
#
# When the larger of dt2 and dtau is an integer multiple of the smaller
# one, every state above sits on one time grid: psi_l(-s-tau), psi_j(t2)
# and the bras of G are entries of the single trajectory exp(-iH't) Sl|GS>
# with |t| <= n_t2_half*dt2 + n_tau_half*dtau. _one_trajectory_batches then
# runs three trajectories for the whole grid, and the rest is overlaps. The
# rows above serve every other grid (_one_trajectory_grid).
#
# Both diagrams read one function of two times,
#   S(a,b) = sum_jkl eps_jkl <psi_l(a)|Sk|psi_j(b)>,
#   G(t2,tau) = S(-tau,t2),  Gx(s,tau) = S(-s-tau,-s).
# Sk is Hermitian and eps odd under j <-> l, so S(b,a) = -conj S(a,b) for any
# H. For a real H and a ground state real up to a phase, K psi_l(t) is
# psi_l(-t) up to a factor (_conjugation_factors), and since one Sy is in
# every product S(-a,-b) = -conj S(a,b): the states of negative time are
# conjugates and take no TDVP step.

_AXES = ("Sx", "Sy", "Sz")

_EPS3 = np.zeros((3, 3, 3))
for _i, _j, _k in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
    _EPS3[_i, _j, _k] = 1.
for _i, _j, _k in [(0, 2, 1), (2, 1, 0), (1, 0, 2)]:
    _EPS3[_i, _j, _k] = -1.


def _needs_expansion(chain, wf):
    """Whether a step from wf, close to t=0, takes a global subspace
    expansion before it: a term of H skips a site and a bond of wf is below
    full, the rule of TD and TDZ. A two-site step sees a
    term only through the two sites it updates, so from Sl|GS> on an
    interleaved spinful chain a hopping never opens the bond it crosses.
    Unlike tdz._start_expansion_steps it does not read tevol_method, since
    the steps here are always two-site TDVP."""
    from ..timedependent import _skips_a_site, _below_full_bonds
    if chain.itensor_version not in (3, "python", "julia_live"): return False
    if not _skips_a_site(chain.hamiltonian): return False
    if chain.itensor_version == "julia_live":
        from ..mpsjulialive.timedependent import start_below_full
        return start_below_full(chain, wf)
    return _below_full_bonds(chain, wf.cpp_handle)


def _expand(chain, Hop, wf):
    """wf after one global subspace expansion: the same state, with the
    directions Hop opens next. One that raises is warned and skipped."""
    route = "the two-time Kondo term"
    if chain.itensor_version == "julia_live":
        from ..mpsjulialive.timedependent import expand_start
        return expand_start(chain, Hop, wf, route)
    from .. import mps as mpsmod
    from ..timedependent import START_GSE_CUTOFF
    from ..vevtk.mettsvev import GSE_ORDER
    from ..pyitensor.gse import warn_session_rejections
    kw = {"route": route} if chain.itensor_version == "python" else {}
    try:
        handle = chain._session.global_subspace_expand(Hop.cpp_handle,
                wf.cpp_handle, GSE_ORDER, START_GSE_CUTOFF, chain.maxm, **kw)
    except (RuntimeError, ValueError, NotImplementedError) as exc:
        warnings.warn(route + ": a term of H skips a site and the start could "
                      "not be expanded (" + str(exc) + "), so the evolution "
                      "may stay close to the start", RuntimeWarning, stacklevel=2)
        return wf
    warn_session_rejections(chain._session, route, stacklevel=3)
    return mpsmod.MPS(chain, cpp_handle=handle).copy()


def _conjugation_factors(chain, site, gs):
    """{l: c_l} with psi_l(-t) = c_l K psi_l(t) for psi_l(t) =
    exp(-iH't) Sl|GS> and K the complex conjugation in the site basis, or
    None when that is not known: H not proven real, given with no terms (an
    MPO) or on julia_live, or a ground state that is not real up to a phase
    (a complex mixture of a degenerate level). With K S_l K = s_l S_l and
    |GS> = e^{ia}|r>, r real, c_l = s_l e^{2ia}."""
    if chain.itensor_version not in (3, "python"): return None
    if not hasattr(chain.hamiltonian, "to_terms"): return None
    from ..multioperatortk import canonical
    from ..timedependent import _conjugation_phase
    if canonical.conjugation_sign(chain.hamiltonian) != 1: return None
    sign = {l: canonical.conjugation_sign(getattr(chain, l)[site]) for l in _AXES}
    if None in sign.values() or np.prod(list(sign.values())) != -1: return None
    phase = _conjugation_phase(chain._session, gs.cpp_handle)
    if phase is None: return None
    return {l: sign[l]*phase for l in _AXES}


def _tdvp_trajectory(chain, Hop, wf0, dt, n_half, t0=0., twin=None):
    """(times, wfs): 2*n_half+1 checkpoints of wf0 evolved under Hop,
    spanning t in [-n_half*dt, +n_half*dt] in steps of dt, via repeated
    single-step tdvp_step calls (the same primitive tdz.py's
    _advance_complex_time_step drives manually; here with a plain real
    dt, forward for positive steps and backward -- i.e. dt<0, which
    tdvp_step already supports as a "possibly complex/signed" time step,
    per its own docstring -- for negative ones).

    tdvp_step renormalizes its output to unit norm at every single call
    (confirmed directly: even a near-zero dt=0.01 step takes an
    input norm^2=0.25 state straight to norm^2=1) -- correct/harmless for
    evolving an already-normalized physical state, but wf0 here is
    Sj|GS> or Sk|psi(t2)>, which is generally NOT unit-norm (Sj isn't
    norm-preserving). Silently letting that renormalization stand would
    throw away wf0's true amplitude at every step -- confirmed directly,
    it produced overlaps exactly a factor of 2 too large end to end for a
    wf0 of norm 0.5. Fixed by normalizing wf0 before the loop and
    rescaling every returned checkpoint by the true original norm
    afterward, so the trajectory is evolved on a unit-norm state
    throughout (where tdvp_step's renormalization is a no-op) but
    reported at wf0's actual scale.

    t0: the time of wf0 since its start Sl|GS>. The steps that begin less
    than START_GSE_STEPS steps from the start, on either side, may need an
    expansion (_needs_expansion): a trajectory that comes back to t=0 is
    there the start again, and its bonds are cut back to those of it.

    twin: the factor c of a wf0 whose states obey psi(-t) = c K psi(t)
    (_conjugation_factors). Only the forward half is then evolved."""
    from .. import mps as mpsmod
    norm0 = np.sqrt(wf0.dot(wf0).real)
    wf0_unit = wf0*(1./norm0) if norm0 > 1e-12 else wf0
    from ..timedependent import START_GSE_STEPS
    near = (START_GSE_STEPS - 1e-6)*abs(dt) if norm0 > 1e-12 else 0.

    def _walk(step):
        # forward (step=dt) or backward (step=-dt) checkpoints from t=0,
        # NOT including t=0 itself -- each direction must restart its own
        # time counter at 0 rather than continuing the other direction's
        # (confirmed directly: sharing one running `times` list across
        # both loops made the "backward" branch keep counting down from
        # the forward branch's endpoint instead of from 0, so it never
        # actually reached negative times at all -- e.g. n_half=3,
        # dt=1000 produced times=[0,0,1000,1000,2000,2000,3000], not the
        # intended [-3000,...,0,...,3000])
        t, wf, out_t, out_wf = 0.0, wf0_unit, [], []
        for n in range(n_half):
            if abs(t0 + t) < near and _needs_expansion(chain, wf):
                wf = _expand(chain, Hop, wf)
            if chain.itensor_version == "julia_live":
                # tdvp.jl's tdvp_step, normalize=false; the norm0 rescale
                # below is then a no-op up to the truncation
                from ..mpsjulialive.juliasession import Main as Mainjl
                from ..mpsjulialive.mps import MPS as JLMPS
                jlmps = Mainjl.tdvp_step(Hop.jlmpo, wf.jlmps, step,
                                         chain.cutoff, chain.maxm)
                wf = JLMPS(jlmps, MBO=chain)
            else:
                handle = chain._session.tdvp_step(Hop.cpp_handle,
                                                  wf.cpp_handle, step)
                wf = mpsmod.MPS(chain, cpp_handle=handle).copy()
            t = t + step
            out_t.append(t); out_wf.append(wf)
        return out_t, out_wf

    fwd_t, fwd_wf = _walk(dt)
    if twin is None:
        bwd_t, bwd_wf = _walk(-dt)
    else:
        bwd_t = [-t for t in fwd_t]
        bwd_wf = [twin*wf.get_conjugate() for wf in fwd_wf]
    times = np.array(bwd_t[::-1] + [0.0] + fwd_t)
    wfs = bwd_wf[::-1] + [wf0_unit] + fwd_wf
    wfs = [norm0*wf for wf in wfs]
    return times, wfs


# One trajectory per l keeps every checkpoint up to the end of both grids
# together, at the smaller step, where the rows keep those of the two grids
# apart: it is taken up to this many times as many.
ONE_TRAJECTORY_STATES = 4


def _one_trajectory_grid(dt2, n_t2_half, dtau, n_tau_half):
    """(step, r2, rt) with dt2 = r2*step and dtau = rt*step when one
    trajectory per l serves the whole grid, or None for the rows: the two
    steps are not commensurate, or the long trajectory takes more TDVP steps
    than the rows or keeps too many states (ONE_TRAJECTORY_STATES)."""
    step = min(dt2, dtau)
    r2, rt = int(round(dt2/step)), int(round(dtau/step))
    if abs(r2*step - dt2) > 1e-12*dt2 or abs(rt*step - dtau) > 1e-12*dtau:
        return None
    n = r2*n_t2_half + rt*n_tau_half
    rows = n_t2_half + n_tau_half + (2*n_t2_half + 1)*n_tau_half
    if n >= rows or n > ONE_TRAJECTORY_STATES*(n_t2_half + n_tau_half):
        return None
    return step, r2, rt


def _one_trajectory_batches(chain, site, dt2, n_t2_half, dtau, n_tau_half, grid):
    """The rows of _levi_civita_coeff_G_batches_dmrg from one trajectory
    psi_l(t) = exp(-iH't) Sl|GS> per l at the smaller of the two steps. Both
    rows are entries of the function S(a,b) of the module docstring, with a
    and b in units of that step, and each value is formed once: the others
    follow from S(b,a) = -conj S(a,b) and, for a real H, from
    S(-a,-b) = -conj S(a,b)."""
    step, r2, rt = grid
    ops = [getattr(chain, l)[site] for l in _AXES]
    E0 = chain.gs_energy()
    Hop = chain.toMPO(chain.hamiltonian - E0)
    gs = chain.get_gs()
    twin = _conjugation_factors(chain, site, gs)
    c = r2*n_t2_half + rt*n_tau_half # the entry of t=0
    psi = [_tdvp_trajectory(chain, Hop, op*gs, step, c,
                            twin=None if twin is None else twin[l])[1]
           for l, op in zip(_AXES, ops)]
    triples = [(j, k, 3 - j - k) for j in range(3) for k in range(3) if j != k]
    table = {}

    def known(a, b):
        """S(a,b) from the values formed so far, or None"""
        if (a, b) in table: return table[(a, b)]
        if (b, a) in table: return -np.conj(table[(b, a)])
        if twin is not None:
            if (-a, -b) in table: return -np.conj(table[(-a, -b)])
            if (-b, -a) in table: return table[(-b, -a)]
        return None

    times2 = [r2*n for n in range(-n_t2_half, n_t2_half + 1)]
    shifts = [rt*n for n in range(-n_tau_half, n_tau_half + 1)]
    for b in times2:
        kets = None # Sk|psi_j(b)>, formed when a value needs them
        for a in sorted({-t for t in shifts} | {b - t for t in shifts}):
            if known(a, b) is not None: continue
            if kets is None:
                kets = [ops[k]*psi[j][c + b] for j, k, _ in triples]
            table[(a, b)] = sum(_EPS3[j, k, l]*psi[l][c + a].dot(ket)
                                for (j, k, l), ket in zip(triples, kets))
    for n, b in zip(range(-n_t2_half, n_t2_half + 1), times2):
        G = np.array([[known(-t, b) for t in shifts]], dtype=complex)
        Gx = np.array([[known(-b - t, -b) for t in shifts]], dtype=complex)
        yield (np.array([dt2*n]), dtau*np.arange(-n_tau_half, n_tau_half + 1),
               G, Gx)


def _levi_civita_coeff_G_batches_dmrg(chain, site, dt2, n_t2_half, dtau,
                                       n_tau_half, t2_batch=1):
    """Generator of (t2_chunk, tau_row, G_chunk, Gx_chunk) rows -- see
    twotime.py's kondo_term_from_two_time for the contract on the
    (t2_chunk, G_chunk, Gx_chunk) it consumes -- built via real TDVP
    time evolution instead of edtwotimeref.py's eigenbasis shortcut.
    Gx_chunk is the exchange diagram's Gx(s,tau) at s = t2 (this module's
    step 6).
    G is built from three bra trajectories of Sl|GS>, computed once before
    the t2 loop (the bra does not depend on t2), so a row costs only
    overlaps for G; Gx still needs its own three tau trajectories per row,
    since its bra psi_l(-s) moves with s. t2_batch=1 here (each row is its
    own "chunk"): the Gx trajectories cannot be batched over t2 into one
    vectorized array the way the ED case does.

    Where the two time steps are commensurate the same rows come from one
    trajectory per l (_one_trajectory_grid, _one_trajectory_batches). For a
    real H (_conjugation_factors) the rows at t2 > 0 are those at -t2, by
    G(-t2,-tau) = -conj G(t2,tau) and the same for Gx."""
    grid = _one_trajectory_grid(dt2, n_t2_half, dtau, n_tau_half)
    if grid is not None:
        yield from _one_trajectory_batches(chain, site, dt2, n_t2_half, dtau,
                                           n_tau_half, grid)
        return
    ops = {name: getattr(chain, name) for name in _AXES}
    E0 = chain.gs_energy()
    Hop = chain.toMPO(chain.hamiltonian - E0) # e0-shifted, matching the
                                               # e[0]=0 convention used
                                               # throughout kondospectrumtk
    gs = chain.get_gs()
    twin = _conjugation_factors(chain, site, gs) or dict.fromkeys(_AXES)

    ref_wf = {l: ops[l][site]*gs for l in _AXES} # <GS|Sl, i.e. Sl|GS> (l fixed)

    # G needs <Sl GS| exp(-iH' tau) |branch> = <exp(+iH' tau) Sl GS|branch>
    # and the bra does not depend on t2: three trajectories of Sl|GS>, once.
    # Entry n of the walk is the state at time +tau_n, so the reversed list
    # has exp(-iH' tau_n) Sl|GS> at entry n, and the bra is its conjugate in
    # the dot product.
    bra_G = {}
    for l in _AXES:
        _, wfs = _tdvp_trajectory(chain, Hop, ref_wf[l], dtau, n_tau_half,
                                  twin=twin[l])
        bra_G[l] = wfs[::-1]
    tau_grid_row = dtau*np.arange(-n_tau_half, n_tau_half + 1)

    t2_times, t2_wfs_by_j = {}, {}
    for j in _AXES:
        psi_j0 = ops[j][site]*gs
        times, wfs = _tdvp_trajectory(chain, Hop, psi_j0, dt2, n_t2_half,
                                      twin=twin[j])
        t2_times[j] = times
        t2_wfs_by_j[j] = wfs

    n_t2 = len(t2_times[_AXES[0]])
    done = [] # the rows at t2 <= 0
    for it2 in range(n_t2):
        t2 = t2_times[_AXES[0]][it2]
        if it2 > n_t2_half and twin[_AXES[0]] is not None:
            G_row, Gx_row = done[n_t2 - 1 - it2]
            yield (np.array([t2]), tau_grid_row, -np.conj(G_row[:, ::-1]),
                   -np.conj(Gx_row[:, ::-1]))
            continue
        G_row = np.zeros((1, 2*n_tau_half + 1), dtype=complex)
        for jj, j in enumerate(_AXES):
            psi_j_t2 = t2_wfs_by_j[j][it2]
            for kk, k in enumerate(_AXES):
                if jj == kk: continue # eps_jkl==0 for every l here
                branch = ops[k][site]*psi_j_t2
                for ll, l in enumerate(_AXES):
                    c = _EPS3[jj, kk, ll]
                    if c == 0.: continue
                    G_row[0, :] += c*np.array([b.dot(branch)
                                               for b in bra_G[l]])
        # exchange diagram (step 6): Gx(s,tau) = <psi_l(-s-tau)|Sk|psi_j(-s)>
        # at s = t2; the t2 grid is symmetric, so -s is the mirrored index
        mirror = n_t2 - 1 - it2
        kets = {(j, k): ops[k][site]*t2_wfs_by_j[j][mirror]
                for j in _AXES for k in _AXES if j != k}
        Gx_row = np.zeros((1, 2*n_tau_half + 1), dtype=complex)
        for ll, l in enumerate(_AXES):
            # checkpoints psi_l(-s+tau') for tau' on the tau grid; reversed,
            # entry n is psi_l(-s-tau_n) (the grid is symmetric)
            _, bras = _tdvp_trajectory(chain, Hop, t2_wfs_by_j[l][mirror],
                                       dtau, n_tau_half, t0=t2_times[l][mirror])
            bras = bras[::-1]
            for jj, j in enumerate(_AXES):
                for kk, k in enumerate(_AXES):
                    c = _EPS3[jj, kk, ll]
                    if c == 0.: continue
                    Gx_row[0, :] += c*np.array([b.dot(kets[(j, k)])
                                                for b in bras])
        done.append((G_row, Gx_row))
        yield np.array([t2]), tau_grid_row, G_row, Gx_row


def _grid_step(x, name):
    """A time step as a positive finite float (an int dt2 stays an int
    array otherwise, and the half weight of the end points cannot be cast)."""
    try:
        x = float(x)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a positive number, got {x!r}")
    if not (np.isfinite(x) and x > 0.):
        raise ValueError(f"{name} must be a positive number, got {x!r}")
    return x


def _grid_half_width(n, name):
    """A half-width as a positive integer; checked before any TDVP step."""
    if isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)):
        if isinstance(n, (float, np.floating)) and float(n).is_integer():
            n = int(n)
        else:
            raise ValueError(f"{name} must be a positive integer, got {n!r}")
    if n < 1:
        raise ValueError(f"{name} must be a positive integer, got {n!r}")
    return int(n)


def two_time_kondo_term_dmrg(chain, site, eVs, omega0=20e-3, Gamma0=5e-6,
                              dt2=None, n_t2_half=None, dtau=None,
                              n_tau_half=None):
    """DMRG counterpart of edtwotimeref.two_time_kondo_term_ed -- see
    this module's docstring for the algorithm and its validation status.

    dt2/n_t2_half and dtau/n_tau_half set the (uniform) time grids in
    each leg and have no default (all four required): see twotime.py's
    module docstring for the resolution/range requirements (K_F needs t2
    spacing finer than 1/omega0 and a range wider than several/Gamma0).
    The Hilbert-transform-based Theta0 filter is NOT as forgiving about
    dtau/n_tau_half as this docstring used to claim: measured directly on
    a pure exponential, its error near a threshold (eV ~ eps_f, where the
    step it is reproducing is discontinuous) is O(0.2-0.7) on a unit step
    for the small grids these examples use, and it is *non-monotone* in
    the tau window width -- widening the window while keeping the point
    count fixed can make it substantially worse. Treat any coarse-grid
    result as indicative only, and converge dtau/n_tau_half explicitly
    against edtwotimeref.py before trusting numbers near a threshold.
    There is no numeric default that is both
    correct and practical to pick automatically: a grid fine/wide enough
    to actually resolve the default omega0/Gamma0 (e.g. dt2 ~ 1/omega0,
    t2 range ~ 25/Gamma0) needs order 10^5-10^6 t2 checkpoints, each its
    own real TDVP trajectory -- computationally infeasible as a silent
    default -- while a small, fast default (e.g. the flat dt2=1.0,
    n_t2_half=200 tried initially) is wildly under-resolved for those
    same omega0/Gamma0 and returns a finite but silently, badly wrong
    result instead of erroring (confirmed directly). Pick values
    deliberately for your own omega0/Gamma0 and desired accuracy/cost
    tradeoff instead (the tests in
    test_kondo_spectrum_dmrgtwotime.py use dt2=25./Gamma0/n_t2_half with
    n_t2_half=10 and dtau=(2*pi/2e-5)/n_tau_half with n_tau_half=15 as a
    small, fast, deliberately-coarse example -- not a recommended
    production resolution). Take one of the two steps an integer multiple
    of the other: the whole grid then comes from one trajectory per spin
    component (_one_trajectory_grid), with far fewer TDVP steps."""
    if dt2 is None or n_t2_half is None or dtau is None or n_tau_half is None:
        raise ValueError(
            "dt2, n_t2_half, dtau, n_tau_half must all be given "
            "explicitly: no default grid is both correct and practical "
            "for arbitrary omega0/Gamma0 -- see this function's own "
            "docstring")
    dt2, dtau = _grid_step(dt2, "dt2"), _grid_step(dtau, "dtau")
    n_t2_half = _grid_half_width(n_t2_half, "n_t2_half")
    n_tau_half = _grid_half_width(n_tau_half, "n_tau_half")
    def batches():
        for t2_chunk, _tau_row, G_chunk, Gx_chunk in _levi_civita_coeff_G_batches_dmrg(
                chain, site, dt2, n_t2_half, dtau, n_tau_half):
            yield t2_chunk, G_chunk, Gx_chunk

    # kondo_term_from_two_time only needs t2_grid/tau_grid for their
    # spacing (dt2/dtau) and midpoint check, both fully determined by the
    # step sizes and half-widths -- no need to wait for the actual
    # trajectory output to build them
    t2_grid = dt2*np.arange(-n_t2_half, n_t2_half + 1)
    tau_grid = dtau*np.arange(-n_tau_half, n_tau_half + 1)
    from .conductance import distinct_energies # numba, kept off the import
    # both tunneling directions are summed, so the term is even in eV
    v, inverse = distinct_energies(np.abs(np.atleast_1d(np.asarray(eVs, dtype=float))))
    return kondo_term_from_two_time(t2_grid, tau_grid, batches(), v,
                                     omega0, Gamma0)[inverse]
