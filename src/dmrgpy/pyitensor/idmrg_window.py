"""Heterogeneous, infinite-boundary-condition (IBC) window construction for
iDMRG (pyitensor backend), following Binder and Barthel,
"Infinite boundary conditions for response functions and limit cycles in
iDMRG" (arXiv:1804.09163), Sec. V.1.

The paper's method computes real-time dynamical correlators of an infinite
chain by (1) freezing a uniform iMPS ground state everywhere except a
finite window of `n_window` unit cells, (2) capping the two window edges
with "the Hamiltonian terms outside the window, projected onto the reduced
D-dimensional Hilbert space of the left/right block", and (3) perturbing
and time-evolving only the window.

The key realization this module relies on: an ordinary iDMRG growth
environment (idmrg.py's own HL/HR, accumulated every macro-iteration) *is
already* exactly that projection -- no new environment solve is needed, only
plumbing to reuse it. `pyitensor/idmrg.py`'s `idmrg_ground_state` was
extended (see its own `env_window_boundary` comment and IDMRGResult's own
docstring) to snapshot HL/HR (and the automaton tensors W_bulk) as they
stood *entering* the last macro-iteration -- precisely the snapshot whose
own bond Indices match the *returned* U_list's own edge bonds (U_list[0]'s
left bond and U_list[n_uc-1]'s right bond respectively), so a window can be
built and capped with zero further approximation beyond what iDMRG's own
convergence already assumes for U_list itself.

This module builds and validates the capped window: an explicit, finite
`mpscontainer.MPS`/`MPO` pair (so `.A(i)`/`.length()`/etc. all work
normally), with two extra environment tensors (`.env_HL`/`.env_HR`) that
must cap its two open ends. Environment extension *through* the window
deliberately reuses idmrg.py's own explicit-Index `_extend_HL`/`_extend_HR`
(see `_extend_through_left`/`_extend_through_right` below) rather than
dmrg.py's generic, `_Chain`/`_link_at`-based `_extend_left`/`_extend_right`:
the latter infers a site's left/right Link purely by looking for a
same-Index neighbor in the *chain itself* (`_link_at`), which is correct
for an ordinary finite chain (whose two boundary sites truly have no
further leg at all, see mpscontainer.py's own docstring) but wrong here --
the window's own edge sites *do* carry one more leg each (the one
connecting to `env_HL`/`env_HR`, tensors that live outside the `_Chain`
object entirely), which `_link_at` cannot see and would silently treat as
absent. idmrg.py's own extend functions take the relevant Index objects
explicitly instead of inferring them, exactly sidestepping this -- fully
consistent, since the window's MPS/MPO tensors are themselves built (via
`_tile_periodic`) with the exact same per-site tensor shape idmrg.py's own
growth loop already uses.

`window_energy_density` is the sanity check that validates the static
construction: the window's own marginal energy density (a finite
difference between two window sizes -- see its own docstring for why not
the absolute total directly), computed via idmrg.py's independent
`_extend_HL`/`_extend_HR` code (not `idmrg_ground_state`'s own internal
accumulation this snapshot was taken from), must reproduce `result.e0`,
and must do so *without* the boundary contamination an ordinary
open-boundary window (`infinitechain.py`'s
`kpm_finite`/`_window_hamiltonian`) suffers from regardless of how large
`n_window` is.

== Real-time evolution of the window (Sec. V.1 steps 3-4 of the paper) ==

`window_tdvp_step` two-site-TDVP-evolves a window in place, exactly
mirroring `tdvp.py`'s own `tdvp_step` (a left-to-right half-sweep by dt/2,
then a right-to-left half-sweep by another dt/2) -- but `tdvp.py`'s own
sweep functions cannot be reused directly: they build each bond's local
effective Hamiltonian (`dmrg.py`'s `two_site_heff`/`one_site_heff`) and
environments (`_all_left_environments`/`_all_right_environments`,
`_extend_left`/`_extend_right`) via `mpsalgebra.py`'s `_link_at`, which
finds a site's left/right Link purely by looking for a same-Index
*neighbor in the chain itself* -- correct for an ordinary finite chain
(whose two boundary sites truly have no further leg, see
`mpscontainer.py`'s own docstring) but wrong for a window, whose edge
sites *do* carry one more leg each (connecting to `env_HL`/`env_HR`,
tensors outside the `_Chain` object entirely) that `_link_at` cannot see.
Confirmed directly: passing a window straight through `tdvp.py`'s own
sweep functions silently mis-contracts the bra/ket legs at the window's
own edge sites instead of raising.

The fix is not just a different environment seed (as `window_total_energy`
already needed): a window's own edge sites, unlike an ordinary chain's,
*always* have both a left and a right Link (`env_HL_ket`/`env_HR_ket` are
real Indices, never absent) -- so this module's own
`_window_two_site_heff`/`_window_one_site_heff` read a site's left/right
Link directly off its own tensor (`ket.A(i).inds[0]`/`.inds[-1]`, always
present, no `None`-guard needed) instead of via `_link_at`, and
`_all_left_environments_window`/`_all_right_environments_window` build
environments via idmrg.py's own explicit-Index `_extend_HL`/`_extend_HR`
(seeded from `window.env_HL`/`window.env_HR` at the two ends) rather than
`dmrg.py`'s `_link_at`-based ones. `tdvp.py`'s own `_lanczos_expm_multiply`
(a pure Krylov-propagator numerical primitive, chain-structure-agnostic)
and `svd.py`'s `svd` are reused unchanged; only the chain-structure-aware
pieces are window-specific.

`apply_local_operator`/`local_expectation` add the perturbation and
readout primitives (Sec. V.1 step 3). `local_expectation` needed its own
real fix, distinct from the TDVP one above: a plain observable's own
boundary weighting is *not* symmetric between the window's two ends,
because `U_list` is left-canonical -- see its own docstring.

== Shifted overlaps, S(x,t) (Sec. V.1 step 5, simplified to t1=0) ==

`dynamical_correlator_td`/`snapshot_correlator` reconstruct
`S(x,t)=<psi|A_x e^{-iHt}B_0|psi>` for *every* `x` from a *single* window
evolution (the paper's own headline efficiency result), by inserting
operator `A` directly into the *bra* side of the overlap at the shifted
absolute position `center+x`, rather than perturbing a second,
independently-evolved window and shifting one relative to the other
(mathematically equivalent for the `t1=0` case implemented here -- the
bra side is just the plain, un-evolved ground state, so there is nothing
to "evolve" on that side at all). `_padded_arrays` extends whichever
side's explicit tensor list falls short of `center+x` with more
(unevolved) `U_list` copies -- valid because, outside each window's own
causal cone, its tensors already equal `U_list` exactly. This is a
*simplification* of the paper's own Eq. 7 (which evolves a second window
backward by `t1` too, doubling the accessible total time for the same
TDVP cost) -- `dynamical_correlator_td`'s own docstring has the full
scope note. `_close_array_chain` is a plain-NumPy chain contraction
(mirroring idmrg.py's own `_transfer_matrices`/`_apply_transfer` style)
shared by `local_expectation` and this overlap machinery, since two
independently time-evolved chains have no shared ITensor Index
bookkeeping to exploit anyway."""

import numpy as np

from . import idmrg as _idmrg_mod
from . import kernels
from .index import Index
from .mpscontainer import MPO, MPS
from .sites.base import is_fermionic
from .svd import qr_split, svd
from .tdvp import _lanczos_expm_multiply
from .tensor import ITensor


def _window_cell(result):
    """(tensors, n_cell) that a window must tile: `IDMRGResult.cell_raw`,
    the gauge-consistent theta cell *before* re-gauging.

    This module used to tile `result.U_list`, which is wrong for the same
    reason idmrg.py's static observables stopped tiling it: `U_list` chains
    one left-canonical factor per micro-step, so its two ends live in bond
    bases minted by *different* micro-steps and every copy boundary in a
    multi-copy window silently identifies them. Measured on gapped TFIM,
    `window_energy_density` reproduced `e0` to only 2.2e-4..9.5e-3 that way,
    saturating in `n_window` (a gauge error, not a window-size effect);
    tiling the cell gives 1e-14..6e-13.

    `cell_raw` rather than `cell_list` specifically: theta's own outer legs
    ARE `env_HL_ket`/`env_HR_ket` (the environment snapshot is taken
    entering the very micro-step theta is solved at, see idmrg.py's
    `env_window_boundary`), so the raw cell attaches to this module's
    environment caps exactly, with no assumption at all. `cell_list`'s
    re-gauging is precisely what destroys that correspondence. The two are
    the same state (cross-checked: both give the energy density to
    1e-10..1e-15 through the static path, at equal bond dimension), so
    nothing is given up by using the raw form here.

    The cell is always 2 sites; cell position k carries sublattice
    `k % result.n_uc`, so every `(site-1) % n_uc` sublattice lookup
    elsewhere in this module stays correct. What changes is that a window's
    tiling unit is the *cell*, not the unit cell -- which only matters for
    n_uc=1, where one cell is two unit cells."""
    cell = getattr(result, "cell_raw", None)
    if cell is None:
        raise RuntimeError(
            "idmrg_window: result has no cell_raw -- idmrg_ground_state must "
            "complete at least one full macro-iteration first")
    return cell, len(cell)


def _tile_periodic(tensors_uc, boundary_left, boundary_right, n_window):
    """`n_window` periodic repeats of `tensors_uc` (a length-n_uc list of
    rank>=3 ITensors, each shaped (left Link, ...middle legs..., right
    Link), with consecutive tensors already sharing Link identity within
    one "natural" copy -- true of both idmrg.py's own U_list (built within
    a single macro-iteration's own sweep, see idmrg_ground_state's own
    comments) and W_bulk (built directly with shared boundary_idx Indices,
    see _build_periodic_mpo's own docstring)), returned as a flat length-
    n_window*len(tensors_uc) list.

    Every copy boundary (including the very first tensor's own left leg and
    the very last tensor's own right leg) gets an explicitly assigned Link
    Index rather than reusing `tensors_uc`'s own natural (period-n_uc,
    reused-by-identity-across-copies) boundary Indices -- reusing those
    directly across repeats would silently alias non-adjacent window sites
    onto the same Index object, exactly the class of bug idmrg.py's own
    `_relabel_pos`/`_project_channel` docstrings warn about at length.
    `boundary_left`/`boundary_right` are used as-is for the window's own
    two open ends (so they attach directly to whatever environment cap the
    caller supplies, e.g. IDMRGResult's env_HL_ket/env_HR_ket or
    env_HL_mpo/env_HR_mpo) -- every other copy-to-copy cut is a freshly
    minted Index (`.sim()` of the corresponding natural boundary Index, so
    the dimension is right by construction)."""
    n_uc = len(tensors_uc)
    out = []
    left_bound = boundary_left
    for c in range(n_window):
        last_copy = (c == n_window - 1)
        internal = [tensors_uc[p].inds[-1].sim() for p in range(n_uc - 1)]
        right_bound = boundary_right if last_copy else tensors_uc[-1].inds[-1].sim()
        legs_left = [left_bound] + internal
        legs_right = internal + [right_bound]
        for p in range(n_uc):
            T = tensors_uc[p]
            new_inds = (legs_left[p],) + T.inds[1:-1] + (legs_right[p],)
            out.append(ITensor(new_inds, T.array))
        left_bound = right_bound
    return out


def _refresh_physical_legs(ket_tensors, mpo_tensors):
    """Mint a fresh, distinct physical Index for every window position,
    relabeling `ket_tensors[i]`'s single Site leg and `mpo_tensors[i]`'s
    matching unprimed/primed pair together (so ket and MPO still agree,
    site by site).

    `_tile_periodic` deliberately reuses the *same* physical Index across
    every copy of a given sublattice position (matching idmrg.py's own
    convention, e.g. `grow_by_mpo`'s own requirement that `W_bulk[p]`'s
    physical Index literally *be* `U_list[p]`'s own) -- safe there because
    nothing in idmrg.py's own machinery ever multiplies two same-position
    tensors together directly (each site's physical leg only ever meets
    its own W tensor at that same site, one site at a time via
    `_extend_HL`/`_extend_HR`). This module's own window TDVP machinery
    does not have that luxury: `_window_two_site_heff`'s `Ti * Tj` directly
    multiplies two *adjacent* window sites together -- for `n_uc=1` (every
    window site shares the identical physical Index, since there is only
    one sublattice position), this silently auto-contracts what should be
    two independent sites' physical legs into one, instead of keeping them
    as the two separate legs a genuine 2-site tensor needs. Confirmed
    directly: an n_uc=1 window's very first two-site TDVP step raised
    `transpose_to: ... is not a permutation of ...` before this fix --
    exactly the collision idmrg.py's own `_fresh_physical_copy` exists to
    avoid for its analogous p_L==p_R micro-step."""
    new_ket, new_mpo = [], []
    for U, W in zip(ket_tensors, mpo_tensors):
        old_phys = next(ind for ind in U.inds if ind.hastags("Site") and ind.plev == 0)
        new_phys = old_phys.sim()
        new_phys_p = new_phys.prime(1)
        U_inds = tuple(new_phys if ind == old_phys else ind for ind in U.inds)
        W_inds = tuple(
            new_phys if (ind.hastags("Site") and ind.plev == 0) else
            (new_phys_p if (ind.hastags("Site") and ind.plev == 1) else ind)
            for ind in W.inds)
        new_ket.append(ITensor(U_inds, U.array))
        new_mpo.append(ITensor(W_inds, W.array))
    return new_ket, new_mpo


class IBCWindow:
    """A finite, `n_window*n_uc`-site MPS (`.mps`) and matching MPO
    (`.mpo`) -- both ordinary `mpscontainer` chains (`.A(i)`/`.length()`/
    etc. all work normally) -- plus the converged environment caps
    (`.env_HL`/`.env_HL_bra` on the left, `.env_HR`/`.env_HR_bra` on the
    right) that must seed environment extension *through* this window for
    every subsequent computation (ground-state energy, perturbation, TDVP
    evolution, ...) to see the correct infinite-boundary physics. That
    extension needs idmrg.py's own explicit-Index `_extend_HL`/`_extend_HR`
    (see `_extend_through_left`/`_extend_through_right` below and this
    module's own docstring) -- *not* dmrg.py's/tdvp.py's generic
    `_Chain`/`_link_at`-based environment machinery, which cannot see the
    window's own edge sites' extra leg (the one connecting to `env_HL`/
    `env_HR`) and would silently mis-contract it. Not meant to be
    constructed directly -- see `build_window`."""

    def __init__(self, mps, mpo, env_HL, env_HL_bra, env_HR, env_HR_bra, n_uc, n_window):
        self.mps = mps
        self.mpo = mpo
        self.env_HL = env_HL
        self.env_HL_bra = env_HL_bra
        self.env_HR = env_HR
        self.env_HR_bra = env_HR_bra
        self.n_uc = n_uc
        self.n_window = n_window
        # Whether the operators `apply_local_operator` perturbed this window
        # with are parity-odd in total, i.e. whether a Jordan-Wigner string
        # is open across the window's left edge. Then `env_HL` is the left
        # block conjugated by its parity (see `apply_local_operator`), and
        # `snapshot_correlator` continues the string into the frozen left
        # pad for a measurement site left of the window. False until
        # perturbed.
        self.op_ket_fermionic = False


def _realized_window(result, n_window):
    """The unit cells of the window that `build_window` makes for `n_window`"""
    per_cell = _window_cell(result)[1] // result.n_uc
    return -(-n_window // per_cell) * per_cell


def build_window(result, n_window):
    """Build an `n_window`-unit-cell IBCWindow from a converged
    `pyitensor.idmrg.IDMRGResult` (`itensor_version="python"` only --
    `result.U_list`/`result.W_bulk`/`result.env_*` are all pyitensor-only
    objects).

    `n_window` should be chosen large enough that the causal cone of
    whatever perturbation/time-evolution is later applied at the window's
    center never reaches its two open ends within the simulated time --
    same convergence caveat as `infinitechain.py`'s `kpm_finite` own
    `n_window` (check by increasing it and confirming results stop
    changing), except here the two ends are physically correct (IBC-capped,
    see this module's own docstring) rather than open-boundary artifacts,
    so a *much* smaller margin should suffice in practice than an
    open-boundary window of comparable accuracy would need.

    The window is the state in the orthonormal bases of the two frozen
    blocks, the bases `env_HL`/`env_HR` are written in. The tiled cell is
    left-canonical and ends in `lambda_o^-1`, so the last tensor carries the
    Schmidt matrix of the right bond, `_IWEnv.Y`, and the window comes back
    with its orthogonality center on site 1. Without the two the tiled
    tensors are not an eigenstate of the capped Hamiltonian, and the first
    TDVP splits truncate values that are not Schmidt values."""
    if n_window < 1:
        raise ValueError("build_window: n_window must be >= 1")
    if result.env_HL_ket is None or result.env_HR_ket is None:
        raise RuntimeError(
            "build_window: result has no converged environment snapshot "
            "(env_HL/env_HR) to cap a window with -- idmrg_ground_state "
            "must complete at least one full macro-iteration first (always "
            "true given maxiter>=2 is already enforced there, so this "
            "should not happen in practice)")
    if False:
        # Tiling more than one copy requires U_list[n_uc-1]'s own right bond
        # to be reused (via a fresh Index of the same dimension, see
        # _tile_periodic) as U_list[0]'s own left bond in the next copy --
        # physically the *same* recurring cut of a truly periodic MPS, and
        # equal by construction for a genuinely self-consistent, converged
        # unit cell (the same equality _transfer_matrices/_compose already
        # rely on for the wraparound bond in onsite_expectation/
        # two_point_correlator). A mismatch here means U_list has not
        # actually settled into a self-consistent, translationally-
        # invariant state yet (bond dimension hasn't uniformly saturated
        # across the periodic boundary) -- confirmed directly: this can
        # happen even when idmrg_ground_state reports .converged=True
        # (a pure energy-density criterion) with a less-than-excellent
        # .state_overlap, exactly the gap IDMRGResult.state_overlap's own
        # docstring warns about. Check state_overlap and/or increase
        # maxiter/niter/maxm rather than treat this as a bug in this
        # module.
        raise RuntimeError(
            "build_window: U_list[-1]'s own right-bond dimension ({}) "
            "does not match U_list[0]'s own left-bond dimension ({}) -- "
            "a multi-copy window needs these to agree (see this "
            "function's own comment). This means the converged unit cell "
            "is not yet self-consistent across its own periodic boundary "
            "(check result.state_overlap, or increase maxiter/niter/maxm) "
            "-- not a bug in idmrg_window.py itself.".format(
                result.U_list[-1].inds[-1].dim, result.U_list[0].inds[0].dim))
    cell, n_cell = _window_cell(result)
    n_uc = result.n_uc
    # `n_window` counts unit cells, but the tiling unit is the cell
    # (`_window_cell`), which is `n_cell // n_uc` unit cells long -- 1 for
    # n_uc=2 (nothing changes), 2 for n_uc=1. Round the copy count up so the
    # realized window is never smaller than the caller asked for, and record
    # the realized size in unit cells so every downstream site/sublattice
    # computation stays exact.
    realized_n_window = _realized_window(result, n_window)
    n_copies = realized_n_window * n_uc // n_cell
    W_tiled = [result.W_bulk[k % n_uc] for k in range(n_cell)]
    ket_tensors = _tile_periodic(cell, result.env_HL_ket,
                                  result.env_HR_ket, n_copies)
    mpo_tensors = _tile_periodic(W_tiled, result.env_HL_mpo,
                                  result.env_HR_mpo, n_copies)
    ket_tensors, mpo_tensors = _refresh_physical_legs(ket_tensors, mpo_tensors)
    last = ket_tensors[-1]
    ket_tensors[-1] = ITensor(last.inds, np.tensordot(
        last.array, _window_env(result).Y, axes=([2], [0])))
    mps = MPS(ket_tensors)
    mps.center = None
    mpo = MPO(mpo_tensors)
    mpo.center = None
    window = IBCWindow(mps, mpo, result.env_HL, result.env_HL_bra,
                        result.env_HR, result.env_HR_bra, n_uc,
                        realized_n_window)
    _center_on_site_one(window)
    return window


def _center_on_site_one(window):
    """Bring the window to its orthogonality center on site 1: sites n..2
    are made right-orthonormal by QR, right to left, and nothing is
    truncated. The right leg of the window is the basis of the frozen right
    block, which is orthonormal, so the tensors right of a bond then span an
    orthonormal basis, as the two-site splits and the local exponentials of
    `window_tdvp_step` assume."""
    ket = window.mps
    for i in range(ket.length(), 1, -1):
        T = ket.A(i)
        R, Q, bond = qr_split(T, [T.inds[0]], orthonormal="right")
        ket.set_A(i, Q)
        P = ket.A(i - 1)
        ket.set_A(i - 1, ITensor(P.inds[:-1] + (bond,), np.tensordot(
            P.array, R.array, axes=([P.array.ndim - 1], [0]))))
    ket.center = 1


def _extend_through_left(window, up_to_site):
    """(HL, HL_bra) after extending window.env_HL through window sites
    1..up_to_site (inclusive), via idmrg.py's own explicit-Index
    `_extend_HL` (see this module's own docstring for why, not dmrg.py's
    `_extend_left`). Each site's own "old" (already-part-of-HL) ket leg and
    "new" (freshly dangling) ket leg are read directly off the window's own
    tensors -- known exactly, by construction (`_tile_periodic`), rather
    than inferred via any chain-boundary lookup."""
    ket, mpo = window.mps, window.mpo
    HL, HL_bra = window.env_HL, window.env_HL_bra
    left_ket_old = ket.A(1).inds[0]  # == window.env_HL's own ket leg
    for i in range(1, up_to_site + 1):
        U, W_p = ket.A(i), mpo.A(i)
        right_ket_new = U.inds[-1]
        HL, HL_bra = _idmrg_mod._extend_HL(HL, HL_bra, W_p, U, left_ket_old, right_ket_new)
        left_ket_old = right_ket_new
    return HL, HL_bra


def _extend_through_right(window, down_to_site):
    """Mirror of `_extend_through_left`: (HR, HR_bra) after extending
    window.env_HR through window sites n..down_to_site (inclusive, sweeping
    right to left), via idmrg.py's own `_extend_HR`."""
    ket, mpo = window.mps, window.mpo
    n = ket.length()
    HR, HR_bra = window.env_HR, window.env_HR_bra
    right_ket_old = ket.A(n).inds[-1]  # == window.env_HR's own ket leg
    for i in range(n, down_to_site - 1, -1):
        V, W_p = ket.A(i), mpo.A(i)
        left_ket_new = V.inds[0]
        HR, HR_bra = _idmrg_mod._extend_HR(HR, HR_bra, W_p, V, right_ket_old, left_ket_new)
        right_ket_old = left_ket_new
    return HR, HR_bra


def _relabel_index(T, old_ind, new_ind):
    """T with every occurrence of `old_ind` (matched by identity+prime
    level) replaced by `new_ind`. Safe here via plain identity matching
    (unlike idmrg.py's own positional `_relabel_pos`): every leg this
    module ever relabels is guaranteed distinct within its own tensor,
    since window tensors are always built with fresh per-copy Link legs
    (see `_tile_periodic`) rather than idmrg.py's own automaton tensors,
    which can have identical left/right legs for small n_uc."""
    new_inds = tuple(new_ind if ind == old_ind else ind for ind in T.inds)
    return ITensor(new_inds, T.array)


def window_norm_squared(window):
    """`<window|window>` with both boundary bonds left free, i.e. capped
    with the identity on `env_HL_ket`/`env_HR_ket` -- the correct
    denominator for `window_total_energy`'s Rayleigh quotient.

    This used to be shortcut to `dim(env_HR_ket)`, which is what the chain
    collapses to when *every* window tensor is exactly left-canonical (each
    site's isometry property contracts away in turn, leaving only the last
    dangling bond's dimension). That is true of `IDMRGResult.U_list`, which
    is built from svd()'s own U factors, but it is not true in general --
    notably not of `IDMRGResult.cell_raw`, whose second tensor
    `S.V.lambda_o^{-1}` is only approximately an isometry. Feeding such a
    window through the shortcut silently normalizes by the wrong number and
    reports an energy density *below* the true `e0` (measured at -2.5e-3
    against an `e0` the same state reproduces to 1e-10 through the static
    transfer-matrix path -- a variational impossibility, which is what
    identified the normalization rather than the state as the culprit).

    Computing the contraction costs one pass over the window and reproduces
    the old shortcut to machine precision whenever the shortcut was
    valid."""
    n = window.mps.length()
    l = None
    for i in range(1, n + 1):
        T = window.mps.A(i)
        if len(T.inds) != 3:
            raise RuntimeError(
                "window_norm_squared: window site {} has {} legs, expected "
                "3 (left Link, Site, right Link)".format(i, len(T.inds)))
        arr = T.array
        if l is None:
            l = np.eye(arr.shape[0], dtype=complex)
        l = np.einsum('lL,lpr,LpR->rR', l, arr, np.conj(arr), optimize=True)
    return float(np.trace(l).real)


def window_total_energy(window):
    """Total (unnormalized-by-site-count) energy of the capped window,
    computed via idmrg.py's own independent `_extend_HL` code (called fresh
    here through the *whole* window, not reusing whatever accumulation
    `idmrg_ground_state` itself produced this snapshot from) -- a genuine
    cross-check of the whole construction (Index plumbing included), not a
    tautological re-derivation.

    This is *not* simply `e0 * (number of window sites)`, for two reasons,
    both confirmed directly (an earlier version of this function skipped
    both and reported energies off by 2-3 orders of magnitude for a
    Heisenberg test case -- e.g. -1014 instead of an expected ~-8.4 for a
    19-site configuration):

    1. `<window|window>` (using env_HL/env_HR and the window's own tensors
       exactly as built, with *both* env_HL_ket and env_HR_ket left as
       free/dangling legs rather than contracted against any specific
       boundary vector) is *not* 1 -- this function divides by it, matching
       a Rayleigh-quotient convention (confirmed numerically: matches an
       independent Lanczos-Rayleigh-quotient computation using the exact
       same env_HL/env_HR/W_pL/W_pR to machine precision). It is computed
       by `window_norm_squared`; it used to be shortcut to
       `dim(env_HR_ket)`, which is only correct for an exactly
       left-canonical window -- see that function's own docstring.
    2. Even after that fix, the *absolute* total still includes whatever
       (large, `n_window`-independent) energy env_HL/env_HR themselves
       represent from every macro-iteration already absorbed before the
       snapshot -- so comparing this total directly against `e0` on its
       own needs a difference between two window sizes (see
       `window_energy_density`). That said, the *absolute* value returned
       here is still directly useful on its own as a fixed-`n_window`
       baseline: `window_tdvp_step`'s own `eshift` fix (see its own
       docstring) uses `window_total_energy(window_B)` exactly this way,
       measured once at a single, fixed `n_window` and held constant for
       the whole subsequent evolution -- what's not meaningful is
       comparing this absolute value *across different `n_window`* (or
       against `e0`) without first differencing, not using it as-is at a
       single, fixed window.

    3. **The closure this uses is not the one a correlator measures
       through**, and that mismatch is real, not academic. Here the
       window's two dangling boundary legs (env_HL_ket, env_HR_ket) are
       *traced* -- identity weight on both sides. `snapshot_correlator`
       instead closes them the way `local_expectation`'s own docstring
       explains a physical expectation value must be closed: identity on
       the left (correct for a left-canonical `U_list`) but the dominant
       right transfer-matrix fixed point `rho` on the right. The two
       closings see different energies, so the `eshift` measured here
       cancels the evolution's global phase *only* for the trace closure.
       Confirmed directly on a dimerized spinless-fermion chain: the
       unperturbed window's own `<psi|psi(t)>` stayed at arg = -0.0014 rad
       at t=0.4 through `inner()` (the trace closure) while the same state
       measured through `snapshot_correlator` (the fixed-point closure)
       rotated at 3.21 rad per unit time and grew to |.| = 1.05. That
       spurious factor multiplied every `S(x,t)` this module produced, for
       every operator -- spin included: it is a large part of what
       `tests/test_idmrg_window_free_fermion.py`'s own
       `test_dynamical_correlator_td_matches_dimerized_free_fermion` used
       to absorb as a ~0.07 "iDMRG convergence residual" (spin drift
       ~1.6 rad/t x t=0.2 x |S|~0.25 ~ 0.08 -- the arithmetic matches its
       own observed number). `dynamical_correlator_td` now cancels it
       exactly by dividing by the vacuum amplitude (see its own
       docstring), so this function is left alone: its value no longer
       needs to be the "right" energy for any particular closure, only a
       fixed constant shared by both branches, and it has another caller
       (`window_energy_density`) that wants exactly this convention.

       Those numbers are of a window without the Schmidt matrix of its
       right bond. `build_window` puts it on the last tensor, and the trace
       over the right leg is then the weighting by the right fixed point:
       this function returns the Rayleigh quotient of the state that
       `window_tdvp_step` evolves, and the mismatch is gone up to the
       left cap (identity here, the left fixed point of the cell in a
       correlator)."""
    n = window.mps.length()
    L, Lbra = _extend_through_left(window, n)
    # L's three dangling legs are (Lbra [a fresh bra-side mint from this
    # very last extension], env_HR_ket, env_HR_mpo) -- the ket/mpo legs
    # already match window.env_HR's own by construction (the window's last
    # site's own right legs *are* env_HR_ket/env_HR_mpo, see
    # _tile_periodic/build_window), only the bra leg needs relabeling
    # before the two can be multiplied down to a bare scalar.
    env_HR_relabeled = _relabel_index(window.env_HR, window.env_HR_bra, Lbra)
    closed = L * env_HR_relabeled
    # <window|window>, computed rather than assumed -- see
    # window_norm_squared's own docstring for why the old
    # `dim(env_HR_ket)` shortcut is only valid for an exactly
    # left-canonical window.
    return closed.scalar().real / window_norm_squared(window)


def window_energy_density(result, n_window):
    """The marginal energy *density* of growing the window by one more unit
    cell -- `(window_total_energy(n_window+n_uc) -
    window_total_energy(n_window)) / n_uc` -- which should reproduce
    `result.e0` (to within iDMRG's own convergence tolerance), for *any*
    `n_window` -- unlike an open-boundary window
    (`infinitechain.py`'s `kpm_finite`), which only approaches `e0` in the
    large-`n_window` limit and never removes edge contamination entirely
    (see that module's own docstring).

    This finite difference (mirroring `idmrg_ground_state`'s own
    `density = (energy - prev_energy) / (2*n_uc)` diagnostic) is the
    well-posed sanity check for this construction, not
    `window_total_energy` alone: the latter's own large, env_HL/env_HR-
    derived baseline (see its own docstring) is a fixed, `n_window`-
    independent constant that this difference exactly cancels. Confirmed
    numerically against several gapped test models (n_uc=1 and n_uc=2):
    this reproduces `e0` to within iDMRG's own residual convergence error
    (state_overlap not exactly 1 -- typically a few percent at maxm~20-24,
    matching how far state_overlap itself is from 1), converging cleanly
    (no further drift) by n_window~3-4, while `window_total_energy` divided
    by site count alone drifts with no clear limit. A genuinely gapless or
    poorly-converged `result` (low `state_overlap`, e.g. n_uc=1 gapless
    models -- a documented, pre-existing iDMRG limitation, see
    `idmrg_warmstart_correlator_fix`-era notes) will *not* reproduce `e0`
    well here either, for the same underlying reason static correlators
    already carry that caveat -- check `result.state_overlap` first.

    `n_window` counts *unit-cell copies* (see `build_window`'s own
    docstring -- an IBCWindow has `n_window*n_uc` physical sites), so
    growing by exactly one more copy (`n_window + 1`, not `n_window +
    n_uc`) adds exactly `n_uc` physical sites -- matching the `n_uc`
    divisor below. An earlier version of this function used `n_window +
    n_uc` here, silently adding `n_uc` *copies* (`n_uc*n_uc` physical
    sites) while still dividing by only `n_uc` -- invisible for n_uc=1
    (where n_uc*n_uc==n_uc), but confirmed directly to inflate every n_uc=2
    result by *exactly* a factor of 2 (density -2.278 instead of -1.139 for
    an easy, cleanly-converged alternating-field test model -- an exact
    ratio, not convergence noise, which is what exposed this as a real
    off-by-n_uc bug rather than an iDMRG convergence limitation)."""
    _cell, n_cell = _window_cell(result)
    win_a = build_window(result, n_window)
    win_b = build_window(result, win_a.n_window + n_cell // result.n_uc)
    e_a = window_total_energy(win_a)
    e_b = window_total_energy(win_b)
    # divide by the number of physical sites actually added, which is one
    # tiling cell -- `build_window` rounds its `n_window` up to a whole
    # number of cells, so asking for `n_window + 1` would not reliably add
    # one cell when n_uc=1 (see `_window_cell`).
    added = win_b.mps.length() - win_a.mps.length()
    if added != n_cell:
        raise RuntimeError(
            "window_energy_density: expected one cell ({} sites) between the "
            "two windows, got {}".format(n_cell, added))
    return (e_b - e_a) / added


# -- real-time TDVP evolution of the window (Sec. V.1 steps 3-4) ----------

def _window_link_left(chain, i):
    """The Link Index at the left of `chain.A(i)` -- always present for a
    window's own tensors (unlike an ordinary open chain, whose site 1 has
    none, see mpscontainer.py's own docstring): a window's edge sites
    always carry env_HL_ket/env_HR_ket as a genuine leg. Read directly off
    the tensor rather than via mpsalgebra.py's `_link_at` (a same-Index
    neighbor lookup that would incorrectly return None at the window's own
    edges, see this module's own docstring)."""
    return chain.A(i).inds[0]


def _window_link_right(chain, i):
    """Mirror of `_window_link_left`."""
    return chain.A(i).inds[-1]


def _window_two_site_heff(L, Lbra, H, ket, i, R, Rbra):
    """Window analogue of dmrg.py's `two_site_heff`: the 2-site effective
    Hamiltonian at bond (i,i+1), built via the same shared
    `kernels.make_matvec` -- except the outer bond legs are always
    included (never `None`-guarded), since a window's own edge sites
    always carry a real Link (see this module's own docstring)."""
    Ti, Tj = ket.A(i), ket.A(i + 1)
    left_link = _window_link_left(ket, i)
    right_link = _window_link_right(ket, i + 1)
    s_i = next(ind for ind in Ti.inds if ind.hastags("Site"))
    s_j = next(ind for ind in Tj.inds if ind.hastags("Site"))

    order_in = [left_link, s_i, s_j, right_link]
    shape = tuple(ind.dim for ind in order_in)
    x0 = (Ti * Tj).transpose_to(order_in).reshape(-1)

    s_i_out, s_j_out = s_i.prime(1), s_j.prime(1)
    order_out = [Lbra, s_i_out, s_j_out, Rbra]
    H_i, H_j = H.A(i), H.A(i + 1)
    pieces = [p for p in (L, H_i, H_j, R) if p is not None]
    matvec = kernels.make_matvec(pieces, order_in, shape, order_out)

    return matvec, order_in, shape, x0


def _window_one_site_heff(L, Lbra, H, ket, i, R, Rbra):
    """Window analogue of dmrg.py's `one_site_heff` -- the "backward
    evolution" piece of two-site TDVP (see tdvp.py's own module docstring
    for why it's needed), see `_window_two_site_heff`'s own docstring for
    why the bond legs are never `None`-guarded here."""
    T = ket.A(i)
    left_link = _window_link_left(ket, i)
    right_link = _window_link_right(ket, i)
    s_i = next(ind for ind in T.inds if ind.hastags("Site"))

    order_in = [left_link, s_i, right_link]
    shape = tuple(ind.dim for ind in order_in)
    x0 = T.transpose_to(order_in).reshape(-1)

    s_i_out = s_i.prime(1)
    order_out = [Lbra, s_i_out, Rbra]
    H_i = H.A(i)
    pieces = [p for p in (L, H_i, R) if p is not None]
    matvec = kernels.make_matvec(pieces, order_in, shape, order_out)

    return matvec, order_in, shape, x0


def _all_left_environments_window(window):
    """{i: (L,Lbra)} for i=0..n-1 -- mirrors dmrg.py's own
    `_all_left_environments`'s indexing convention (env[i] = environment
    through site i, env[0] = the seed before any window site is absorbed)
    but built via idmrg.py's own explicit-Index `_extend_HL` (see this
    module's own docstring for why, not `_link_at`-based `_extend_left`),
    seeded from `window.env_HL`/`window.env_HL_bra` instead of the
    ordinary open-chain `(None, None)`. Used as the "before this
    half-sweep" static reference by `_half_sweep_rl_window` -- mirrors
    tdvp.py's own `_half_sweep_rl`, which likewise only ever needs the
    *other* side's environment precomputed, building its own side
    incrementally as the sweep progresses."""
    ket, H = window.mps, window.mpo
    n = ket.length()
    env = {0: (window.env_HL, window.env_HL_bra)}
    left_ket_old = ket.A(1).inds[0]
    for i in range(1, n):
        L_prev, Lbra_prev = env[i - 1]
        U, W_p = ket.A(i), H.A(i)
        right_ket_new = U.inds[-1]
        env[i] = _idmrg_mod._extend_HL(L_prev, Lbra_prev, W_p, U, left_ket_old, right_ket_new)
        left_ket_old = right_ket_new
    return env


def _all_right_environments_window(window):
    """Mirror of `_all_left_environments_window`: {i: (R,Rbra)} for
    i=n+1..2, seeded from `window.env_HR`/`window.env_HR_bra`. Used as the
    "before this half-sweep" static reference by `_half_sweep_lr_window`."""
    ket, H = window.mps, window.mpo
    n = ket.length()
    env = {n + 1: (window.env_HR, window.env_HR_bra)}
    right_ket_old = ket.A(n).inds[-1]
    for i in range(n, 1, -1):
        R_next, Rbra_next = env[i + 1]
        V, W_p = ket.A(i), H.A(i)
        left_ket_new = V.inds[0]
        env[i] = _idmrg_mod._extend_HR(R_next, Rbra_next, W_p, V, right_ket_old, left_ket_new)
        right_ket_old = left_ket_new
    return env


def _evolve_two_site_window(L, Lbra, H, ket, i, R, Rbra, tau, niter, eshift=0.0):
    """Forward (-i*tau) two-site evolution -- window analogue of tdvp.py's
    own `_evolve_two_site`, reusing its `_lanczos_expm_multiply` Krylov
    propagator unchanged (a pure numerical primitive, chain-structure-
    agnostic) against this module's own `_window_two_site_heff`.

    `eshift` subtracts a uniform constant from every local effective
    Hamiltonian before exponentiating -- see `window_tdvp_step`'s own
    docstring for why this is needed at all (window.env_HL/env_HR are not
    energy-baseline-subtracted, so Heff otherwise carries an arbitrary,
    macro-iteration-count-dependent additive constant)."""
    matvec, order_in, shape, x0 = _window_two_site_heff(L, Lbra, H, ket, i, R, Rbra)
    if eshift != 0.0:
        raw_matvec = matvec
        matvec = lambda v: raw_matvec(v) - eshift * v
    evolved = _lanczos_expm_multiply(matvec, x0, -1j * tau, niter=niter)
    return ITensor(tuple(order_in), evolved.reshape(shape))


def _evolve_one_site_window(L, Lbra, H, ket, i, R, Rbra, tau, niter, eshift=0.0):
    """Backward (+i*tau) one-site evolution -- window analogue of tdvp.py's
    own `_evolve_one_site`, see `_evolve_two_site_window`'s own docstring
    (including for `eshift`)."""
    matvec, order_in, shape, x0 = _window_one_site_heff(L, Lbra, H, ket, i, R, Rbra)
    if eshift != 0.0:
        raw_matvec = matvec
        matvec = lambda v: raw_matvec(v) - eshift * v
    evolved = _lanczos_expm_multiply(matvec, x0, 1j * tau, niter=niter)
    return ITensor(tuple(order_in), evolved.reshape(shape))


def _half_sweep_lr_window(window, tau, cutoff, maxdim, niter, eshift=0.0):
    """Window analogue of tdvp.py's own `_half_sweep_lr` -- identical
    algorithmic structure (forward-evolve each bond, SVD-split, backward-
    evolve the freshly-cut bond tensor before the next bond), built on
    this module's own window-aware environment/heff functions instead of
    tdvp.py's `_link_at`-based ones (see this module's own docstring for
    why those cannot be reused directly). One simplification unique to the
    explicit-Index approach: tdvp.py's own version must write a
    not-yet-evolved placeholder to site i+1 *before* calling `_extend_left`
    (which infers site i's own right leg via `_link_at`, needing site i+1
    to already carry a matching Link) -- `_extend_HL` here takes that leg
    as an explicit argument instead, so no placeholder write is needed.
    Mutates window.mps in place."""
    ket, H = window.mps, window.mpo
    n = ket.length()
    right_env = _all_right_environments_window(window)  # sites i+1..n+1, ket BEFORE this half-sweep
    left_env = {0: (window.env_HL, window.env_HL_bra)}
    left_ket_old = ket.A(1).inds[0]
    for i in range(1, n):
        L, Lbra = left_env[i - 1]
        R2, R2bra = right_env[i + 2]
        theta = _evolve_two_site_window(L, Lbra, H, ket, i, R2, R2bra, tau, niter, eshift=eshift)

        left_link = _window_link_left(ket, i)
        s_i = next(ind for ind in ket.A(i).inds if ind.hastags("Site"))
        U, S, V, spec = svd(theta, [left_link, s_i], cutoff=cutoff, maxdim=maxdim)
        ket.set_A(i, U)
        C = S * V
        ket.set_A(i + 1, C)

        right_ket_new = U.inds[-1]
        left_env[i] = _idmrg_mod._extend_HL(L, Lbra, H.A(i), U, left_ket_old, right_ket_new)
        left_ket_old = right_ket_new

        if i < n - 1:
            Lnew, Lnewbra = left_env[i]
            R2next, R2nextbra = right_env[i + 2]
            C_evolved = _evolve_one_site_window(Lnew, Lnewbra, H, ket, i + 1, R2next, R2nextbra, tau, niter, eshift=eshift)
            ket.set_A(i + 1, C_evolved)
    ket.center = n


def _half_sweep_rl_window(window, tau, cutoff, maxdim, niter, eshift=0.0):
    """Mirror of `_half_sweep_lr_window`, sweeping right to left -- window
    analogue of tdvp.py's own `_half_sweep_rl`."""
    ket, H = window.mps, window.mpo
    n = ket.length()
    left_env = _all_left_environments_window(window)  # sites 1..i-1, ket BEFORE this half-sweep
    right_env = {n + 1: (window.env_HR, window.env_HR_bra)}
    right_ket_old = ket.A(n).inds[-1]
    for i in range(n - 1, 0, -1):
        L2, L2bra = left_env[i - 1]
        R, Rbra = right_env[i + 2]
        theta = _evolve_two_site_window(L2, L2bra, H, ket, i, R, Rbra, tau, niter, eshift=eshift)

        right_link = _window_link_right(ket, i + 1)
        s_j = next(ind for ind in ket.A(i + 1).inds if ind.hastags("Site"))
        right_of_bond = [s_j, right_link]
        left_of_bond = [ind for ind in theta.inds if ind not in right_of_bond]
        U, S, V, spec = svd(theta, left_of_bond, cutoff=cutoff, maxdim=maxdim)
        ket.set_A(i + 1, V)
        C = U * S
        ket.set_A(i, C)

        left_ket_new = V.inds[0]
        right_env[i + 1] = _idmrg_mod._extend_HR(R, Rbra, H.A(i + 1), V, right_ket_old, left_ket_new)
        right_ket_old = left_ket_new

        if i > 1:
            L2prev, L2prevbra = left_env[i - 1]
            Rnew, Rnewbra = right_env[i + 1]
            C_evolved = _evolve_one_site_window(L2prev, L2prevbra, H, ket, i, Rnew, Rnewbra, tau, niter, eshift=eshift)
            ket.set_A(i, C_evolved)
    ket.center = 1


def window_tdvp_step(window, dt, cutoff, maxdim, niter=50, eshift=0.0):
    """One real-time step exp(-i*dt*H) on a capped window via two-site
    TDVP -- mirrors tdvp.py's own `tdvp_step` (a left-to-right half-sweep
    evolving by dt/2, then a right-to-left half-sweep by another dt/2),
    built on this module's own window-aware environment/heff functions
    (see this module's own docstring for why tdvp.py's own sweep functions
    cannot be reused directly on a window). Mutates window.mps in place.

    `eshift`: a constant subtracted from every local effective Hamiltonian
    before exponentiating (default 0.0, i.e. no shift, preserving prior
    behavior for direct callers). This isn't a novel choice -- it restores
    consistency with the rest of the codebase's own established real-time
    correlator convention: an ordinary finite chain's
    `mpscpp3/chain_session.h::quench_tdvp` explicitly computes `EGS =
    <wf0|H|wf0>` and evolves under `Hshift = H - EGS*Id` (never raw `H`),
    and `edtk/timedependent.py::evolution_DC` (the ED reference) does the
    same (`ht = Hop + e0[0]*Id` after finding `e0[0] = -E_ground` via
    `eigsh(-Hop,...)`) -- both because a finite Hamiltonian's own `EGS` is
    itself a fixed, reproducible number, so this shift is *usually*
    inconsequential to omit (see `snapshot_correlator`'s own docstring for
    that point). This module never had an analogous shift at all,
    silently relying on `window.env_HL`/`env_HR`'s own accumulated
    baseline standing in for it (see `window_total_energy`'s own
    docstring, point 2: they carry a large, `n_window`-independent
    constant left over from every macro-iteration already absorbed before
    the environment snapshot was taken, which varies run to run with
    iDMRG's own unseeded convergence path -- e.g. `maxiter`/`niter_done`
    -- even for the *same* physical, equally-converged ground state).
    Since this constant multiplies the identity on the window's own local
    Hilbert space at every bond (a standard property of a canonically
    consistent DMRG/TDVP environment: `<theta|Heff|theta>` reproduces the
    *total* energy of the whole capped window+environment system
    regardless of which bond `theta` sits at, so a fixed, bond-independent
    piece of that total simply rides along), TDVP evolution under the
    unshifted Heff produces a *global*, unphysical, run-dependent phase
    `exp(-i*const*t)` applied only to the evolved (perturbed) branch of
    `dynamical_correlator_td`'s own overlap -- confirmed directly: for the
    identical physical model (transverse-field Ising, field=1.4) with
    `window_total_energy` differing between -33 and -96 across three
    otherwise-equivalent iDMRG runs (same converged `e0` to 6 digits), the
    resulting `S(x=0,t)` trajectory came out essentially uncorrelated
    between runs (magnitude preserved at ~0.25, matching a pure-phase
    corruption), while multiplying by `exp(+i*window_total_energy*t)`
    post-hoc brought the two into agreement to ~2e-3 -- well within
    iDMRG's own convergence noise. `dynamical_correlator_td` passes
    `eshift=window_total_energy(window_B)` (measured once, on the
    unperturbed ground window, before `apply_local_operator`) to fix this
    at the source instead of relying on a post-hoc correction, which would
    accumulate its own numerical error over many time steps.

    The sweep starts from the orthogonality center on site 1, where
    `build_window`, `apply_local_operator` and the end of a step leave it;
    a window whose center is elsewhere or unknown is brought there
    first."""
    tau = dt / 2.0
    if window.mps.center != 1:
        _center_on_site_one(window)
    _half_sweep_lr_window(window, tau, cutoff, maxdim, niter, eshift=eshift)
    _half_sweep_rl_window(window, tau, cutoff, maxdim, niter, eshift=eshift)
    return window


def _apply_site_matrix(window, site, mat):
    """`mat` into window site `site`'s own physical axis, in place, in the
    `M[in,out]` contraction convention idmrg.py's own `_op_transfer` uses
    (`Aop[l,o,r] = sum_i M[i,o] A[l,i,r]`)."""
    T = window.mps.A(site)
    window.mps.set_A(site, ITensor(T.inds,
                                    np.einsum('io,lir->lor', mat, T.array)))
    window.mps.center = None  # a local operator is in general no isometry


def _mpo_bond_parities(result):
    """One sign per channel of the MPO bond at the left edge of the cell
    (`env_HL_mpo`): +1 when the operator that the channel has applied to
    its left is parity-even, -1 when it is parity-odd.

    Read off the automaton itself. "S" and "F" carry even operators, and a
    transition into a channel multiplies the sign of the channel it leaves
    by the parity of its block, the sign of `F M F` against `M`. A pending
    channel is odd exactly when the first factor of its term is fermionic.
    A block of no definite parity, or two paths that disagree, mean a
    Hamiltonian that does not conserve the fermion parity, for which the
    string of a fermionic operator cannot be moved through the evolution."""
    n_uc = result.n_uc
    blocks, Fs = [], []
    for p in range(n_uc):
        # W_bulk[p] is (left, s, s', right); the blocks are (left, right)
        blocks.append(np.transpose(np.asarray(result.W_bulk[p].array),
                                    (0, 3, 1, 2)))
        Fs.append(np.asarray(result.sites_uc.site_type(p + 1).matrix("F")))
    signs = [np.zeros(blocks[p].shape[0], dtype=int) for p in range(n_uc)]
    for p in range(n_uc):
        signs[p][:2] = 1
    changed = True
    while changed:
        changed = False
        for p in range(n_uc):
            q = (p + 1) % n_uc
            for li in range(blocks[p].shape[0]):
                if signs[p][li] == 0:
                    continue
                for ri in range(blocks[p].shape[1]):
                    M = blocks[p][li, ri]
                    norm = np.linalg.norm(M)
                    if norm == 0.0:
                        continue
                    FMF = Fs[p] @ M @ Fs[p]
                    if np.linalg.norm(FMF - M) <= 1e-10 * norm:
                        sign = signs[p][li]
                    elif np.linalg.norm(FMF + M) <= 1e-10 * norm:
                        sign = -signs[p][li]
                    else:
                        sign = 0
                    if sign == 0 or signs[q][ri] not in (0, sign):
                        raise ValueError(
                            "idmrg_window: the Hamiltonian does not conserve "
                            "the fermion parity, so the Jordan-Wigner string "
                            "of a fermionic operator cannot be carried "
                            "through the time evolution")
                    if signs[q][ri] == 0:
                        signs[q][ri] = sign
                        changed = True
    out = signs[0]
    out[out == 0] = 1   # a channel nothing reaches holds no operator
    return out


def _parity_conjugated_left_env(result):
    """`env_HL` conjugated by the fermion parity of the left block, `P_L
    H_L P_L`: the operator of every parity-odd channel of its MPO leg
    changes sign, and nothing else does."""
    HL = result.env_HL
    axis = next(k for k, ind in enumerate(HL.inds)
                if ind == result.env_HL_mpo)
    shape = [1] * len(HL.inds)
    shape[axis] = -1
    return ITensor(HL.inds, HL.array * _mpo_bond_parities(result).reshape(shape))


def apply_local_operator(window, result, site, opname):
    """Apply the named single-site operator (`result.sites_uc`'s own
    per-sublattice-type matrix convention, e.g. "Sz"/"Sx"/"Cdag" -- the
    same names `idmrg.py`'s own `_term_site_matrices` resolves via
    `site_type.matrix(name)`) to window site `site` (1-based), in place --
    Sec. V.1 step 3 of the paper (`A^dagger_0|psi>`/`B_0|psi>`).

    `mat` is applied to the ket's own physical axis with the same
    `M[in,out]` contraction convention idmrg.py's own `_op_transfer` uses
    (`Aop[l,o,r] = sum_i M[i,o] A[l,i,r]`) -- matching it matters for any
    non-symmetric operator (e.g. Cdag/C/Sp/Sm); it happens to be
    invisible for the symmetric ones (Sz, Sx, ...) this module's own
    tests exercise so far.

    **Fermionic (parity-odd) operators.** A bare `C`/`Cdag` matrix is not
    the physical fermionic operator: under Jordan-Wigner the operator at
    site `s` is `(prod_{j<s} F_j) O_s`, a semi-infinite object. This
    function applies that string explicitly on every window site left of
    `site`. The rest of it is the parity `P_L` of the frozen left block,
    and it cannot be dropped against the one of the bra, since the
    evolution stands between the two: `P_L exp(-iHt) P_L = exp(-i P_L H
    P_L t)`, and `P_L H P_L` is H with the sign of every term that has an
    odd number of fermion operators in the left block reversed. Those are
    the parity-odd channels of the MPO leg of `env_HL`, so the window is
    evolved with that environment instead
    (`_parity_conjugated_left_env`), which is exact for any state and
    needs no parity matrix on the bond. With the plain `env_HL` every
    fermionic `S(x,t)` carried a factor `<psi|exp(-i(P_L H P_L - E0)t)|psi>`,
    an error linear in t that no window size removes. At `t=0` the two
    strings cancel, leaving the string between the endpoints that
    `two_point_correlator` uses.

    A parity-even name ("N", "Sz", "Nup", ...) threads no string and this
    reduces exactly to the single-matrix application. The window comes
    back with its orthogonality center on site 1."""
    n_uc = result.n_uc
    p = (site - 1) % n_uc
    mat = result.sites_uc.site_type(p + 1).matrix(opname)
    if is_fermionic(opname):
        window.op_ket_fermionic = not window.op_ket_fermionic
        window.env_HL = (_parity_conjugated_left_env(result)
                         if window.op_ket_fermionic else result.env_HL)
        for j in range(1, site):
            st_j = result.sites_uc.site_type(((j - 1) % n_uc) + 1)
            _apply_site_matrix(window, j, st_j.matrix("F"))
    _apply_site_matrix(window, site, mat)
    _center_on_site_one(window)


def local_expectation(window, result, site, opname):
    """`<window|Op_site|window> / <window|window>`.

    *Not* a bare trace over both dangling boundary legs (env_HL_ket,
    env_HR_ket), unlike `window_total_energy`'s own energy-density
    convention: an earlier version of this function used exactly that
    (mirroring `inner(ket,ket)`'s own auto-contraction of the window's
    dangling legs, which -- since both operands share the *same* Index
    object there -- amounts to summing over *every* boundary basis state
    with equal weight) and it produced a visibly *non-uniform* profile
    even with no perturbation applied at all (confirmed directly: -0.484
    in the window's own interior, drifting to -0.10 near the right edge
    for a converged, translation-invariant ground state that should read
    exactly uniform everywhere). The bare trace is only correct on the
    *left*: idmrg.py's own `onsite_expectation`/`two_point_correlator`
    only ever close their own right side with the dominant right
    transfer-matrix fixed point (`_all_right_fixed_points`), *never* an
    analogous left one, precisely because `U_list` is left-canonical --
    the left-canonicality condition `sum_{l,s} conj(U[l,s,r']) U[l,s,r])
    = delta(r,r')` *is* the statement that the left fixed point is
    trivially the identity, needing no separate weighting. The window's
    own left boundary (env_HL_ket) inherits that same property (the
    window's tensors are literally `U_list`, away from any perturbation),
    but the *right* boundary does not -- it needs the same `rho_after`
    weighting `onsite_expectation` uses, evaluated at the window's own
    last sublattice position (always `n_uc-1`, since window site n has
    position `(n-1)%n_uc` for any n_window). Mirrors
    `_transfer_matrices`/`_apply_transfer`'s own plain-NumPy style
    directly (not idmrg.py's own functions verbatim, since those assume a
    *uniform* `U_list`, whereas the window's own tensors are generally
    non-uniform after a perturbation/time evolution)."""
    if is_fermionic(opname):
        raise ValueError(
            "local_expectation: {!r} is a fermionic (parity-odd) operator, "
            "whose Jordan-Wigner string cannot close on a single site -- its "
            "expectation value is zero by symmetry and the number this would "
            "otherwise return is a stringless artifact (same contract as "
            "idmrg.onsite_expectation's)".format(opname))
    ket = window.mps
    n = ket.length()
    n_uc = result.n_uc

    p = (site - 1) % n_uc
    mat = result.sites_uc.site_type(p + 1).matrix(opname)

    arrays = [ket.A(i).array for i in range(1, n + 1)]
    op_arrays = list(arrays)
    op_arrays[site - 1] = np.einsum('io,lir->lor', mat, arrays[site - 1])
    # The window carries the Schmidt matrix of its right bond on both
    # sides here (see `build_window`), which is the weighting by the right
    # fixed point: the right legs are closed by the identity. The left
    # cap is the left fixed point of the cell, as in `_close_array_chain`.
    l = _window_env(result).l_before[0]
    cap = np.eye(arrays[-1].shape[2], dtype=complex)
    norm = _propagate_close(arrays, arrays, l, cap).real
    val = _propagate_close(arrays, op_arrays, l, cap).real
    return val / norm


def _close_array_chain(bra_arrays, ket_arrays, result, p_right, p_left=0,
                       ket_bond=False):
    """`Σ` over a chain of doubled (ket, conj(bra)) transfer steps, closed
    on the left by the dominant LEFT transfer-matrix fixed point at cell
    position `p_left` and on the right by the dominant RIGHT one at
    `p_right` (idmrg.py's own `_all_left_fixed_points`/
    `_all_right_fixed_points`, evaluated on the converged, unperturbed
    cell -- the correct weighting for "everything beyond this chain",
    exactly as `onsite_expectation`/`two_point_correlator` already rely
    on). The left cap used to be a bare trace, which is only correct for
    an exactly left-canonical tiling -- see the comment at that line, and
    `local_expectation`'s own docstring for the right-hand half of the
    same argument.

    `bra_arrays`/`ket_arrays`: lists of `(chi_l,d,chi_r)` plain NumPy
    arrays of the same length, aligned site by site -- deliberately plain
    NumPy rather than ITensor objects, since a shifted overlap between two
    independently time-evolved windows has no shared Index bookkeeping to
    exploit anyway (every internal bond Index is freshly minted,
    independently, by each window's own TDVP sweep -- see
    `_half_sweep_lr_window`'s own docstring), so an explicit, positional
    contraction (mirroring idmrg.py's own `_transfer_matrices`/
    `_apply_transfer` style) is simpler and no less correct than trying to
    route this through ITensor's own identity-based auto-contraction.

    The chain is contracted by PROPAGATING the left boundary matrix through
    it one site at a time (`_propagate_close`), never by composing the
    doubled steps into a running rank-4 transfer tensor -- see that
    function for why that re-association is both free and worth ~20x here.
    The call-invariant caps (both families of transfer-matrix fixed points,
    and the ground-state calibration denominator) come from the `_IWEnv`
    memoized on `result`, not from a fresh pair of eigensolves per call.

    `ket_bond=True` says that the ket ends at the right edge of a window
    and so already carries the Schmidt matrix `Y` of that bond
    (`build_window`), while the bra does not. The right cap is then `Y`
    itself: `Y Y = rho`, so this is the same number as closing the ket
    without `Y` by the fixed point, with nothing divided out."""
    env = _window_env(result)
    n_cell = env.n_cell
    if ket_bond and (p_right + 1) % n_cell:
        raise ValueError("_close_array_chain: ket_bond needs a chain that "
                         "ends at the right edge of the cell")
    # Close on the left with the transfer operator's own left fixed point at
    # the chain's own starting cell position, not a bare trace. The bare
    # trace is the special case where every tiled tensor is exactly
    # left-canonical, which held for `U_list` but does not for `cell_raw`
    # (its second tensor `S.V.lambda_o^{-1}` is an isometry only to ~1e-3).
    # Left as a bare trace it broke this module's own exact checks outright:
    # S(x=0,t=0), which must equal <Sz Sz> = 0.25 for spin-1/2, came out at
    # -0.0776.
    l = env.l_before[p_left % n_cell]
    rho_R = env.Y if ket_bond else env.rho_after[p_right % n_cell]
    val = _propagate_close(bra_arrays, ket_arrays, l, rho_R)
    # Calibrate against the same contraction run over the *ground state*
    # itself, so a chain carrying no operator returns exactly 1. Both the
    # left and right caps come from independently trace-1-normalized fixed
    # points, and (unlike the bare trace this replaces) the cell's own left
    # fixed point is not the identity, so without this calibration the raw
    # overlaps are off by an arbitrary constant -- confirmed directly:
    # S(x=0,t=0), which must equal <Sz Sz> = 0.25 for spin-1/2, came out at
    # 0.025 with a chi-only rescaling and -0.078 with none. Calibrating makes
    # the formula exact for any tiled tensors, canonical or not, and
    # reproduces the old convention identically when they are canonical.
    return val / env.calibration(p_left, p_right, len(ket_arrays))


def _propagate_close(bra_arrays, ket_arrays, l, rho_R):
    """The chain of doubled (ket, conj(bra)) transfer steps closed between
    the left cap `l[l_ket,l_bra]` and the right cap `rho_R[r_ket,r_bra]`,
    computed by pushing `l` through the chain one site at a time.

    Exactly the scalar the composed form computes -- only the contraction
    order differs, as in `idmrg._apply_site_transfer`'s own re-association
    and `vumps._precompute_bond_environments`' -- but the running object is
    a `(chi,chi)` matrix rather than the `(chi,chi,chi,chi)` tensor the
    composition builds and then immediately closes on both ends anyway.
    Composing costs `O(n chi^6)` (and, at numpy's default `optimize=False`,
    runs as an unoptimized C loop rather than BLAS); propagating costs
    `O(n chi^3 d)`. Measured exponent of the composed routine over
    maxm=6,8,12,16 was ~chi^5.3, and it was 97% of a
    `td_dynamical_correlator` call -- 19.3s of 19.9s at maxm=16, nt=4.
    Head to head on identical random inputs the two agree to ~1e-15 and
    propagating is 56x faster at chi=8, 2325x at chi=16, 54572x at chi=32.

    The ket and bra may carry different bond dimensions (a shifted overlap
    between two independently evolved windows does): the running `X` simply
    stays rectangular."""
    X = l
    for Karr, Barr in zip(ket_arrays, bra_arrays):
        # X[l,L] . K[l,i,r] -> (L,i,r), then . conj(B)[L,i,R] -> (r,R)
        tmp = np.tensordot(X, Karr, axes=([0], [0]))
        X = np.tensordot(tmp, np.conj(Barr), axes=([0, 1], [0, 1]))
    return np.einsum('rR,rR->', X, rho_R)


# Relative floor of the eigenvalues of Y below which its pseudo-inverse is
# zero. The directions it drops enter an overlap with a weight below it.
_BOND_INVERSE_CUT = 1e-12


def _right_bond_matrix(rho):
    """`(Y, Y^+)`: the Hermitian square root of the right fixed point after
    the cell, `rho[ket, bra]`, and its pseudo-inverse.

    `Y` is the Schmidt matrix of the bond at the right edge of a window, in
    the basis of the frozen right block: the tiled cell is left-canonical,
    and `cell^n . Y` is the state in orthonormal bases on both sides. At
    the fixed point of the growth it is `lambda_o`, the matrix the cell
    extraction divides out. Taking it from `rho` makes `Y Y = rho` hold
    exactly, so every overlap closed with `Y` is the one the fixed point
    gives."""
    w, q = np.linalg.eigh((rho + rho.conj().T) / 2)
    y = np.sqrt(np.clip(w, 0.0, None))
    keep = y > _BOND_INVERSE_CUT * (y.max() if y.size else 0.0)
    y_inv = np.where(keep, 1.0 / np.where(keep, y, 1.0), 0.0)
    return (q * y) @ q.conj().T, (q * y_inv) @ q.conj().T


class _IWEnv:
    """Everything `_close_array_chain`/`local_expectation` need that does
    NOT depend on the snapshot being measured: the tiled cell as plain
    arrays, both families of transfer-matrix fixed points, and the
    ground-state calibration denominators.

    All of these are functions of the converged `IDMRGResult` alone, yet
    `_close_array_chain` used to rebuild the whole set -- `_transfer_
    matrices`, `_all_right_fixed_points`, `_all_left_fixed_points`, i.e.
    two chi^2 x chi^2 eigenproblems -- on every single invocation, and
    `local_expectation` built another copy of its own before calling it
    twice. Since `snapshot_correlator` calls `_close_array_chain` once per
    x value and `dynamical_correlator_td` calls that once per time step,
    a `td_dynamical_correlator(nt=200, 5 x-values)` run re-solved ~2000
    pairs of eigenproblems that have exactly one answer between them
    (counted directly: 25 rebuilds for an nt=4 run, 2 with this cache).
    Same defect, same fix, as `idmrg._CorrelatorEnv` on the static-
    observable path and `mpscpp3`'s own `iw_build_cache` for the v3 window.

    The calibration denominator is memoized per `(p_left, p_right,
    nsites)`: it is the same propagated chain run over the ground state's
    own tensors, so it depends on the chain's starting cell position, its
    length, and which right fixed point closes it -- and on nothing else
    about the snapshot. `p_right` belongs in that key (rather than only
    `p_left` and the length) because callers pass it independently of
    `p_left`; `snapshot_correlator` does exactly that."""

    def __init__(self, result):
        self.cell, self.n_cell = _window_cell(result)
        self.cell_arrays = [_idmrg_mod._to_array_lpr(T) for T in self.cell]
        # A lazy transfer chain, exactly as idmrg._CorrelatorEnv builds:
        # both fixed-point solves then walk the cell tensors in O(chi^3 d)
        # per Krylov step rather than applying materialized chi^4 transfer
        # tensors, identical answer and no chi^4 array allocated at all.
        # See idmrg._TransferChain.
        Es = _idmrg_mod._transfer_chain(self.cell, self.n_cell)
        left, right = getattr(result, "fixed_points", (None, None))
        near_l, near_r = getattr(result, "window_fixed_point_guess",
                                 (None, None))
        self.rho_after, _eta = _idmrg_mod._all_right_fixed_points(
            Es, self.n_cell, known=right, guess=near_r)
        self.l_before, _eta_l, _scales = _idmrg_mod._all_left_fixed_points(
            Es, self.n_cell, known=left, guess=near_l)
        self.Y, self.Y_pinv = _right_bond_matrix(
            self.rho_after[self.n_cell - 1])
        self._calibrations = {}

    def calibration(self, p_left, p_right, nsites):
        """`close(E_id)`: the same contraction run over the unperturbed
        ground-state cell, tiled `nsites` long from cell position
        `p_left`."""
        key = (p_left % self.n_cell, p_right % self.n_cell, nsites)
        val = self._calibrations.get(key)
        if val is None:
            arrays = [self.cell_arrays[(key[0] + k) % self.n_cell]
                      for k in range(nsites)]
            val = _propagate_close(arrays, arrays, self.l_before[key[0]],
                                    self.rho_after[key[1]])
            self._calibrations[key] = val
        return val


def _window_env(result):
    """`_IWEnv` for `result`, built once and memoized on it.

    Invalidated by identity of the tiled cell rather than blindly trusted,
    exactly as `idmrg._correlator_env` does for its own equivalent: every
    ordinary producer of a result builds a fresh `cell_raw` that is then
    never mutated, so this only guards against a caller swapping a cell in
    by hand."""
    cell, _n_cell = _window_cell(result)
    env = getattr(result, "_iw_env", None)
    if env is None or env.cell is not cell:
        env = _IWEnv(result)
        result._iw_env = env
    return env


# -- the window of a state in mixed gauge ----------------------------------

def _split_block(AC, dims):
    """The center tensor AC = AL.s' = s.AR (left, physical, right) of a block
    of sites, s and s' the diagonal positive matrices of its two bonds, as
    (lefts, rights): one left and one right isometry per site."""
    def cut(M):
        U, S, Vh = np.linalg.svd(M, full_matrices=False)
        k = max(1, int(np.count_nonzero(S > 1e-12 * S[0])))
        return U[:, :k], S[:k], Vh[:k]

    def polar(M):
        U, _S, Vh = np.linalg.svd(M, full_matrices=False)
        return U @ Vh
    Dl, _, Dr = AC.shape
    lefts, M = [], AC
    for d in dims[:-1]:
        U, S, Vh = cut(M.reshape(M.shape[0] * d, -1))
        lefts.append(U.reshape(-1, d, U.shape[1]))
        M = S[:, None] * Vh
    lefts.append(polar(M.reshape(-1, Dr)).reshape(-1, dims[-1], Dr))
    rights, M = [], AC
    for d in dims[:0:-1]:
        U, S, Vh = cut(M.reshape(-1, d * M.shape[-1]))
        rights.insert(0, Vh.reshape(Vh.shape[0], d, -1))
        M = U * S
    rights.insert(0, polar(M.reshape(Dl, -1)).reshape(Dl, dims[0], -1))
    return lefts, rights


class MixedGaugeState:
    """A uniform state given by the center tensors of its blocks, with what
    this module reads off an `IDMRGResult`: the cell to tile and the two
    environments of the Hamiltonian. The state has to be an eigenstate of
    that Hamiltonian.

    `blocks` are the tensors AC (left, physical, right) of the consecutive
    blocks of one period, each between bond matrices that are diagonal and
    positive, `s` the one on the left of the first block. The period is any
    number of unit cells. `onsite` and `bonds` are the terms of H as
    `idmrg._classify_terms` gives them, on the sites `sites_uc`.

    `GL[k]` and `GR[k]` are the environments (channel, ket, bra) on the left
    and on the right of site k of the period, `W_list` its automaton. The cell
    is left-canonical and the frozen right block is right-canonical, so the
    Schmidt matrix of the right edge is `s`, as `_right_bond_matrix`
    takes it."""

    def __init__(self, blocks, s, sites_uc, n_uc, onsite, bonds):
        from . import vumps_ms
        dims = [sites_uc.dim(p + 1) for p in range(n_uc)]
        lefts, rights = [], []
        for AC in blocks:
            here, d = [], 1
            while d < AC.shape[1]:
                here.append(dims[(len(lefts) + len(here)) % n_uc])
                d *= here[-1]
            L, R = _split_block(AC, here)
            lefts, rights = lefts + L, rights + R
        self.sites_uc, self.n_uc = sites_uc, n_uc
        self.W_bulk = _idmrg_mod._automaton_tensors(onsite, bonds, sites_uc,
                                                    n_uc)
        n, D = len(lefts), len(s)
        # of the transfer of the period, left and right
        self.fixed_points = (np.eye(D, dtype=complex),
                             np.diag(s**2).astype(complex))
        self.W_list = vumps_ms.uniform_automaton(
            [self.W_bulk[k % n_uc].array for k in range(n)])
        self.GL, self.GR, _e = vumps_ms.environments(
            lefts, rights, self.W_list, D, C_cell=np.diag(s).astype(complex))
        links = [Index(A.shape[0], tags="Link") for A in lefts]
        self.cell_raw = [
            ITensor((links[k], sites_uc.si(k % n_uc + 1), links[(k + 1) % n]),
                    np.asarray(A, dtype=complex))
            for k, A in enumerate(lefts)]
        self.cell_list = self.U_list = self.cell_raw
        self.env_HL, self.env_HL_mpo, self.env_HL_ket, self.env_HL_bra = (
            self._cap(self.GL[0]))
        self.env_HR, self.env_HR_mpo, self.env_HR_ket, self.env_HR_bra = (
            self._cap(self.GR[n - 1]))

    def _cap(self, G):
        # the channels past those of this bond are the padding of W_list
        G = np.asarray(G[:self.W_bulk[0].inds[0].dim], dtype=complex)
        mpo, ket, bra = (Index(m, tags="Link") for m in G.shape)
        return ITensor((mpo, ket, bra), G), mpo, ket, bra


def from_vumps(state, h_intra_op, h_inter_op):
    """The MixedGaugeState of a grouped VUMPS state (AL, AR, C, sites_uc and
    n_uc, without the bond directions that carry no weight,
    `vumps.resolved_state`) under the Hamiltonian it is the ground state
    of. The cell can have any number of sites, and a coupling any reach."""
    U, s, Vh = np.linalg.svd(np.asarray(state.C))
    AC = np.tensordot(np.asarray(state.AL), np.asarray(state.C),
                      axes=([2], [0]))
    AC = np.einsum('al,asb,br->lsr', U.conj(), AC, Vh.conj().T, optimize=True)
    norm = np.linalg.norm(s)
    onsite, bonds = _idmrg_mod._classify_terms(h_intra_op, h_inter_op,
                                               state.sites_uc, state.n_uc)
    return MixedGaugeState([AC / norm], s / norm, state.sites_uc, state.n_uc,
                           onsite, bonds)


def local_gap(state, window=0, niter=300):
    """`idmrg.local_excitation_gap_windowed` on a MixedGaugeState: the two
    lowest levels of 2*window+2 free sites around the cut between two cells,
    between the environments of the ground state. Any number of sites per
    cell."""
    n = len(state.W_list)
    chain = [state.W_list[k % n] for k in range(-window - 1, window + 1)]
    HL, HR = state.GL[(-window - 1) % n], state.GR[window % n]
    links = [Index(W.shape[0], tags="Link") for W in chain]
    links.append(Index(chain[-1].shape[3], tags="Link"))
    phys = [Index(W.shape[1], tags="Site") for W in chain]
    ket_l, bra_l = (Index(HL.shape[1], tags="Link") for _ in range(2))
    ket_r, bra_r = (Index(HR.shape[1], tags="Link") for _ in range(2))
    pieces = ([ITensor((links[0], ket_l, bra_l), HL)]
              + [ITensor((links[k], s, s.prime(1), links[k + 1]), W)
                 for k, (s, W) in enumerate(zip(phys, chain))]
              + [ITensor((links[-1], ket_r, bra_r), HR)])
    return _idmrg_mod._gap_of_block(pieces, [ket_l] + phys + [ket_r],
                                    [bra_l] + [s.prime(1) for s in phys]
                                    + [bra_r], niter)


def from_ground(state, h_intra_op, h_inter_op, sites_uc, n_uc):
    """The MixedGaugeState of a ground state given as an `itebd.State` on
    blocks of one site."""
    onsite, bonds = _idmrg_mod._classify_terms(h_intra_op, h_inter_op,
                                               sites_uc, n_uc)
    return MixedGaugeState(
        [s[:, None, None] * B.reshape(B.shape[0], -1, B.shape[-1])
         for B, s in zip(state.B, state.s)], state.s[0], sites_uc, n_uc,
        onsite, bonds)


class _PurifiedSites:
    """The sites of a purified chain: each site with its copy, and the named
    operators on the physical one."""

    def __init__(self, sites_uc, n_uc):
        self._sites = sites_uc
        self._si = [Index(sites_uc.dim(p + 1)**2, tags="Site")
                    for p in range(n_uc)]

    def si(self, p):
        return self._si[p - 1]

    def dim(self, p):
        return self._si[p - 1].dim

    def site_type(self, p):
        return _PurifiedSite(self._sites.site_type(p), self._sites.dim(p))


class _PurifiedSite:
    def __init__(self, st, d):
        self._st, self._d = st, d

    def matrix(self, name):
        return np.kron(self._st.matrix(name), np.eye(self._d))


def from_thermal(state, h_intra_op, h_inter_op, sites_uc, n_uc):
    """The MixedGaugeState of a purified thermal state (`itebd.State`).

    A purification |rho^(1/2)> is an eigenstate, with the eigenvalue zero, of
    H on the chain minus H^T on its copy, so what stands outside a window
    does not evolve and the window works as at T=0. The copy does not act on
    a correlator: <rho^(1/2)| A exp(-i(H-H^T)t) B |rho^(1/2)> is
    Tr[rho A(t) B]."""
    onsite, bonds = _idmrg_mod._classify_terms(h_intra_op, h_inter_op,
                                               sites_uc, n_uc)
    eyes = [np.eye(sites_uc.dim(p + 1)) for p in range(n_uc)]

    def on_chain(M, p):
        return np.kron(M, eyes[p % n_uc])

    def on_copy(M, p):
        return np.kron(eyes[p % n_uc], M.T)
    onsite2, bonds2 = [], []
    for lift, sign in ((on_chain, 1.0), (on_copy, -1.0)):
        onsite2 += [(p, sign * c, lift(M, p)) for p, c, M in onsite]
        for b in bonds:
            a = b["rel_a"]
            bonds2.append(dict(
                b, coef=sign * b["coef"], mat_a=lift(b["mat_a"], a),
                mat_b=lift(b["mat_b"], b["rel_b"]),
                mats_mid=[lift(M, a + 1 + k)
                          for k, M in enumerate(b["mats_mid"])]))
    # physical (i_0 i_1 ..., q_0 q_1 ...) of a block to (i_0 q_0) (i_1 q_1) ...
    m = state.blocks.w
    order = [0] + [x for k in range(m) for x in (1 + k, 1 + m + k)] + [1 + 2*m]
    blocks = []
    for k, (B, s) in enumerate(zip(state.B, state.s)):
        dims = state.blocks.site_dims[k * m:(k + 1) * m]
        T = B.reshape([B.shape[0]] + dims + dims + [B.shape[3]])
        T = np.transpose(T, order).reshape(B.shape[0], -1, B.shape[3])
        blocks.append(s[:, None, None] * T)
    return MixedGaugeState(blocks, state.s[0], _PurifiedSites(sites_uc, n_uc),
                           n_uc, onsite2, bonds2)


# -- Sec. V.1 steps 3-5: shifted overlaps, S(x,t) --------------------------

def _padded_arrays(window, result, extra_left, extra_right):
    """`window`'s own ket tensors as a plain list of `(chi_l,d,chi_r)`
    NumPy arrays, extended by `extra_left`/`extra_right` *unevolved*
    copies of `result.U_list` at each end.

    Valid (not a new approximation) because, away from a perturbation's
    own causal cone, the window's own explicit tensors already equal
    `U_list` exactly -- extending further with more `U_list` copies is
    exactly consistent with what the (conceptually infinite) window
    already represents. `extra_left` copies continue the periodic pattern
    *backward* from window site 1 (sublattice position `(-m) % n_uc` for
    the pad site `m` steps before site 1), `extra_right` continue it
    *forward* from window site n (position `(n+k) % n_uc` for the pad
    site `k` steps after site n) -- both via Python's own modulo, which
    already wraps negative operands into `[0, n_uc)` correctly. Consistent
    bond dimensions between the padding and the window's own edge sites
    are guaranteed by `build_window`'s own wraparound-dimension check
    (`U_list[-1]`'s right bond must equal `U_list[0]`'s left bond for a
    multi-copy window to exist at all).

    The last window tensor carries the Schmidt matrix `Y` of the right
    bond (`build_window`). With no pad on the right it is returned as it
    is, and the caller closes the chain with `ket_bond=True`. Cell copies
    can only follow a tensor without `Y`, so with `extra_right > 0` it is
    taken off by the pseudo-inverse first."""
    cell, n_cell = _window_cell(result)
    n = window.mps.length()
    arrays = []
    for m in range(extra_left, 0, -1):
        arrays.append(_idmrg_mod._to_array_lpr(cell[(-m) % n_cell]))
    for i in range(1, n + 1):
        arrays.append(window.mps.A(i).array)
    if extra_right:
        arrays[-1] = np.tensordot(arrays[-1], _window_env(result).Y_pinv,
                                   axes=([2], [0]))
    for k in range(extra_right):
        arrays.append(_idmrg_mod._to_array_lpr(cell[(n + k) % n_cell]))
    return arrays


def _default_center(n_window, n_uc, p_i=0):
    """A 1-based window site index near the geometric middle whose own
    sublattice position (`(site-1)%n_uc`) equals `p_i` -- lets a caller
    (e.g. `infinitechain.py`'s public wrapper) request a specific
    sublattice position for operator `B`, mirroring `kpm_finite`'s own
    `p_i` parameter, without needing the window's own geometric middle to
    happen to land on that position by coincidence. Searches at most
    `n_uc` sites forward from the exact middle -- always finds a match,
    since sublattice position cycles with period `n_uc`."""
    n = n_window * n_uc
    mid = n // 2 + 1
    for offset in range(n_uc):
        site = mid + offset
        if 1 <= site <= n and (site - 1) % n_uc == p_i:
            return site
    raise RuntimeError("_default_center: no site found matching p_i={} -- "
                        "this should be unreachable".format(p_i))


def snapshot_correlator(window_B, result, opname_A, x_values, center):
    """`{x: <ground_state| A_x |window_B>}` for every `x` in `x_values`,
    at whatever time `window_B` has already been evolved to -- this *is*
    `S(x,t) = <psi|A_x e^{-i(H-E0)t}B_0|psi>` (Eq. 3-style Schrödinger-
    picture form, `H` implicitly ground-state-energy-shifted) directly,
    matching the rest of dmrgpy's own "TD" submode convention
    (`timedependent.py`'s `evolution_dmrg_DC` -> `mpscpp3::quench_tdvp`,
    which likewise evolves under `Hshift = H - EGS*Id`, never raw `H` --
    see `window_tdvp_step`'s own docstring) rather than the literal
    Heisenberg-picture `<psi|A(t)B(0)|psi>` the paper's own Eq. 3
    additionally converts to.

    Unlike an ordinary finite chain (where `H`'s own `EGS` is a single,
    reproducible number computed fresh from `H` itself, so this shift is
    easy to get right by construction), the *window*'s own effective `H`
    is built directly from `env_HL`/`env_HR`, which are **not**
    energy-baseline-subtracted (see `window_total_energy`'s own
    docstring) -- so `window_B`'s own evolution already needs, and gets,
    an equivalent shift applied at the source: `dynamical_correlator_td`
    passes `eshift=window_total_energy(window_B)` (the window's own
    finite, well-defined ground-state energy, measured once before any
    perturbation) into every `window_tdvp_step` call that produced
    `window_B`'s current state (see `window_tdvp_step`'s own docstring for
    why this specific fix was needed -- confirmed directly: without it,
    `S(x,t)` came out essentially uncorrelated between two otherwise-
    equivalent iDMRG runs of the identical physical model). This function
    itself does no further correction -- it just reads out whatever state
    `window_B` already carries.

    `x` is measured relative to `center` (the 1-based window site `B_0`
    was applied to -- see `_default_center`). The "bra" side is *always*
    the plain, unperturbed, un-evolved converged ground state
    (`result.U_list`, tiled to whatever absolute range `center+x` needs,
    via `_padded_arrays`-style padding built inline here rather than from
    an actual `IBCWindow` object, since the bra never needs a real window
    at all in this t1=0 simplification -- see this module's own docstring
    for the t1-nonzero extension this does not implement) with operator
    `opname_A` inserted at the single site `center+x`; the "ket" side is
    `window_B`'s own (generally non-uniform, evolved) explicit tensors,
    padded with unevolved `U_list` copies (`_padded_arrays`) whenever
    `center+x` falls outside `window_B`'s own explicit range."""
    n = window_B.mps.length()
    n_uc = result.n_uc
    cell, n_cell = _window_cell(result)
    ferm = is_fermionic(opname_A)
    out = _inside_correlators(window_B, result, opname_A, [
        x for x in x_values if 1 <= center + x <= n], center)
    for x in x_values:
        if x in out:
            continue
        pos = center + x
        lo, hi = min(1, pos), max(n, pos)
        bra_arrays = []
        for i in range(lo, hi + 1):
            # bulk tensor by *cell* position, operator matrix by sublattice
            arr = _idmrg_mod._to_array_lpr(cell[(i - 1) % n_cell])
            st_i = result.sites_uc.site_type(((i - 1) % n_uc) + 1)
            if i == pos:
                # `_close_array_chain` conjugates the bra, so whatever
                # matrix is applied here acts as its own ADJOINT on the
                # result: applying `A^dag` is what makes this the
                # documented <psi|A_x ... |psi>. (Applying `A` itself --
                # what this did before -- silently computed <psi|A^dag_x
                # ...> instead: invisible for every Hermitian name, but
                # exactly wrong for C/Cdag/Sp/Sm.)
                mat = st_i.matrix(opname_A).conj().T
                arr = np.einsum('io,lir->lor', mat, arr)
            elif ferm and 1 <= i < pos:
                # `opname_A`'s own Jordan-Wigner string, truncated at the
                # same left reference (window site 1) `apply_local_operator`
                # truncates the ket's at -- see its docstring. `F` is
                # Hermitian, so applying it to the bra inserts `F` itself.
                arr = np.einsum('io,lir->lor', st_i.matrix("F"), arr)
            bra_arrays.append(arr)
        extra_left = max(0, 1 - lo)
        ket_arrays = _padded_arrays(window_B, result, extra_left,
                                     max(0, hi - n))
        if extra_left and window_B.op_ket_fermionic:
            # `pos < 1`: the common left reference moves out to `pos`
            # itself, so the KET operator's string now also covers the
            # frozen pad sites pos..0. Applying it here rather than in
            # `apply_local_operator` is exact, not an approximation: those
            # sites are never evolved, so applying F to them at t=0 and at
            # measurement time are the same thing.
            for m in range(extra_left):
                st_m = result.sites_uc.site_type(((lo - 1 + m) % n_uc) + 1)
                ket_arrays[m] = np.einsum('io,lir->lor', st_m.matrix("F"),
                                           ket_arrays[m])
        p_right = (hi - 1) % n_cell
        p_left = (lo - 1) % n_cell
        out[x] = _close_array_chain(bra_arrays, ket_arrays, result, p_right,
                                     p_left, ket_bond=(hi == n))
    return out


def _inside_correlators(window_B, result, opname_A, xs, center):
    """The values of `snapshot_correlator` at the sites `center+x` inside the
    window, from one sweep over it from each side: the same contraction as
    one chain per x, with the parts that the chains share formed once."""
    if not xs:
        return {}
    env, n = _window_env(result), window_B.mps.length()
    cell, n_cell = _window_cell(result)
    sites = [result.sites_uc.site_type(i % result.n_uc + 1) for i in range(n)]
    bra = [_idmrg_mod._to_array_lpr(cell[i % n_cell]).conj() for i in range(n)]
    ket = [window_B.mps.A(i + 1).array for i in range(n)]
    ferm, last = is_fermionic(opname_A), max(xs) + center - 1
    first = min(xs) + center - 1

    def push(l, i, M=None):                  # l[ket, bra]
        x = np.tensordot(l, ket[i], axes=([0], [0]))      # bra, phys, ket
        if M is not None:                    # <M^dag ..., on the bra side
            x = np.tensordot(x, M, axes=([1], [0])).transpose(0, 2, 1)
        return np.tensordot(x, bra[i], axes=([0, 1], [0, 1]))
    right = {n: env.Y}                       # r[ket, bra]
    for i in range(n - 1, first, -1):
        x = np.tensordot(ket[i], right[i + 1], axes=([2], [0]))
        right[i] = np.tensordot(x, bra[i], axes=([1, 2], [1, 2]))
    scale = env.calibration(0, (n - 1) % n_cell, n)
    out, l, wanted = {}, env.l_before[0], set(xs)
    for i in range(last + 1):
        x = i + 1 - center
        if x in wanted:
            out[x] = np.sum(push(l, i, sites[i].matrix(opname_A))
                            * right[i + 1]) / scale
        l = push(l, i, sites[i].matrix("F") if ferm else None)
    return out


# The vacuum branch of `dynamical_correlator_td` stops after two steps when
# they show that its amplitude is known to this relative error at the end.
VACUUM_TOL = 1e-6


# The time step of a window run when the caller gives none is the largest
# timedependent.DEFAULT_DT/2^m that keeps dt*R <= REACH_PHASE, with R the
# `energy_reach` of the operator, and dt*delta <= WINDOW_DELTA_PHASE. The
# trapezoid sum over the damped signal is (dt*delta)^2/12 of the peak off, which
# is the only error that delta makes here: there is no linear prediction, so
# the bound is wider than timedependent.DELTA_PHASE.
WINDOW_DELTA_PHASE = 0.2
# The entries of the block of sites on which `energy_reach` applies H.
REACH_ENTRIES = 2**14


def energy_reach(result, opname, p_i=0):
    """The energy scale R of the lines that the operator `opname` makes on site
    p_i of the cell, `timedependent.excitation_reach` for an infinite chain:

        R = (|(H-E0)^k B|psi>| / |B|psi>|)^(1/k),  k = REACH_ORDER,

    with B less its average, whose line at zero needs no resolution. H acts on a
    block of sites around p_i between the environments of the state, so a
    constant, a field on another site or the length of the window do not
    enter. Sites beyond the block count through the states of its two
    boundaries. 0 when B|psi> vanishes."""
    from ..timedependent import REACH_ORDER
    n_uc = result.n_uc
    window = build_window(result, max(3, -(-(2 * REACH_ORDER + 1) // n_uc)))
    ket, H = window.mps, window.mpo
    shift = window_total_energy(window)
    center = _default_center(window.n_window, n_uc, p_i)
    if is_fermionic(opname):
        apply_local_operator(window, result, center, opname)
    else:
        M = np.asarray(result.sites_uc.site_type(p_i + 1).matrix(opname))
        mean = _idmrg_mod.onsite_expectation(
            result, opname, (center - 1) % _window_cell(result)[1])
        _apply_site_matrix(window, center, M - mean * np.eye(len(M)))
        _center_on_site_one(window)

    def legs(a, b):
        return ([ket.A(a).inds[0]] + [ket.A(i).inds[1] for i in range(a, b + 1)]
                + [ket.A(b).inds[-1]])
    a = b = center
    while True:                               # a block of two sites at least
        wider = [(x, y) for x, y in ((a, b + 1), (a - 1, b))
                 if x >= 1 and y <= ket.length() and (a == b or np.prod(
                     [float(i.dim) for i in legs(x, y)]) <= REACH_ENTRIES)]
        if not wider:
            break
        a, b = min(wider, key=lambda ab: abs(ab[0] + ab[1] - 2 * center))
    R, Rbra = _all_right_environments_window(window)[b + 1]
    L, Lbra = window.env_HL, window.env_HL_bra
    for i in range(1, a):                     # orthonormal on the left of a
        T, P = ket.A(i), ket.A(i + 1)
        Q, C, bond = qr_split(T, list(T.inds[:2]))
        ket.set_A(i + 1, ITensor((bond,) + tuple(P.inds[1:]), np.tensordot(
            C.array, P.array, axes=([1], [0]))))
        L, Lbra = _idmrg_mod._extend_HL(L, Lbra, H.A(i), Q, T.inds[0], bond)
    order, theta = legs(a, b), ket.A(a)
    for i in range(a + 1, b + 1):
        theta = theta * ket.A(i)
    v = np.asarray(theta.transpose_to(order)).reshape(-1)
    norm = np.linalg.norm(v)
    if not norm > 1e-10:
        return 0.0
    matvec = kernels.make_matvec(
        [L] + [H.A(i) for i in range(a, b + 1)] + [R], order,
        tuple(i.dim for i in order),
        [Lbra] + [i.prime(1) for i in order[1:-1]] + [Rbra])
    for _ in range(REACH_ORDER):
        v = np.asarray(matvec(v)) - shift * v
    out = (np.linalg.norm(v) / norm)**(1.0 / REACH_ORDER)
    return float(out) if np.isfinite(out) else 0.0


def time_step(reach, dt, delta):
    """The time step of a window run for lines up to about `reach`: the default
    one for dt=None, or `dt` as given, with a warning when it folds the lines"""
    import warnings

    from .. import timedependent as td
    if dt is None:
        dt = td.DEFAULT_DT
        while (dt * reach > td.REACH_PHASE * (1 + td.REACH_SLACK)
               or dt * abs(delta) > WINDOW_DELTA_PHASE * (1 + td.REACH_SLACK)):
            dt = dt / 2
    elif abs(dt) * reach > td.REACH_WARN:
        from ..taskdmrg import _caller_stacklevel
        warnings.warn(
            "td_dynamical_correlator: dt={:.3g} is too long for lines at "
            "energies of about {:.3g}, and those above pi/dt={:.3g} are folded "
            "to wrong frequencies. Use dt={:.2g} or smaller, or leave dt out"
            .format(dt, reach, np.pi / abs(dt), td.REACH_PHASE / reach),
            RuntimeWarning, stacklevel=_caller_stacklevel())
    return dt


def dynamical_correlator_td(result, n_window, opname_A, opname_B, dt, nt,
                             cutoff, maxdim, niter=50, x_values=None,
                             connected=True, p_i=0, background=None):
    """Real-time dynamical correlator `S(x,t) = <psi|A_x e^{-iHt}B_0|psi>`
    for `x` in `x_values` and `t = 0, dt, 2dt, ..., (nt-1)*dt`, from a
    *single* window evolution -- Sec. V.1 of arXiv:1804.09163, simplified
    to `t1=0` (this is the naive Eq. 3 Schrödinger-picture form; see
    `snapshot_correlator`'s own docstring for how the window's own
    finite, well-defined ground-state energy is subtracted at the source
    via `window_tdvp_step`'s `eshift` -- needed here, unlike an ordinary
    finite chain, because `env_HL`/`env_HR` are not energy-baseline-
    subtracted) rather than the
    full two-branch trick of Eq. 7 (evolving a *second*, independent
    window backward by `t1` as well, which doubles the accessible total
    time `t1+t2` for the same number of TDVP steps on either branch) -- a
    documented, straightforward follow-up (`window_tdvp_step` already
    supports backward evolution via a negative `dt`; only the second
    branch and the corresponding overlap bookkeeping are missing), not
    attempted here.

    Even in this simplified form, the paper's own headline result already
    holds: every `x` in `x_values` comes from the *same* one window
    evolution (`window_B`), not one run per distance -- see
    `snapshot_correlator`'s own docstring for how a single run yields
    every `x`.

    **Vacuum normalization.** A second, unperturbed copy of the same
    window is evolved alongside `window_B` (same `eshift`, same `dt`, same
    truncation), and every `S(x,t)` is divided by that copy's own
    `<psi|psi(t)>`, measured through the identical contraction. Both
    branches carry the same `exp(-i(E0-eshift)t)` factor, so
    `S_raw/<psi|psi(t)>` is the correlator with it removed. Since the
    window carries the Schmidt matrix of its right bond (`build_window`),
    `eshift` is the energy of the very state that is evolved, and the
    vacuum is stationary up to the convergence of the iDMRG state and the
    truncation of the steps. The branch is kept for those two, which it
    removes to first order. In a converged state the amplitude after n
    steps is the n-th power of that after one, up to the variance of the
    energy times (n dt)^2/2. Two steps measure this difference, and where it
    stays below `VACUUM_TOL` until the end the branch is not evolved
    further, which halves the cost. A fermionic `B` evolves under the parity-conjugated left
    environment (`apply_local_operator`), the vacuum under the plain one:
    the factor to remove is the phase of the ground state under H, the
    one the bra carries, in both cases.

    `connected=True` (default) subtracts the disconnected background
    `<A><B>` (idmrg.py's own exact `onsite_expectation`, at the position
    in the tiled cell of the site of each `x` and of `B`'s own site) from
    every `S(x,t)` -- confirmed directly to matter in practice, not just a
    textbook nicety: for a field-polarized-ish test model, the *raw*
    `S(x,t=0)` at large `|x|` approaches `<A><B>` (~0.234 for a Sz-Sz
    correlator with `<Sz>~-0.484`) rather than decaying toward 0, and
    summing that non-decaying background over many `x` with `e^{-ikx}`
    (`dynamical_correlator_komega`'s own spatial DFT) produces a spurious
    contribution concentrated at `k=0` that swamps the genuine, physically
    meaningful dispersion -- confirmed directly, the raw (uncorrected)
    `S(k,omega)` showed no discernible peak structure at all, just a
    small, featureless, monotonically-rising-with-omega background.
    `connected=False` returns the raw, uncorrected value instead (e.g. for
    comparing directly against `snapshot_correlator`'s own t=0 value
    against `two_point_correlator`, which is *not* itself
    background-subtracted). `background(site, x)`, when given, takes the place
    of `<A><B>`, with `site` that of `B`, counted from 0 at the start of a
    cell: in a superposition of ordered states the background is the mean of
    the products `<A><B>` of the states, not the product of the means.

    `x_values` defaults to `range(-n_window*n_uc//4, n_window*n_uc//4 +
    1)` -- a conservative margin so `center+x` stays well inside
    `window_B`'s own causal-cone-limited interior for the `nt*dt` total
    time simulated here; same convergence caveat as `build_window`'s own
    `n_window` (check by increasing both and confirming `S(x,t)` stops
    changing). Note this is a *separate* convergence question from
    `n_window` itself: confirmed directly, growing `x_values` in step with
    `n_window` (rather than holding it fixed while only `n_window` grows)
    can keep changing `dynamical_correlator_komega`'s own summed
    `S(k,omega)`, since a genuine (if exponentially decaying) connected
    correlator tail keeps adding non-negligible contributions as the
    x-range widens -- check convergence in `n_window` at *fixed*
    `x_values`, and separately in `x_values` itself, not both at once
    (see `examples/idmrg/td_dynamical_correlator/main.py` for a worked
    example of the former).

    `p_i` (0..n_uc-1, default 0) is the sublattice position `B_0` is
    applied to (`_default_center` picks the window site nearest the
    geometric middle with that position) -- mirrors `kpm_finite`'s own
    `p_i` parameter.

    Returns `(ts, xs, S)`: `ts` (length `nt`), `xs` (sorted `x_values`),
    `S` (`nt` x `len(xs)` complex array, `S[it,ix] = S(xs[ix], ts[it])`)."""
    n_uc = result.n_uc
    ferm = is_fermionic(opname_A)
    if ferm != is_fermionic(opname_B):
        raise ValueError(
            "dynamical_correlator_td: the operator pair ({!r}, {!r}) has odd "
            "total fermion parity -- its Jordan-Wigner string can never "
            "close, so <A_x(t) B_0> is not a well-defined object on an "
            "infinite chain (same contract as two_point_correlator's)".format(
                opname_A, opname_B))
    if x_values is None:
        margin = max(1, n_window * n_uc // 4)
        x_values = range(-margin, margin + 1)
    xs = sorted(x_values)

    window_B = build_window(result, n_window)
    eshift = window_total_energy(window_B)  # see window_tdvp_step's own
    # docstring: env_HL/env_HR are not energy-baseline-subtracted, so this
    # must be measured on the *unperturbed* ground window, before
    # apply_local_operator, and held fixed for the whole evolution.
    #
    # The vacuum branch: the SAME window, unperturbed, evolved with the
    # same eshift/dt/truncation, measured every step with the identity
    # through the identical contraction. `S(x,t)` is divided by it, which
    # removes what the convergence of the state and the truncation leave
    # of a common factor. It is built before `apply_local_operator`, so it
    # keeps the plain `env_HL`.
    # A shallow `MPS.copy()` is deliberate: it shares the very
    # same ITensor objects (and hence the same Index identities the
    # environments are keyed on) while giving the two branches independent
    # tensor lists, which is all TDVP needs since every operation here
    # returns a new ITensor rather than mutating one.
    window_vac = IBCWindow(window_B.mps.copy(), window_B.mpo,
                            window_B.env_HL, window_B.env_HL_bra,
                            window_B.env_HR, window_B.env_HR_bra,
                            window_B.n_uc, window_B.n_window)
    # the realized window may be one cell larger than requested (see
    # `_window_cell`), so the center must come from `window_B.n_window`, not
    # the requested `n_window` -- otherwise the perturbation sits off-centre
    # and its causal cone reaches the right edge sooner than the left.
    center = _default_center(window_B.n_window, n_uc, p_i)
    apply_local_operator(window_B, result, center, opname_B)

    of_states, background = background, {}
    if connected:
        if ferm:
            # A parity-odd operator has <O> = 0 identically (its own
            # Jordan-Wigner string cannot close on a single site, which is
            # exactly why `onsite_expectation` refuses to evaluate one), so
            # the disconnected background is zero by symmetry rather than by
            # measurement -- there is nothing to subtract, and nothing to
            # compute.
            for x in xs:
                background[x] = 0.0
        elif of_states is not None:
            background = {x: of_states(center - 1, x) for x in xs}
        else:
            # positions of the tiled cell, not of the unit cell: at n_uc=1
            # the cell has two sites, and they differ in a state of period 2
            _cell, n_cell = _window_cell(result)
            p_B = (center - 1) % n_cell
            mean_B = _idmrg_mod.onsite_expectation(result, opname_B, p_B)
            for x in xs:
                p_A = (center + x - 1) % n_cell
                mean_A = _idmrg_mod.onsite_expectation(result, opname_A, p_A)
                background[x] = mean_A * mean_B

    ts = np.array([it * dt for it in range(nt)])
    S = np.zeros((nt, len(xs)), dtype=complex)
    vacuum = []
    for it in range(nt):
        snap = snapshot_correlator(window_B, result, opname_A, xs, center)
        # Divide by the vacuum amplitude <psi|psi(t)>, measured through the
        # very same contraction (same closure, same padding, same identity
        # calibration) -- then subtract the (static, drift-free) background.
        if window_vac is None:
            vac = vacuum[1]**it
        else:
            vac = snapshot_correlator(window_vac, result, "Id", [0],
                                      center)[0]
            vacuum.append(vac)
            if it == 2 and (abs(vac - vacuum[1]**2) * nt**2 / 2
                            < VACUUM_TOL * abs(vac)):
                window_vac = None
        for ix, x in enumerate(xs):
            val = snap[x] / vac
            S[it, ix] = val - background[x] if connected else val
        if it < nt - 1:
            window_tdvp_step(window_B, dt, cutoff=cutoff, maxdim=maxdim, niter=niter, eshift=eshift)
            if window_vac is not None:
                window_tdvp_step(window_vac, dt, cutoff=cutoff, maxdim=maxdim, niter=niter, eshift=eshift)
    return ts, np.array(xs), S


def dynamical_correlator_komega(result, n_window, opname_A, opname_B, dt, nt,
                                 cutoff, maxdim, niter=50, x_values=None,
                                 ks=None, es=None, delta=0.2, window=[-1, 10],
                                 factor=1, connected=True, p_i=0,
                                 background=None, held=None):
    """`S(k,omega)` from `dynamical_correlator_td`'s own `S(x,t)`, via
    `timedependent.sxt_to_skomega`: a spatial DFT (`S(k,t) = sum_x
    e^{-ikx} S(x,t)`), conjugated after the sum, followed by the *same*
    time-domain stage `timedependent.py`'s own
    `_fourier_transform_correlator` uses for the finite-chain "TD"
    submode (exponential-decay windowing -> Lorentzian broadening
    `delta`, trapezoid sum evaluated directly at each requested
    frequency) -- reused, not reimplemented, so `delta` means the same
    thing here as in every other dynamical-correlator submode in this
    codebase. The conjugation is the finite TD route's own
    conjugate-at-return: `S(x,t)` here carries `e^{-i(H-E_0)t}`, and
    without it the lines came out at omega = -D_n instead of +D_n, on
    both backends (2026-09-24b audit, finding 8). What is returned is
    the one-sided transform, whose real part is the house density
    whenever the momentum-resolved Lehmann weights are real; see
    `sxt_to_skomega`'s docstring.

    `ks` defaults to 200 points in `[-pi,pi]` (the first Brillouin zone,
    since `x` is measured in physical sites); `es`/`delta`/`window`/
    `factor` are passed straight through to `_fourier_transform_correlator`
    -- see its own docstring. `connected`/`p_i` are passed straight
    through to `dynamical_correlator_td` -- see its own docstring
    (`connected=True`, the default, is not optional in practice: the raw,
    disconnected-background-included correlator produces a spurious,
    dominant k=0 contribution that swamps the genuine dispersion, see
    `dynamical_correlator_td`'s own docstring), and so is `background`.
    `held` are the sites of the cell that have `opname_A` (all by default), the
    only ones that `x_values` can name. Returns `(ks, es, Skw)`
    with `Skw` shaped `(len(ks), len(es))`."""
    if x_values is None:
        margin = max(1, n_window * result.n_uc // 4)
        x_values = range(-margin, margin + 1)
    x_values = sorted(x_values)
    n = _realized_window(result, n_window)
    center = _default_center(n, result.n_uc, p_i)
    edges = window_edges(center, n * result.n_uc, result.n_uc, held)
    ts, xs, S = dynamical_correlator_td(
        result, n_window, opname_A, opname_B, dt, nt, cutoff, maxdim,
        niter=niter, x_values={*x_values, *edges}, connected=connected,
        p_i=p_i, background=background)
    return checked_skomega(ts, xs, S, dt, x_values, edges, ks=ks, es=es,
                           window=window, delta=delta, factor=factor)


# S(k,omega) is warned when the signal that leaves the distances x or the
# window is above this part of the peak (`cone_errors`). The error of the curve
# was two to three times the estimate on the bands of free fermions.
CONE_TOL = 1e-2


def window_edges(center, n, n_uc, held=None):
    """The distances from the site `center` to the first and the last site of a
    window of n sites, or to the nearest ones inside whose place in the cell
    is in `held`"""
    sites = [k for k in range(1, n + 1)
             if held is None or (k - 1) % n_uc in held]
    return sites[0] - center, sites[-1] - center


def cone_errors(ts, xs, S, dt, x_values, edges, delta):
    """(outside, reflected): the size of what S(k,omega) misses from the
    distances beyond the first and the last of `x_values`, and of what comes
    back from the edges of the window, whose environments do not evolve. Both
    are read off the damped signal at one site, the last one before it is lost,

        dt sum_t exp(-delta t) |S(x,t) - S(x,0)| / pi,

    with the damping at the time when an edge is felt at the distances
    `x_values` again: the way from the center to the first site beyond the edge
    and back to x is (2 |edge| + 2 - |x|) / |edge| times the way to the edge.
    A single distance asks for no momentum, so nothing is missing outside."""
    at = {int(x): S[:, i] for i, x in enumerate(xs)}

    def damped(x, way=1.0):
        return float(dt * np.sum(np.exp(-delta * way * ts)
                                 * np.abs(at[x] - at[x][0])) / np.pi)
    outside, reflected = 0.0, 0.0
    for x, edge, side in ((x_values[0], edges[0], -1), (x_values[-1], edges[1], 1)):
        if side * x < side * edge and len(x_values) > 1:
            outside = max(outside, damped(x))
        far = max(1, abs(edge))
        near = min(far, max(0, side * x))
        reflected = max(reflected, damped(edge, (2 * far + 2 - near) / far))
    return outside, reflected


def checked_skomega(ts, xs, S, dt, x_values, edges, delta=0.2, factor=1,
                    **kwargs):
    """`timedependent.sxt_to_skomega` of the sorted distances `x_values` of S,
    which also holds the sites `edges` at the two ends of the window, with a
    warning when the light cone of the perturbation leaves one or the other.
    `factor` is raised where the frequencies `es` need it: the time step follows
    the lines, and the sum over the times gives zero beyond pi/dt."""
    import warnings

    from ..taskdmrg import _caller_stacklevel
    from ..timedependent import covering_factor, sxt_to_skomega
    S, xs = np.asarray(S), np.asarray(xs)
    es = kwargs.get("es")
    asked = kwargs.get("window", [-1, 10]) if es is None else es
    kwargs["factor"] = covering_factor(len(ts), dt, asked, factor)
    keep = np.isin(xs, list(x_values))
    ks, es, Skw = sxt_to_skomega(ts, xs[keep], S[:, keep], dt, delta=delta,
                                 **kwargs)
    peak = np.max(np.abs(Skw), initial=0.0)
    outside, reflected = cone_errors(np.asarray(ts), xs, S, dt, x_values,
                                     edges, delta)
    if reflected > CONE_TOL * peak:
        warnings.warn(
            "td_dynamical_correlator: the signal reaches the edges of the "
            "window (x = {} and {}) within the time {:.3g}, and what comes back "
            "from there is about {:.1g} of the peak: take a larger n_window, or "
            "a larger delta".format(*edges, ts[-1], reflected / peak),
            RuntimeWarning, stacklevel=_caller_stacklevel())
    if outside > CONE_TOL * peak:
        warnings.warn(
            "td_dynamical_correlator: the signal leaves the distances x = {} to "
            "{} within the time {:.3g}, and S(k,omega) misses about {:.1g} of the "
            "peak or more: give x_values over a longer range, or a larger "
            "n_window or delta".format(x_values[0], x_values[-1], ts[-1],
                                       outside / peak),
            RuntimeWarning, stacklevel=_caller_stacklevel())
    return ks, es, Skw
