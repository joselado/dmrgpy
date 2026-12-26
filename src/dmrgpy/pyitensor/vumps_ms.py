"""Sequential multi-site VUMPS: a uniform MPS with a unit cell of ANY number
of sites, at a cost LINEAR rather than exponential in the cell size.

== Why this module exists ==

`vumps.py` supports a multi-site unit cell by *grouping*: `_group_automaton`
folds the cell's `n_uc` sites into one supersite of dimension
`d_g = prod(d_p)`, and the single-site algorithm then runs on that. This is
exact, and it is why that module rejects `n_uc > 2` -- a 4-site spinful cell
would be `d_g = 256`, and the two-site objects built on it are `d_g**2`.

That exponential blow-up is a known trap rather than an implementation
detail. Nietner, Vanhecke, Verstraete, Eisert and Vanderstraeten
(arXiv:2003.01142) put it directly: "the cost of a naive application of the
VUMPS algorithm would scale exponentially with the size of the unit cell. It
is therefore desirable to work with a variational algorithm that directly
takes into account the non-trivial structure of the unit cell", and their
stated key property is "a computational effort that scales linearly rather
than exponentially in the size of the unit cell". The multi-site VUMPS of
Zauner-Stauber, Vanderstraeten, Fishman, Verstraete and Haegeman (PRB 97,
045145 (2018), arXiv:1701.07035) is the algorithm that does this, and it is
what production codes implement (TeNPy's `SingleSiteVUMPSEngine` /
`TwoSiteVUMPSEngine` are `Sweep` subclasses that sweep over the MPS unit
cell; MPSKit likewise).

This module implements that: the state is a LIST of per-site tensors
`AL[n]`, `AR[n]`, `C[n]`, and one iteration sweeps over the cell solving a
one-site eigenproblem `H_AC[n]` at each site and a zero-site eigenproblem
`H_C[n]` at each bond. Nothing is ever grouped, so the cost per iteration is
`n_uc` times a single-site cost.

== What it generalizes, beyond the site count ==

`vumps.py`'s environments are specialized to a *reach-1* automaton: it keeps
one accumulated `GL` matrix, one `GR`, and a list of one-site-away bond
channels, and `vumps_ground_state` sends anything longer here.
That specialization is exactly what grouping buys -- any coupling inside the
cell becomes on-site once the cell is one supersite.

Ungrouped, that is no longer true (a 3-site cell may couple sites 0 and 2),
so this module keeps the FULL channel-resolved environment instead:
`GL[n]` and `GR[n]` are `(Dw, D, D)` arrays, one `(D,D)` matrix per MPO
channel. That is the textbook formulation, it subsumes the reach-1 one, and
it removes the reach restriction rather than trading it for another.

That is not only a scope note about big cells: `vumps.vumps_ground_state`
routes ANY reach>1 Hamiltonian here, at any `n_uc`, precisely because the
grouped path cannot take it. A range-R coupling costs this module R extra
automaton channels -- linear -- where writing the same chain on an
`n_uc >= R` cell to make it reach-1 costs the grouped path a `d**R`
supersite. `infinitechain.get_operator(name, i, group=c)`'s integer cell
offset is how such a Hamiltonian is written; see
`tests/test_infinite_long_range.py`.

The automaton convention is `idmrg._build_periodic_mpo`'s, unchanged:
`W[chan_l, s_in, s_out, chan_r]` with channel `_S_IDX` = "no term started
yet" and `_F_IDX` = "term finished / accumulating", so `W[S,:,:,S]` and
`W[F,:,:,F]` are identities, `W[S,:,:,F]` is the on-site term, and the
pending channels in between carry partially-applied terms. In that language
the environments are

    GL[S] = I                      (nothing applied to the left)
    GL[pending]                    (finite: the pending block is nilpotent)
    GL[F]                          (the accumulated Hamiltonian: geometric
                                    series, hence a regularized solve)

and mirrored on the right, where the roles of S and F swap (`GR[F] = I`).
Reading `vumps.py`'s own `_h_c_action` in this language shows it is the
`n_uc = 1`, reach-1 special case of the formulas here: its `_cap_right(C,GR)`
is the `S` channel, its `_cap_left(GL,C)` is `F`, and its bond terms are the
pending channels. That correspondence is what makes the grouped module a
usable oracle -- `tests/test_vumps_multisite.py` checks the two against each
other at `n_uc = 1` and `2`, where both are valid.

== Index conventions ==

Taken verbatim from the existing, validated helpers rather than re-derived
(`idmrg_excitations._op_transfer_matrix`, `idmrg._apply_transfer`,
`_apply_transfer_from_left`), because getting them subtly wrong is the
classic way to produce a plausible-looking wrong energy:

* site tensors are `(left, phys, right)`;
* an operator matrix is `M[in, out]`, applied to the ket only
  (`idmrg_excitations._apply_op_ket`);
* a left environment is `X[ket, bra]` and pushes forward as
  `X'[r,R] = sum X[l,L] (M.A)[l,p,r] conj(A)[L,p,R]`;
* a right environment is `Y[ket, bra]` and pushes backward as
  `Y'[l,L] = sum (M.A)[l,p,r] conj(A)[L,p,R] Y[r,R]`.
"""

import numpy as np
from scipy.linalg import polar as _polar

from . import idmrg
from . import idmrg_excitations as idmrg_exc
from .dmrg import _lanczos_ground_state
from .idmrg_excitations import _F_IDX, _S_IDX
from .vumps import (_better_attempt, _climb_ramp, _dtype_of, _InnerTolerance,
                    _StallAccelerator,
                    _null_space_left, _null_space_right, _random_normal,
                    _RESCUE_STARTS, _real_copies, _rung_attempts, _rung_settings,
                    _rung_settled,
                    _solve_environment_map)


# -- the automaton -----------------------------------------------------------

def uniform_automaton(W_list):
    """The per-site automaton tensors `(Dw, d, d, Dw)` of a cell, every bond
    padded with zero channels to the largest one. `idmrg._build_periodic_mpo`
    gives each bond the channels of the terms pending there, so its tensors
    are rectangular when the bonds of a cell carry different numbers of
    terms, and everything below takes one `Dw` for the whole cell. S and F
    come first on every bond, so the padding goes after the pending ones."""
    Dw = max(max(W.shape[0], W.shape[3]) for W in W_list)
    out = []
    for W in W_list:
        if W.shape[0] != Dw or W.shape[3] != Dw:
            P = np.zeros((Dw,) + W.shape[1:3] + (Dw,), dtype=W.dtype)
            P[:W.shape[0], :, :, :W.shape[3]] = W
            W = P
        out.append(W)
    return out


# -- transfer primitives -----------------------------------------------------

# Every primitive below is written as matrix products of reshaped arrays and
# not as np.tensordot: a run on a cell of four sites calls them some 10^6
# times at D=32, where the bookkeeping of tensordot and one contraction per
# channel pair cost several times the arithmetic.

def _push_left(X, A, M=None):
    """One site forward for a left environment: `X[l,L] -> X'[r,R]`, with
    operator `M` (M[in,out]) applied to the ket. Two matrix products, so no
    `(D,D,D,D)` transfer matrix is ever formed: `O(D^2 d D)` work instead
    of `O(D^4)`."""
    B = idmrg_exc._apply_op_ket(M, A)
    # einsum('lL,lpr->Lpr', X, B) then einsum('Lpr,LpR->rR', ., conj(A))
    T = X.T @ B.reshape(B.shape[0], -1)
    return T.reshape(-1, B.shape[2]).T @ np.conj(A).reshape(-1, A.shape[2])


def _push_right(Y, A, M=None):
    """One site backward for a right environment: `Y[r,R] -> Y'[l,L]`."""
    B = idmrg_exc._apply_op_ket(M, A)
    # einsum('lpr,rR->lpR', B, Y) then einsum('lpR,LpR->lL', ., conj(A))
    T = B.reshape(-1, B.shape[2]) @ Y
    return T.reshape(B.shape[0], -1) @ np.conj(A).reshape(A.shape[0], -1).T


# Above this size of the matrix (Dw*d, Dw*d) of one automaton tensor it is
# stored sparse: a long-ranged automaton has a few entries per row.
_DENSE_AUTOMATON_MAX = 64


def _automaton_matrix(W, side):
    """`W[a,i,o,b]` as the matrix that acts on a stack `T[a,i,...]` and gives
    `T'[b,o,...]` (side "left"), or from `T[b,i,...]` to `T'[a,o,...]`
    ("right")."""
    na, d, _d, nb = W.shape
    M = (W.transpose(3, 2, 0, 1).reshape(nb * d, na * d) if side == "left"
         else W.transpose(0, 2, 3, 1).reshape(na * d, nb * d))
    if max(M.shape) > _DENSE_AUTOMATON_MAX:
        from scipy.sparse import csr_matrix
        return csr_matrix(M)
    return M


def _close_left_with_automaton(G, X, Wm):
    """`T[b,o,L,r] = sum G[a][l,L] X[l,i,r] W[a,i,o,b]`, with `Wm` the
    matrix of `_automaton_matrix(W, "left")`."""
    Dw, D, DL = G.shape
    d, Dr = X.shape[1], X.shape[2]
    T = G.transpose(0, 2, 1).reshape(Dw * DL, D) @ X.reshape(D, d * Dr)
    T = T.reshape(Dw, DL, d, Dr).transpose(0, 2, 1, 3).reshape(Dw * d, DL * Dr)
    return (Wm @ T).reshape(-1, d, DL, Dr)


def _push_cell_left(G, A_list, W_list):
    """A whole unit cell forward for a channel-resolved left environment
    `G[a][l,L]`: for each site, `G'[b] = sum_a push(G[a], W[a,:,:,b])`, all
    the channels in one matrix product."""
    for A, W in zip(A_list, W_list):
        d, Dr = A.shape[1], A.shape[2]
        T = _close_left_with_automaton(G, A, _automaton_matrix(W, "left"))
        cA = np.conj(A).transpose(1, 0, 2).reshape(-1, Dr)      # (oL, R)
        T = T.transpose(0, 3, 1, 2).reshape(-1, d * A.shape[0]) # (br, oL)
        G = (T @ cA).reshape(-1, Dr, Dr)
    return G


def _push_cell_right(G, A_list, W_list):
    """Mirror of `_push_cell_left`: a whole cell backward, walking the
    sites in reverse, `G'[a] = sum_b push(G[b], W[a,:,:,b])`."""
    for A, W in zip(reversed(A_list), reversed(W_list)):
        Dl, d, Dr = A.shape
        Dw = G.shape[0]
        T = (A.reshape(Dl * d, Dr)
             @ G.transpose(1, 0, 2).reshape(Dr, Dw * Dr))       # (li, bR)
        T = T.reshape(Dl, d, Dw, Dr).transpose(2, 1, 0, 3)
        T = _automaton_matrix(W, "right") @ T.reshape(Dw * d, Dl * Dr)
        T = T.reshape(-1, d, Dl, Dr).transpose(0, 2, 1, 3)      # (a, l, o, R)
        G = (T.reshape(-1, d * Dr)
             @ np.conj(A).reshape(Dl, d * Dr).T).reshape(-1, Dl, Dl)
    return G


# -- environments ------------------------------------------------------------

def _nilpotent_channels_left(A_list, W_list, D, Dw):
    """`(G, source)`: the channel-resolved left environment at the cell's
    left edge for every channel EXCEPT `F`, plus the `F` content one cell
    traversal produces from it.

    `G[S] = I` is fixed by definition, and the pending block is nilpotent
    (a Hamiltonian term has finite reach, so a partially-applied term must
    close within a bounded number of sites), which is why this converges by
    plain iteration instead of needing a solve: each sweep propagates the
    pending content one cell further, and after the nilpotency degree is
    exhausted nothing changes. `Dw + 1` sweeps is a hard bound on that
    degree; the loop exits as soon as it stops moving, which for the
    nearest-neighbour models this is usually run on is after one or two.

    `F` alone is left to `_solve_left_environment_cell`, because `F` is the
    one channel that feeds back into itself (`W[F,:,:,F] = I`) -- summing
    that is a geometric series over the whole half-infinite chain, not a
    finite propagation."""
    G = np.zeros((Dw, D, D), dtype=_dtype_of(*A_list, *W_list))
    G[_S_IDX] = np.eye(D)
    for _ in range(Dw + 1):
        new = _push_cell_left(G, A_list, W_list)
        new[_S_IDX] = np.eye(D)
        new[_F_IDX] = 0.0
        if np.allclose(new, G, atol=1e-14, rtol=0.0):
            G = new
            break
        G = new
    source = _push_cell_left(G, A_list, W_list)[_F_IDX]
    return G, source


def _nilpotent_channels_right(A_list, W_list, D, Dw):
    """Mirror of `_nilpotent_channels_left`, with `S` and `F` swapping
    roles: on the right it is `F` that means "nothing applied yet"
    (`G[F] = I`) and `S` that accumulates."""
    G = np.zeros((Dw, D, D), dtype=_dtype_of(*A_list, *W_list))
    G[_F_IDX] = np.eye(D)
    for _ in range(Dw + 1):
        new = _push_cell_right(G, A_list, W_list)
        new[_F_IDX] = np.eye(D)
        new[_S_IDX] = 0.0
        if np.allclose(new, G, atol=1e-14, rtol=0.0):
            G = new
            break
        G = new
    source = _push_cell_right(G, A_list, W_list)[_S_IDX]
    return G, source


def _cell_transfer_action_left(X, AL_list):
    """`X -> T_cell[X]`, the plain (operator-free) transfer of the whole
    cell, applied to a left environment."""
    for A in AL_list:
        X = _push_left(X, A)
    return X


def _cell_transfer_action_right(Y, AR_list):
    for A in reversed(AR_list):
        Y = _push_right(Y, A)
    return Y


def _solve_left_environment_cell(AL_list, r_AL, source, e, D, x0=None,
                                  rtol=None):
    """`GL[F]`: solves `(I - T_cell + P)[G] = source - e*I` with
    `P[X] = I*trace(conj(r_AL) @ X)`.

    This is `vumps.py`'s `_solve_left_environment` with the single-site
    transfer replaced by the whole cell's, and it inherits that function's
    two hard-won requirements verbatim: the conjugate on `r_AL` is
    required, not optional (it is the fixed point of the *adjoint* map, and
    dropping it reproduces a plausible but wrong energy density), and `e`
    MUST be this side's own `e_L` rather than any average with the right
    side's -- a shared regularization target leaves the right-hand side
    with a nonzero component along the null direction `P` exists to remove,
    which showed up as an exact period-2 limit cycle. See that function's
    docstring for both. `x0`, `rtol`: start and relative tolerance of the
    solve (`vumps._solve_environment_map`)."""
    I = np.eye(D, dtype=source.dtype)

    def action(X):
        return (X - _cell_transfer_action_left(X, AL_list)
                + I * np.trace(r_AL.conj() @ X))

    return _solve_environment_map(D, action, source - e * I, x0, rtol)


def _solve_right_environment_cell(AR_list, l_AR, source, e, D, x0=None,
                                   rtol=None):
    """Mirror of `_solve_left_environment_cell`."""
    I = np.eye(D, dtype=source.dtype)

    def action(X):
        return (X - _cell_transfer_action_right(X, AR_list)
                + I * np.trace(l_AR.conj() @ X))

    return _solve_environment_map(D, action, source - e * I, x0, rtol)


def _trace_normalized_hermitian(M, caller):
    """`M` rescaled to trace 1 and then Hermitized -- in that order.

    The order matters and is not cosmetic. An eigensolver returns its
    eigenvector up to an arbitrary global PHASE, and Hermitizing first
    (`(M + M^dag)/2`, which is what this function replaced) keeps only
    `Re(M)` along the diagonal: a fixed point handed back with a phase near
    `i` then has `Re(trace(M)) ~ 0` even though `|trace(M)|` is perfectly
    healthy, and the subsequent division by that trace blows the
    environment up. Dividing by the complex trace first removes the phase,
    after which Hermitizing leaves the trace at exactly 1."""
    tr = np.trace(M)
    nrm = np.linalg.norm(M)
    # For any positive-semidefinite fixed point trace >= ||M||_F (the sum
    # of non-negative eigenvalues is at least their 2-norm), so this only
    # fires on an eigenvector that is not a density matrix at all -- the
    # near-traceless element of a degenerate eigenspace this whole guard
    # exists to catch. The old test (`abs(tr) > 1e-300`, silently skipping
    # the normalization) is no test: it let a trace of 1e-16 through and
    # multiplied the environment by 1e16.
    if nrm == 0.0 or abs(tr) < 1e-13 * nrm:
        raise RuntimeError(
            "{}: the transfer matrix's dominant fixed point has a ~zero "
            "trace (|tr|={:.3e}, ||M||={:.3e}) -- it is an arbitrary "
            "element of a degenerate eigenspace, not a density "
            "matrix".format(caller, abs(tr), nrm))
    M = M / tr
    return (M + M.conj().T) / 2


def _bond_fixed_points(C_cell):
    """`(r_AL, l_AR)` read straight off the state's own boundary bond
    matrix `C`, instead of from an eigensolver: `C C^dag` for the
    AL-transfer's right fixed point and `conj(C^dag C)` for the
    AR-transfer's left one, both trace-normalized.

    This is the pure-Python counterpart of `mpscpp3/chain_session.h`'s
    `vx_bond_fixed_points`, and it exists for the same reason: when the
    requested bond dimension exceeds what the state actually needs (a
    field-polarized chain needs `D=1`), the surplus directions carry no
    weight, the cell transfer matrix picks up a decoupled unimodular block,
    and its dominant eigenvalue is genuinely DEGENERATE. ARPACK then either
    fails to converge or returns an arbitrary -- possibly near-traceless --
    element of that eigenspace, whose normalization blows the environment
    up and produces an energy BELOW the variational minimum while the state
    itself is still exactly right (confirmed directly: an exactly polarized
    chain reporting `e=-2.30` and `-4382` against an exact `-1.825`, with
    `<Sz>` reading exactly 0.5 in both cases, and `converged=True`).

    In mixed canonical gauge `AC = AL C = C AR`, so `C C^dag` IS the
    AL-transfer's right fixed point exactly -- redundancy and all -- and
    `conj(C^dag C)` the AR-transfer's left one in this module's own
    `X[ket, bra]` index ordering (the conjugate, i.e. the transpose of the
    Hermitian `C^dag C`, is that ordering's doing and was confirmed
    numerically against the eigensolver on a converged, non-degenerate
    3-site TFIM cell: agreement to 1e-12 with the conjugate, 0.65 without
    it). For a genuine "cat state" -- two branches with matched nonzero
    weight, the one other way to tie the dominant eigenvalue -- it gives
    the branch MIXTURE, where an unchecked eigensolver may instead hand
    back one arbitrary branch with its own wrong energy. So this is never
    worse than what it replaces.

    Note what was tried first on the C++ side and is the WRONG shape: a
    threshold on `C`'s weight spectrum to tell redundancy from a cat state.
    The tie appears mid-convergence, where the redundant direction is still
    on its way down, so the ratio to catch is a moving number with no
    defensible cutoff -- which is why this is reached by the eigensolver
    tripping, not by a redundancy test."""
    r = C_cell @ C_cell.conj().T
    l = np.conj(C_cell.conj().T @ C_cell)
    return (_trace_normalized_hermitian(r, "_bond_fixed_points"),
            _trace_normalized_hermitian(l, "_bond_fixed_points"))


def _fixed_point_residual(M, action):
    """`max|action(M)/tr(action(M)) - M|` -- exactly 0 when `M` is a fixed
    point of `action`, and the one quantity that says whether the bond
    matrix's algebraic identity (see `_bond_fixed_points`) actually holds
    for the tensors in hand."""
    Y = action(M)
    tr = np.trace(Y)
    if abs(tr) < 1e-300:
        return np.inf
    return float(np.max(np.abs(Y / tr - M)))


# Residual below which the state's own bond fixed point is accepted as THE
# fixed point, no eigensolve needed. This is a yes/no test on a quantity
# that is 0 by an exact algebraic identity whenever the mixed-gauge
# relation `AL[k] C[k] = C[k-1] AR[k]` holds -- not a tuning knob, and
# emphatically not the C-weight-spectrum ratio `mpscpp3`'s own
# `vx_bond_fixed_points` comment rejects as "a moving number with no
# defensible cutoff". Measured across a full solve (polarized chain and
# gapless Heisenberg, 3- and 4-site cells, D=6): the residual is 0 to
# machine precision once the gauge relation holds and 1e-5 .. 0.8 while it
# does not, so this sits in the middle of a ten-decade gap. Note the final
# environments -- the ones whose energy is reported -- are always built
# from tensors at `gauge_mismatch < tol` (1e-10 by default), where the
# residual is ~1e-16.
_BOND_FP_RESIDUAL_TOL = 1e-6


def _cell_fixed_points(AL_list, AR_list, D, C_cell=None):
    """`(r_AL, l_AR)`: the dominant right fixed point of the whole cell's
    AL-transfer and the dominant left fixed point of its AR-transfer, both
    Hermitized and trace-normalized. Obtained matrix-free by powering the
    cell action rather than by building the `(D^2, D^2)` cell transfer
    matrix, so this stays linear in the cell length too.

    `C_cell` is the state's own bond matrix on the CELL BOUNDARY bond
    (`C[n_uc-1]`, which by periodicity is both the cell's right and its
    left edge). When it is given, the fixed points it names
    (`_bond_fixed_points`) are used in preference to the eigensolver's
    WHENEVER THEY ARE ACTUALLY FIXED POINTS -- which, in mixed canonical
    gauge, is an exact algebraic identity rather than an approximation, so
    the converged state's own answer is taken without an eigensolve at all.
    The eigensolver is what handles the tensors mid-approach, before that
    gauge relation holds; it also still runs when the bond candidate does
    not reproduce itself, and its answer is then cross-checked against the
    bond one by residual, with the bond one falling in whenever the
    eigensolver trips its guards outright.

    That ordering is the fix for a confirmed silent wrongness, not a
    preference. A bare `eigs(k=1)` on a transfer matrix with a decoupled
    unimodular block (any bond dimension above what the state actually
    needs) returns an arbitrary element of a degenerate eigenspace; the
    resulting energy came back BELOW the exact variational minimum -- an
    exactly polarized chain reporting -1.8285, -2.30 and -4382 against an
    exact -1.825, all with `converged=True` and `<Sz>` reading exactly 0.5.
    Widening the eigensolver's own degeneracy check is not enough on its
    own: on a 4-site cell the two leading eigenvalues were measured at
    (1, 0.99999999), i.e. a relative gap of 1e-8, just OUTSIDE
    `idmrg._DEGENERACY_RTOL`, and the near-degenerate mixture it returned
    was still 2.9e-6 away from the exact fixed point.

    Passing `C_cell=None` keeps the pure eigensolver route and its error,
    for a caller with no `C` to hand."""
    from scipy.sparse.linalg import ArpackError, LinearOperator, eigs

    def _dominant(action, D, v0, caller):
        n = D * D
        if n <= 4:
            mat = np.zeros((n, n), dtype=complex)
            basis = np.eye(n, dtype=complex)
            for k in range(n):
                mat[:, k] = action(basis[:, k].reshape(D, D)).reshape(-1)
            w, v = np.linalg.eig(mat)
        else:
            op = LinearOperator((n, n), dtype=complex,
                                 matvec=lambda x: action(x.reshape(D, D)).reshape(-1))
            # k=2, not 1: the runner-up is what the degeneracy check below
            # needs, and a bare k=1 cannot tell a healthy fixed point from
            # a MIXTURE of the physical branch and a decoupled redundant
            # one -- which passes every trace test and returns a
            # wrong-but-plausible energy.
            #
            # v0 fixed rather than left at ARPACK's own random default, for
            # the same reason idmrg._dominant_fixed_point pins it: without
            # it the whole sequential solver is irreproducible run to run
            # even at a fixed numpy seed (ARPACK's start vector comes from
            # its own Fortran state, which `np.random.seed` does not
            # touch), which was confirmed directly -- the same seed gave
            # -1.825 on one process and -2.077 on the next. Starting from
            # the state's own bond candidate also starts nearer the answer
            # than a random vector, the identity being the fallback when
            # there is none.
            w, v = eigs(op, k=2, which='LM', maxiter=5000, tol=1e-13, v0=v0)
        # perron=True for the same reason idmrg._dominant_fixed_point uses
        # it: a magnitude tie among the peripheral spectrum of a period-p
        # state is well posed and only needs resolving, while two copies of
        # the SAME eigenvalue are not.
        idx = idmrg._check_dominant_eigenvalue_nondegenerate(
            w, caller, perron=True)[0]
        return _trace_normalized_hermitian(v[:, idx].reshape(D, D), caller)

    # the real part of a fixed point of a real map is a fixed point
    real = not any(np.iscomplexobj(A) for A in list(AL_list) + list(AR_list))

    def _one_side(action, bond, caller):
        res_bond = np.inf if bond is None else _fixed_point_residual(bond, action)
        if res_bond <= _BOND_FP_RESIDUAL_TOL:
            return bond
        v0 = (np.eye(D, dtype=complex).reshape(-1) / np.sqrt(D)
              if bond is None else bond.reshape(-1).astype(complex))
        try:
            cand = _dominant(action, D, v0, caller)
        except (ArpackError, RuntimeError, ValueError):
            # ArpackError covers ArpackNoConvergence; RuntimeError is the
            # degeneracy check's and the zero-trace guard's; ValueError is
            # eigs' own "k too large for this n".
            if bond is None:
                raise
            return bond
        if real:
            cand = np.real(cand).copy()
        # Both are candidates for the same fixed point; keep whichever
        # reproduces itself better rather than trusting either by fiat.
        if bond is not None and res_bond <= _fixed_point_residual(cand, action):
            return bond
        return cand

    bond_r, bond_l = (None, None) if C_cell is None else _bond_fixed_points(C_cell)
    r_AL = _one_side(lambda X: _cell_transfer_action_right(X, AL_list), bond_r,
                      "vumps_ms._cell_fixed_points (AL transfer)")
    l_AR = _one_side(lambda X: _cell_transfer_action_left(X, AR_list), bond_l,
                      "vumps_ms._cell_fixed_points (AR transfer)")
    return r_AL, l_AR


def environments(AL_list, AR_list, W_list, D, C_cell=None, rtol=None,
                 warm=None):
    """`(GL, GR, e_cell)` -- the per-bond channel-resolved environments for
    the whole cell, and the energy density per unit cell.

    `GL[n]` is the environment on the bond immediately to the LEFT of site
    `n` (so `GL[0]` sits at the cell's left edge), `GR[n]` the one
    immediately to its RIGHT. Both are `(Dw, D, D)`. They are built once at
    the cell edges and then simply pushed across, which is the whole point
    of the sequential formulation: one cell traversal gives every site's
    environment, rather than one solve per site.

    `C_cell` is forwarded to `_cell_fixed_points` as the fallback the state
    itself names when the transfer matrix's dominant fixed point comes out
    ambiguous -- see that function and `_bond_fixed_points`. Optional only
    so a caller holding AL/AR but no C (a subspace-expansion check, say)
    can still ask for the environments and get the eigensolver's error.

    `rtol`, `warm`: a loose iteration closes with the bond candidates of
    `C_cell` as they are and starts its two solves from those of the last
    iteration, as `vumps._environments` does and for the reason given
    there."""
    Dw = W_list[0].shape[0]
    n_uc = len(W_list)
    if rtol is not None and C_cell is not None:
        r_AL, l_AR = _bond_fixed_points(C_cell)
    else:
        r_AL, l_AR = _cell_fixed_points(AL_list, AR_list, D, C_cell=C_cell)
    if warm is None:
        warm = {}

    GL0, src_l = _nilpotent_channels_left(AL_list, W_list, D, Dw)
    GRlast, src_r = _nilpotent_channels_right(AR_list, W_list, D, Dw)

    e_L = float(np.trace(r_AL.conj() @ src_l).real)
    e_R = float(np.trace(l_AR.conj() @ src_r).real)
    GL0 = GL0.copy()
    GL0[_F_IDX] = _solve_left_environment_cell(
        AL_list, r_AL, src_l, e_L, D, x0=warm.get("GL"), rtol=rtol)
    GRlast = GRlast.copy()
    GRlast[_S_IDX] = _solve_right_environment_cell(
        AR_list, l_AR, src_r, e_R, D, x0=warm.get("GR"), rtol=rtol)
    warm["GL"], warm["GR"] = GL0[_F_IDX], GRlast[_S_IDX]

    GL = [GL0]
    for n in range(n_uc - 1):
        GL.append(_push_cell_left(GL[n], [AL_list[n]], [W_list[n]]))
    GR = [None] * n_uc
    GR[n_uc - 1] = GRlast
    for n in range(n_uc - 1, 0, -1):
        GR[n - 1] = _push_cell_right(GR[n], [AR_list[n]], [W_list[n]])
    return GL, GR, 0.5 * (e_L + e_R)


# -- effective Hamiltonians --------------------------------------------------

def h_ac_operator(GLn, GRn, Wn):
    """The map `X -> H_AC[n][X]` on (D,d,D) tensors,

        Y[L,o,R] = sum GL[a][l,L] X[l,i,r] W[a,i,o,b] GR[b][r,R]

    the standard one-site effective Hamiltonian, with both environments
    channel-resolved so every term (on-site, the two half-open bond terms,
    and the accumulated background on either side) is a single contraction
    rather than the four separate diagrams the reach-1 special case needs.
    What does not depend on X is prepared once, for the matvecs of one
    Lanczos run."""
    left = [a for a in range(Wn.shape[0]) if GLn[a].any()]
    right = [b for b in range(Wn.shape[3]) if GRn[b].any()]
    Wm = _automaton_matrix(Wn[left][:, :, :, right], "left")
    GL, GR = GLn[left], GRn[right]
    nb, D = GR.shape[0], GR.shape[1]
    GR = GR.reshape(nb * D, -1)

    def action(X):
        T = _close_left_with_automaton(GL, X, Wm)       # (b, o, L, r)
        d, DL = T.shape[1], T.shape[2]
        T = T.transpose(2, 1, 0, 3).reshape(DL * d, nb * D)
        return (T @ GR).reshape(DL, d, -1)
    return action


def h_ac_action(X, GLn, GRn, Wn):
    """`H_AC[n]` applied once to `X` (D,d,D), see `h_ac_operator`."""
    return h_ac_operator(GLn, GRn, Wn)(X)


def h_c_operator(GL_right_of_n, GR_n):
    """The map `C -> H_C[n][C]` on bond matrices (D,D):

        Y[L,R] = sum_a GL[a][l,L] C[l,r] GR[a][r,R]

    the zero-site effective Hamiltonian. Both environments are taken ON
    that bond -- the left one is the environment to the left of site n+1,
    the right one is the environment to the right of site n -- and the same
    channel index closes on both sides."""
    both = [a for a in range(GR_n.shape[0])
            if GL_right_of_n[a].any() and GR_n[a].any()]
    n, D = len(both), GR_n.shape[1]
    GLt = GL_right_of_n[both].transpose(0, 2, 1).reshape(n * D, D)
    GR = GR_n[both].reshape(n * D, D)

    def action(C):
        T = (GLt @ C).reshape(n, D, D).transpose(1, 0, 2).reshape(D, n * D)
        return T @ GR
    return action


def h_c_action(C, GL_right_of_n, GR_n):
    """`H_C[n]` applied once to `C` (D,D), see `h_c_operator`."""
    return h_c_operator(GL_right_of_n, GR_n)(C)


def h_two_site_action(theta, GLn, GRm, Wn, Wm):
    """`H2` applied to a two-site tensor `theta` (D,d_n,d_m,D) sitting on
    sites `n` and `m=n+1`:

        Y[L,o,q,R] = sum GL[n][a][l,L] theta[l,i,j,r]
                         W[n][a,i,o,c] W[m][c,j,q,b] GR[m][b][r,R]

    the two-site widening of `h_ac_action`, with the SAME channel-resolved
    environments -- so, unlike `vumps.py`'s own `_h_two_site_action` (which
    has to enumerate the on-site, intra-pair and two straddling bond terms
    as four separate diagrams, because its reach-1 environments are not
    channel-resolved), every term of `H` is already accounted for by the
    single contraction above. `c` is the channel the term is in *between*
    the two sites, which is exactly what makes the intra-pair bond term
    fall out for free rather than needing its own diagram.

    Only used by `subspace_expand` below, and only as a direction
    heuristic -- note in particular that any constant shift of `H` (the
    per-cell energy baseline `environments` subtracts, say) drops out of
    that use entirely, since it would contribute `c*theta`, whose overlap
    with the two null spaces is exactly zero."""
    Dw = Wn.shape[0]
    Y = np.zeros(theta.shape, dtype=np.result_type(
        theta, GLn, GRm, Wn, Wm))
    for a in range(Dw):
        if not GLn[a].any():
            continue
        # theta's left leg closed against GL[a]: einsum('lL,lijr->Lijr')
        TL = np.tensordot(GLn[a], theta, axes=([0], [0]))
        for c in range(Dw):
            slab_n = Wn[a, :, :, c]
            if not slab_n.any():
                continue
            T1 = np.einsum('io,lijr->lojr', slab_n, TL)
            for b in range(Dw):
                slab_m = Wm[c, :, :, b]
                if not slab_m.any() or not GRm[b].any():
                    continue
                T2 = np.einsum('jq,lojr->loqr', slab_m, T1)
                Y += np.tensordot(T2, GRm[b], axes=([3], [0]))
    return Y


# -- gauge update ------------------------------------------------------------

def update_AL_AR(AC, C_left, C_right):
    """New `(AL, AR)` for one site from its `AC` and the bond matrices on
    either side, via the orthogonal-Procrustes update: `AL` minimizes
    `||AC - AL @ C_right||` over isometric `AL`, `AR` minimizes
    `||AC - C_left @ AR||`.

    The multi-site case is where `vumps.py`'s single-site version needs
    generalizing rather than merely repeating: there, one `C` sits on both
    sides of the only site, so the same polar factor serves twice. Here the
    two bonds are different matrices, and using one for both silently
    gauges the state wrong."""
    D, d, _ = AC.shape
    U_l, _ = _polar(AC.reshape(D * d, D), side='right')
    U_cr, _ = _polar(C_right, side='right')
    AL_new = (U_l @ U_cr.conj().T).reshape(D, d, D)

    U_r, _ = _polar(AC.reshape(D, d * D), side='left')
    U_cl, _ = _polar(C_left, side='right')
    AR_new = (U_cl.conj().T @ U_r).reshape(D, d, D)
    return AL_new, AR_new


def gauge_mismatch(AC_list, C_list, AL_list, AR_list):
    """`max_n (||AC[n] - AL[n]C[n]|| + ||AC[n] - C[n-1]AR[n]||)/||AC[n]||`
    -- zero exactly at a fixed point. The max over the cell, not the mean:
    one badly gauged site in the cell is not converged, however well the
    others behave."""
    n_uc = len(AC_list)
    worst = 0.0
    for n in range(n_uc):
        D, d, _ = AC_list[n].shape
        left = AL_list[n].reshape(D * d, D) @ C_list[n]
        right = C_list[(n - 1) % n_uc] @ AR_list[n].reshape(D, d * D)
        nrm = np.linalg.norm(AC_list[n])
        if nrm <= 0:
            continue
        m = (np.linalg.norm(AC_list[n].reshape(D * d, D) - left)
             + np.linalg.norm(AC_list[n].reshape(D, d * D) - right)) / nrm
        worst = max(worst, float(m))
    return worst


# -- initial state -----------------------------------------------------------

def random_initial_state(D, dims, rng=None):
    """`(AL, AR, C)` lists for a cell whose sites have physical dimensions
    `dims`. Each `AL[n]` is made left-canonical and each `AR[n]`
    right-canonical individually, exactly as `vumps.py`'s own
    `_random_initial_state` does for its single supersite -- the two are
    deliberately NOT mutually consistent, which is the whole premise of the
    VUMPS iteration (it is the gauge mismatch between them that drives the
    updates, and starting from a consistent pair would be starting from a
    fixed point of nothing)."""
    if rng is None:
        rng = np.random.default_rng()
    AL, AR, C = [], [], []
    for d in dims:
        M = _random_normal(rng, (D * d, D))
        Q, _ = np.linalg.qr(M)
        AL.append(Q[:, :D].reshape(D, d, D))
        M2 = _random_normal(rng, (D, d * D))
        Q2, _ = np.linalg.qr(M2.conj().T)
        AR.append(Q2[:, :D].conj().T.reshape(D, d, D))
        C.append(np.eye(D, dtype=Q.dtype) / np.sqrt(D))
    return AL, AR, C


def grow_initial_state(D, dims, AL_old, AR_old, C_old, rng=None):
    """The same, warm-started from a converged smaller-`D` solution: embed
    it in the top-left block and fill the rest with small noise, then
    re-canonicalize. Mirrors `vumps.py`'s `_grow_initial_state`, and exists
    for the same measured reason -- a pure random start at large `D` lands
    in a bad basin often enough to matter, so the driver ramps `D` and
    warm-starts each step from the last."""
    if rng is None:
        rng = np.random.default_rng()
    D_old = AL_old[0].shape[0]
    AL, AR, C = [], [], []
    for n, d in enumerate(dims):
        def _embed(T_old):
            T = 0.05 * _random_normal(rng, (D, d, D))
            k = min(D, D_old)
            T[:k, :, :k] = T_old[:k, :, :k]
            return T
        A = _embed(AL_old[n])
        Q, _ = np.linalg.qr(A.reshape(D * d, D))
        AL.append(Q[:, :D].reshape(D, d, D))
        B = _embed(AR_old[n])
        Q2, _ = np.linalg.qr(B.reshape(D, d * D).conj().T)
        AR.append(Q2[:, :D].conj().T.reshape(D, d, D))
        Cn = np.zeros((D, D), dtype=_dtype_of(C_old[n], AL_old[n]))
        k = min(D, D_old)
        Cn[:k, :k] = C_old[n][:k, :k]
        Cn = Cn + 1e-3 * _random_normal(rng, (D, D))
        C.append(Cn / max(np.linalg.norm(Cn), 1e-300))
    return AL, AR, C


# -- subspace expansion ------------------------------------------------------
#
# `vumps.py`'s own `_subspace_expand` (after ITensorInfiniteMPS.jl's
# `subspace_expansion.jl`) picks the directions a bond dimension step grows
# into from `H` itself -- the SVD of `H2` projected into the two null spaces
# `AL`/`AR` do not reach -- instead of from the noise `grow_initial_state`
# pads with. It cannot change the state or the energy (both enlarged tensors
# stay exactly isometric and `C` is embedded with zeros in the new block),
# only how fast the next rung of the D-ramp converges: a wash on most models,
# and 4.6x faster plus 5x more accurate on the hardest one tested (see that
# function's own measurement table).
#
# That version only ever runs at n_uc <= 2, where the cell is GROUPED into
# one supersite and so has exactly one bond. Ungrouped, a cell has `n_uc` of
# them, and the reference's own driver is likewise a loop over every bond in
# the cell -- which is what this is. Two things generalize rather than
# repeat:
#
#   * the two null spaces at bond `n` come from DIFFERENT tensors (`AL[n]`
#     and `AR[n+1]`), where the grouped version takes both from its single
#     site's own `AL`/`AR`; and `AR[n]`'s new directions therefore come from
#     bond `n-1`, not from bond `n`.
#   * the last bond of the cell straddles the cell boundary, so its right
#     environment/automaton/tensor are site 0's -- of the NEXT cell, which by
#     cell periodicity is the same `GR[0]`/`W_list[0]`/`AR[0]` this cell
#     already holds.
#
# Every bond is grown by the SAME amount, so the state stays uniform-D and
# the rest of this module (which carries one `D`, not one per bond) needs no
# change. `keep` is therefore the min over bonds, and a bond that can supply
# nothing at all makes the whole expansion decline -- the caller falls back
# to noise-padding exactly as the grouped version's does.
#
# Measured the same way the grouped version's own table was, and read the
# same way: at `nrestarts=1` (which isolates the warm start -- with the
# default restart budget the driver's cost is dominated by the RANDOM
# attempts, which expansion does not touch), median over 5 independent
# (unseeded) runs, noise start -> expansion. `err` is the spread of
# |e - Bethe| across those 5 runs, which is the number that matters on the
# gapless model: not how fast it converges but whether it lands in the same
# place twice.
#
#   TFIM g=1.5    n_uc=1 D=4     79 ->  74 iters   (0.24s ->  0.16s)
#   TFIM g=1.5    n_uc=1 D=8    224 -> 244 iters   (1.42s ->  1.72s)
#   Heisenberg    n_uc=1 D=4   1602 ->1602 iters  (11.66s -> 11.24s)
#                                err 1.5e-2..4.0e-1 -> 1.5e-2..2.6e-1
#   Heisenberg    n_uc=1 D=8   2402 ->2402 iters  (56.56s -> 41.61s)
#                                err 1.1e-2..2.7e-1 -> 2.4e-3..5.4e-2
#   Heisenberg    n_uc=2 D=4    898 -> 860 iters   (4.13s ->  3.71s)
#                                err 2.1e-3..2.1e-3 -> 2.1e-3..2.1e-3
#   Heisenberg    n_uc=2 D=8   1701 -> 909 iters  (21.39s ->  4.96s)
#                                err 3.0e-4..3.0e-4 -> 4.0e-4..4.0e-4
#
# Same shape as the grouped module's own table, and worth stating as
# plainly: expansion is a wash on every row except the hard ones. The
# gapless Heisenberg chain at D=8 is where it pays -- 4.3x faster on the
# 2-site cell, and on the 1-site cell (where neither start converges within
# maxiter) 1.4x faster with the accuracy spread ~5x tighter at both ends.
# The n_uc=1 D=4 row is the honest counterexample: both starts scatter
# across two orders of magnitude there and neither is systematically
# better, so this does not rescue a search that was going to be a lottery.


def subspace_expand(result, W_list, dims, D_new, cutoff=1e-12):
    """`(AL, AR, C)` lists at bond dimension `D + keep`, grown from a
    converged `single_run` result at a smaller `D` by subspace expansion at
    every bond of the unit cell (see the section comment above).

    Returns None if no bond can supply a new direction at all (`D_new <= D`,
    an exhausted null space, or an `H2` with no weight outside the current
    subspace -- the last of which means the state is already exact at this
    `D`); the caller falls back to `grow_initial_state` there.

    `keep <= D_new - D`, so the caller must be prepared for a state SMALLER
    than it asked for and pad the remainder itself. It is never larger."""
    AL, AR, C = result["AL"], result["AR"], result["C"]
    GL, GR = result["GL"], result["GR"]
    n_uc = len(AL)
    D = AL[0].shape[0]
    k_want = D_new - D
    if k_want <= 0:
        return None

    per_bond = []
    for n in range(n_uc):
        m = (n + 1) % n_uc          # cell periodicity: see the note above
        NL = _null_space_left(AL[n])
        NR = _null_space_right(AR[m])
        if NL.shape[2] == 0 or NR.shape[0] == 0:
            return None
        theta = np.einsum('lpx,xy,yqr->lpqr', AL[n], C[n], AR[m])
        H2theta = h_two_site_action(theta, GL[n], GR[m], W_list[n], W_list[m])
        # <NL_a NR_b| H2 |theta>: both bras conjugate, hence conj on both
        # null-space factors.
        M = np.einsum('lpa,lpqr,bqr->ab', NL.conj(), H2theta, NR.conj())
        U, S, Vh = np.linalg.svd(M, full_matrices=False)
        per_bond.append((NL, NR, U, S, Vh))

    keep = k_want
    for _NL, _NR, _U, S, _Vh in per_bond:
        here = int(np.sum(S > cutoff * max(S[0], 1.0))) if S.size else 0
        keep = min(keep, here)
    if keep <= 0:
        return None

    Dn = D + keep
    AL_new, AR_new, C_new = [], [], []
    for n in range(n_uc):
        d = dims[n]
        NL, _NR, U, _S, _Vh = per_bond[n]
        T = np.zeros((Dn, d, Dn), dtype=_dtype_of(AL[n], NL, U))
        T[:D, :, :D] = AL[n]
        T[:D, :, D:] = np.einsum('lpa,ak->lpk', NL, U[:, :keep])
        AL_new.append(T)

        # AR[n]'s new LEFT directions live on the bond to its left, n-1.
        _NL2, NR, _U2, _S2, Vh = per_bond[(n - 1) % n_uc]
        Tr = np.zeros((Dn, d, Dn), dtype=_dtype_of(AR[n], NR, Vh))
        Tr[:D, :, :D] = AR[n]
        Tr[D:, :, :D] = np.einsum('kb,bqr->kqr', Vh[:keep, :], NR)
        AR_new.append(Tr)

        Cn = np.zeros((Dn, Dn), dtype=_dtype_of(C[n]))
        Cn[:D, :D] = C[n]
        C_new.append(Cn)
    return AL_new, AR_new, C_new


def _warm_start(prev, W_list, dims, D_cur, rng):
    """The ramp's first attempt at `D_cur`, grown from the previous rung's
    own best result: subspace expansion where it can supply the directions,
    noise-padding (`grow_initial_state`) for whatever it cannot -- an
    exhausted null space, or an SVD keeping fewer directions than the ramp
    step asks for. Never worse than the pure-noise start it replaces: the
    fallback IS that start. Mirrors `vumps.py`'s own `warm_start`."""
    expanded = subspace_expand(prev, W_list, dims, D_cur)
    if expanded is None:
        return grow_initial_state(D_cur, dims, prev["AL"], prev["AR"],
                                   prev["C"], rng)
    AL_e, AR_e, C_e = expanded
    if AL_e[0].shape[0] < D_cur:
        return grow_initial_state(D_cur, dims, AL_e, AR_e, C_e, rng)
    return AL_e, AR_e, C_e


# -- the iteration -----------------------------------------------------------

def single_run(W_list, dims, D, tol, maxiter, niter_lanczos, init=None,
                rng=None, hunit=None):
    """One sequential multi-site VUMPS attempt.

    `hunit` is the Hamiltonian's own unit (`vumps._hamiltonian_unit`),
    which the local solves measure their residual in (see
    `_lanczos_ground_state`'s `scale`); None keeps the old
    max(1,|lambda|) test, which is neither free of the units nor of an
    energy offset (2026-09-25b audit, finding 24).

    Each iteration builds the environments once for the whole cell and then
    sweeps it, solving `H_AC[n]` at every site and `H_C[n]` at every bond,
    and updating `(AL[n], AR[n])` from the results. That is the "sequential"
    structure the linear-scaling literature describes (arXiv:2003.01142) and
    that TeNPy implements as a `Sweep` over the unit cell -- as opposed to
    one grouped eigenproblem of dimension `D * prod(d_p) * D`.

    Returns a dict with the converged tensors, environments and diagnostics
    (a plain dict rather than a class: `vumps.py` owns the public
    `VUMPSResult`, and this is the piece it wraps)."""
    if rng is None:
        rng = np.random.default_rng()
    n_uc = len(W_list)
    if init is None:
        AL, AR, C = random_initial_state(D, dims, rng)
    else:
        AL, AR, C = [list(x) for x in init]

    AC = [AL[n].reshape(-1, D) @ C[n] for n in range(n_uc)]
    AC = [AC[n].reshape(D, dims[n], D) for n in range(n_uc)]

    converged, mismatch, it = False, float('inf'), 0
    GL = GR = None
    e_cell = 0.0
    # the inner solves follow the mismatch, as in vumps._vumps_single_run
    inner, warm = _InnerTolerance(tol, maxiter), {}
    accelerate = _StallAccelerator()
    for it in range(maxiter):
        # C[n_uc-1] is the cell BOUNDARY bond -- by periodicity both the
        # cell's right edge (where r_AL lives) and its left edge (where
        # l_AR does) -- and is passed as the fixed points to fall back on
        # when the eigensolver's are ambiguous. See _bond_fixed_points.
        GL, GR, e_cell = environments(AL, AR, W_list, D, C_cell=C[n_uc - 1],
                                      rtol=inner.rtol, warm=warm)

        AC_new, C_new = [None] * n_uc, [None] * n_uc
        for n in range(n_uc):
            hac = h_ac_operator(GL[n], GR[n], W_list[n])

            def _hac(x, n=n, hac=hac):
                return hac(x.reshape(D, dims[n], D)).reshape(-1)
            # residual_tol rather than the default eigenVALUE test, for
            # the same reason vumps.py's own single run uses it: the
            # convergence criterion below is a norm difference between
            # independently-solved eigenVECTORS, whose accuracy the
            # eigenvalue test caps at ~sqrt(tol). See
            # `_lanczos_ground_state`'s own docstring.
            _e, v = _lanczos_ground_state(_hac, AC[n].reshape(-1),
                                           niter=niter_lanczos,
                                           residual_tol=inner.lanczos,
                                           scale=hunit)
            AC_new[n] = v.reshape(D, dims[n], D)
            # ... and the same sign alignment: each solve is warm-started
            # from its own previous vector, so aligning against that start
            # keeps every AC[n]/C[n] pair mutually consistent.
            if np.vdot(AC[n], AC_new[n]).real < 0:
                AC_new[n] = -AC_new[n]
            # H_C[n] lives on the bond to the right of site n: its left
            # environment is the one to the left of site n+1 (which is
            # GL[n+1], or the next cell's GL[0] when n is the last site),
            # its right environment is GR[n].
            GL_bond = GL[(n + 1) % n_uc] if n + 1 < n_uc else \
                _push_cell_left(GL[n], [AL[n]], [W_list[n]])

            hc = h_c_operator(GL_bond, GR[n])

            def _hc(x, hc=hc):
                return hc(x.reshape(D, D)).reshape(-1)
            _e2, vc = _lanczos_ground_state(_hc, C[n].reshape(-1),
                                             niter=niter_lanczos,
                                             residual_tol=inner.lanczos,
                                             scale=hunit)
            C_new[n] = vc.reshape(D, D)
            if np.vdot(C[n], C_new[n]).real < 0:
                C_new[n] = -C_new[n]

        mismatch = gauge_mismatch(AC_new, C_new, AL, AR)
        AC, C = AC_new, C_new
        old = (list(AL), list(AR))
        for n in range(n_uc):
            AL[n], AR[n] = update_AL_AR(AC[n], C[(n - 1) % n_uc], C[n])
        if inner.update(mismatch):
            converged = True
            break
        if it < maxiter - 1:
            AL, AR = accelerate(mismatch, old, (AL, AR),
                                [C[n - 1] for n in range(n_uc)], C)

    # Refresh against the FINAL AL/AR: the environments and energy above
    # were built from this iteration's INPUT tensors, one update behind
    # what is being returned. Same reason vumps.py's own single run does a
    # final `_environments` call after its loop.
    GL, GR, e_cell = environments(AL, AR, W_list, D, C_cell=C[n_uc - 1],
                                  warm=warm)
    return dict(AL=AL, AR=AR, C=C, AC=AC, GL=GL, GR=GR, e_cell=e_cell,
                converged=converged, niter=min(it + 1, maxiter),
                mismatch=mismatch)


def _d_ramp(D):
    """1, 2, 4, ..., D -- the bond dimensions solved at on the way to `D`.
    Same doubling ladder as `vumps.py`'s own `_d_ramp`, and for the same
    reason: a pure random start at large `D` lands in a bad basin often
    enough to matter, while ramping one integer at a time would make the
    driver O(D^4) with the ramp, not the target solve, dominating."""
    ramp, d = [], 1
    while d < D:
        ramp.append(d)
        d *= 2
    ramp.append(D)
    return ramp


def ground_state(W_list, dims, D, tol=1e-10, maxiter=800, niter_lanczos=40,
                  nrestarts=4, verbose=False, rng=None, hunit=None):
    """Sequential multi-site VUMPS with the same restart/D-ramp discipline
    `vumps.py`'s own driver uses -- warm-start each rung of the ramp from
    the previous one, try up to `nrestarts` attempts per rung (3 below the
    target `D`, fewer once `vumps._rung_settled`), keep the best
    (`vumps._better_attempt`), and spend a
    bounded extra budget if a larger `D` came out ABOVE an already-known
    smaller-`D` energy, which the variational principle forbids and which
    is a real, reachable outcome of a restart search rather than a
    hypothetical.

    `hunit`: the Hamiltonian's own unit, passed to `single_run` and used
    for the safety net's energy margin (`vumps.vumps_ground_state` passes
    `vumps._hamiltonian_unit`; None is a unit of 1 there and the old
    residual test in the solves).

    Returns the same dict `single_run` does."""
    if rng is None:
        rng = np.random.default_rng()
    # an energy margin, so below unit scale in the Hamiltonian's unit: an
    # absolute 1e-6 could never fire below units of about 1e-6 (2026-09-25b
    # audit, finding 24, by reading); the old 1e-6 at a unit of 1 or more
    unit = hunit if hunit is not None else 1.0
    margin = 1e-6 * min(1.0, unit)
    W_list = uniform_automaton(W_list)
    failure = [None]      # the last exception of an attempt

    def key(res):
        return res["e_cell"], res["converged"], res["mismatch"]

    def better(a, b, final):
        if a is None:
            return b
        if b is None:
            return a
        return a if _better_attempt(key(a), key(b), final, unit) else b

    def solver(W_list):
        """`rung(D_cur, prev, low)` of `vumps._climb_ramp` on `W_list`."""
        def attempt(D_cur, init, tol, maxiter):
            try:
                return single_run(W_list, dims, D_cur, tol, maxiter,
                                   niter_lanczos, init=init, rng=rng, hunit=hunit)
            except (RuntimeError, np.linalg.LinAlgError, ValueError) as exc:
                # A degenerate transfer-matrix spectrum, ARPACK (its error is
                # a RuntimeError), a singular regularized solve or a
                # decomposition of numbers that are not finite: recoverable
                # by retrying from a different random start, exactly as
                # vumps.py's own driver treats it. Anything else is a bug and
                # is raised.
                failure[0] = exc
                if verbose:
                    print("vumps_ms D={} attempt failed: {!r}".format(D_cur, exc))
                return None

        def rung(D_cur, prev, low):
            final = D_cur == D
            n_here, stops = _rung_attempts(D_cur, final, nrestarts)
            settings = _rung_settings(final, tol, maxiter)
            local, done = None, []
            for i in range(n_here + final * _RESCUE_STARTS):
                if stops and _rung_settled(done, unit) or (
                        i >= n_here and done):
                    break
                init = None
                if i == 0 and prev is not None:
                    init = _warm_start(prev, W_list, dims, D_cur, rng)
                res = attempt(D_cur, init, *settings)
                if res is not None:
                    done.append((res["e_cell"], res["converged"]))
                local = better(res, local, final)
            if local is None:
                if not final:
                    # a smaller rung gives only a start: go on without it
                    return prev
                raise RuntimeError(
                    "vumps_ms.ground_state: every attempt at D={} failed -- try "
                    "increasing nrestarts (last failure: {!r})".format(
                        D_cur, failure[0])) from failure[0]
            if low is not None and local["e_cell"] > low + margin:
                for _ in range(2 * nrestarts):
                    if local["e_cell"] <= low + margin:
                        break
                    init = (grow_initial_state(D_cur, dims, prev["AL"], prev["AR"],
                                                prev["C"], rng)
                            if prev is not None else None)
                    local = better(attempt(D_cur, init, *settings), local, final)
            if verbose:
                print("vumps_ms D={}: e_cell={} converged={}".format(
                    D_cur, local["e_cell"], local["converged"]))
            return local
        return rung

    W_real = _real_copies(W_list)
    best = _climb_ramp(_d_ramp(D), solver(W_list),
                       None if W_real is None else solver(W_real),
                       lambda res: res["e_cell"], unit,
                       lambda res: (res["AL"], res["C"][-1]))
    if W_real is not None:
        # the rest of the engine holds complex128 arrays
        for name in ("AL", "AR", "C", "AC", "GL", "GR"):
            best[name] = [np.asarray(a, dtype=complex) for a in best[name]]
    return best


# -- observables -------------------------------------------------------------

def onsite_expectation(AC_list, sites_uc, opname, p):
    """`<opname>` at site `p` of the cell.

    `AC[p]` is already the exactly normalized single-site reduced state by
    construction of the mixed canonical gauge (everything to its left
    contracts to the identity through `AL`, everything to its right through
    `AR`) -- Vanderstraeten, Haegeman & Verstraete, arXiv:1810.07006
    Eq.(34) -- so this is a plain contraction, with no eigenproblem and no
    grouping. Same formula `vumps.onsite_expectation` uses; the only
    difference is that the relevant `AC` is picked out of the cell rather
    than embedded into a supersite operator."""
    M = sites_uc.site_type(p + 1).matrix(opname)
    AC = AC_list[p]
    AC_op = idmrg_exc._apply_op_ket(M, AC)
    val = np.tensordot(np.conj(AC), AC_op, axes=([0, 1, 2], [0, 1, 2]))
    nrm = np.tensordot(np.conj(AC), AC, axes=([0, 1, 2], [0, 1, 2])).real
    return complex(val / nrm)


def two_point_correlator(AC_list, AR_list, sites_uc, n_uc, opname_i, p_i,
                          opname_j, r):
    """`<opname_i(p_i) opname_j(p_i + r)>`, `r` in physical sites.

    Puts the mixed-gauge centre at `p_i` (so `AC[p_i]` carries the exact
    normalization and everything to its left is already the identity), then
    walks right through `AR` -- which is exactly right-orthonormal, so the
    tail beyond the second operator closes to the identity with no
    eigenproblem either. Positions advance through the cell modulo `n_uc`,
    and the site TYPE at each position is set by `position % n_uc`.

    The endpoint matrices, the ordering sign and whether a Jordan-Wigner
    string is open all come from `idmrg._term_site_matrices` -- the same
    helper that builds the Hamiltonian's own two-site terms -- so a
    correlator and the Hamiltonian cannot disagree about the fermionic
    convention. Parity-even operators come back stringless, reproducing the
    plain bosonic formula exactly."""
    if r < 0:
        raise ValueError("two_point_correlator: r must be >= 0, got {}".format(r))
    term = [1.0, [opname_i, p_i], [opname_j, p_i + r]]
    _rel, coef, mats, ferm = idmrg._term_site_matrices(term, sites_uc, n_uc)
    strung = ferm[0] if r > 0 else False

    if r == 0:
        # Same-site: compose the two matrices (M_j @ M_i, idmrg's own r=0
        # convention) and measure as a one-site expectation.
        M = mats[1] @ mats[0] if len(mats) > 1 else mats[0]
        AC = AC_list[p_i % n_uc]
        AC_op = idmrg_exc._apply_op_ket(M, AC)
        val = np.tensordot(np.conj(AC), AC_op, axes=([0, 1, 2], [0, 1, 2]))
        nrm = np.tensordot(np.conj(AC), AC, axes=([0, 1, 2], [0, 1, 2])).real
        return complex(coef * val / nrm)

    AC = AC_list[p_i % n_uc]
    X = _push_left(np.eye(AC.shape[0], dtype=complex), AC, mats[0])
    # Divide out AC's own norm once, so the walk below closes at 1.
    nrm = np.tensordot(np.conj(AC), AC, axes=([0, 1, 2], [0, 1, 2])).real
    for step in range(1, r + 1):
        pos = p_i + step
        A = AR_list[pos % n_uc]
        if step == r:
            M = mats[1]
        elif strung:
            M = sites_uc.site_type(pos % n_uc + 1).matrix("F")
        else:
            M = None
        X = _push_left(X, A, M)
    return complex(coef * np.trace(X) / nrm)
