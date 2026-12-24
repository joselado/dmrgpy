"""Quasiparticle / tangent-space excitation ansatz (Haegeman et al.) on top
of a converged VUMPS ground state (vumps.py's own VUMPSResult) -- gives a
momentum-resolved dispersion E(k) for the lowest "single-mode" excitation(s)
above the ground state, from which a scalar gap (min_k E(k)) can be
extracted.

== Why this, not the cheaper "diagonalize the converged superblock" idea ==

An infinite, translationally-invariant chain's excitations form a momentum-
resolved continuum/band, not a single discrete state the way a finite chain
has -- so "the first excited state" is the standard single-mode/quasiparticle
ansatz: a tangent-space vector

    |Phi_k(X)> = sum_n e^{ikn} |...A_L A_L B_n(X) A_R A_R...>

with the SAME excitation tensor B (a function of a free matrix X) inserted at
every unit-cell position n, weighted by momentum k, and the ground state
written in the mixed gauge {A_L, A_R, C} (A_L left of the insertion, A_R
right of it, C the bond matrix between them in the k=0/no-insertion case).
This is the textbook mixed-gauge tangent-space excitation (Vanderstraeten,
Haegeman, Verstraete, "Tangent-space methods for uniform matrix product
states", arXiv:1810.07006, Sec. 6), not an approximation reusing a growing
algorithm's own truncated environments.

== Scope ==

- Any n_uc: this module only ever sees the grouped cell, one supersite of
  physical dimension d_g=prod(d_p). vumps.py solves n_uc in {1, 2} in that
  form, and vumps.grouped_state folds the per-site tensors of the
  sequential solver into it.
  Momentum k is per unit cell.
- Couplings of any finite reach. One that reaches past the next supersite
  passes through more than one pending channel of the automaton, and those
  transitions are the `links` of the environment (`_pending_links`).
- gs_method="vumps" only, on itensor_version="python" and, through
  `environment_from_mixed_gauge`, on the snapshot of a v3 session -- unlike
  the growing/infinite-size algorithm (pyitensor/idmrg.py), VUMPS solves
  directly at a fixed target bond dimension D in the thermodynamic limit
  and returns the mixed-gauge {AL,AR,C,GL,GR} representation this
  ansatz needs with no reconstruction step (see vumps.py's own module
  docstring).
- Any bond dimension D>=1 -- unlike an earlier, now-superseded version of
  this module (see "History" below), a genuinely entangled (D>1) ground
  state is fully supported.

== Algorithm (mirrors MPSKit.jl's own architecture) ==

Given AL, AR, C, GL, GR (vumps.VUMPSResult, already validated: GL/GR are
the ordinary, momentum-independent "Hamiltonian to the left/right of a cut"
environments, built the same way idmrg_excitations' own historical Lh/Rh
were, but from the mixed-gauge AL/AR rather than a single uniform-gauge
tensor) and the grouped automaton W (S/F/pending-channel finite-state
Hamiltonian, `idmrg._build_periodic_mpo`'s own construction):

1. Null-space gauge fixing: V_L (isometry, V_L^dagger @ AL_mat = 0,
   V_L^dagger @ V_L = I) via scipy.linalg.null_space -- the excitation
   tensor is B(X) = reshape(V_L @ X, AL.shape). No r-weighted metric
   reduction is needed here (unlike an earlier, uniform-gauge version of
   this module) -- the mixed-gauge tangent-space norm <Phi'|Phi> =
   tr(X'^dagger X) is trivially Euclidean, since gauge is split exactly at
   the excitation on both bra and ket (Vanderstraeten et al., Sec. 6.1).
2. GL_full/GR_full: the FULL channel-resolved (not just F/S-projected)
   background environments -- {S: I, F: GL, pending_p: Lvec_a_p} and
   {F: I, S: GR, pending_p: Rvec_b_p} respectively (Lvec_a/Rvec_b:
   vumps._precompute_bond_environments' own one-more-site bond content).
   `_full_channel_contraction` assembles "left_full * ket * H[site] *
   right_full" from these -- reusing it with (GL_full, X, GR_full) exactly
   reproduces vumps._h_ac_action(X,GL,GR,bond_envs,h1) (confirmed
   directly, to ~1e-16, before trusting it for the momentum-dependent
   pieces below).
3. GBL(k)/GBR(k): the momentum-summed, channel-resolved "the excitation
   already happened somewhere to the left/right" environments -- MPSKit's
   own `lBs`/`rBs` (src/environments/qp_envs.jl), built here as an
   explicit, self-consistent (period-1, since the unit cell is a single
   grouped supersite) linear fixed-point solve per momentum, mirroring how
   `_full_channel_contraction`'s own recursion for the *ordinary*
   background (GL_full/GR_full) already resums an infinite sum via a
   single regularized linear solve -- see `_build_GBL`/`_build_GBR`'s own
   docstrings for the exact recursion and the two subtle, previously
   error-prone points it depends on (the momentum-phase direction, and the
   E_RL/E_LR *mixed*-transfer fixed points used to regularize the k=0
   sector).
4. H_eff(k)[X] -- exactly 3 terms (MPSKit's own
   `_effective_excitation_local_apply`, `algorithms/excitation/
   quasiparticleexcitation.jl`): "B in center"
   (`_full_channel_contraction(GL_full, B, GR_full, ...)`), "B to the
   left" (`_full_channel_contraction(GBL, AR, GR_full, ...)`), "B to the
   right" (`_full_channel_contraction(GL_full, AL, GBR, ...)`) -- see
   `_h_eff_action_reference`, which is this list as written.
   `_h_eff_action`, the one the solvers call, is the same map with every
   transfer applied to its (D, D) matrix site by site.
5. H_eff(k)[X] = lambda(k) * X, an ordinary (not generalized -- see point 1)
   Hermitian eigenproblem of size Dx*D (Dx=D*(d_g-1)), solved directly.
   `lambda_AC` (H_AC's own Rayleigh quotient on the converged AC=AL@C,
   *not* the ground state's physical energy density e_cell=lambda_AC-
   lambda_C -- see `ExcitationEnvironment`'s own docstring) is subtracted
   from every eigenvalue to give the excitation energy above the ground
   state.

== Fermionic chains ==

The MPS is in the Jordan-Wigner language, so an excitation that changes the
fermion parity carries the parity P of every cell to its left: P.AL in
place of AL to the left of B. A chain with fermionic sites therefore has
two tangent spaces, the parity-even one above and the parity-odd one with
this string, and `excitation_energies` returns the lowest levels over
both. Which vectors of each space are kept is read off the ground state
(whether P.AL is a gauge transform of AL or another ground state); see the
section "Fermionic chains: the two parity sectors of the tangent space"
below.

This file's numeric conventions ((ket,bra) index ordering, M[i,o]
operator-insertion convention, the S/F/pending automaton channel layout)
are shared verbatim with vumps.py (which imports this module's primitives
as `idmrg_exc.*`) and idmrg.py (`_apply_transfer`,
`_apply_transfer_from_left`, `_dominant_right_fixed_point`,
`_dominant_left_fixed_point`).

== History ==

An earlier version of this module implemented a hand-derived, closed-form-
resummed diagram list on top of a single uniform-gauge tensor from
idmrg.py's growing algorithm, and was exact at D=1 but wrong (anomalously
suppressed dispersion) at D>1 despite eight independent investigation
passes (see `git log` on this file, and
`docs/idmrg_excitation_mpskit_port_plan.md`). That investigation's own
conclusion -- stop patching the diagram list, rewrite from scratch
mirroring MPSKit.jl's actual (not just published-equation) architecture,
on top of a genuine mixed-gauge {AL,AR,C} ground state -- is what this
version implements. Getting it working at D>1 additionally required two
further fixes, made while validating this module directly against an
independently-converged MPSKit.jl D=2 TFIM state (reproducible via
`docs/idmrg_excitation_mpskit_port_plan.md`'s own "Environment" section):
a real, pre-existing sign bug in vumps.py itself (`_solve_left_
environment`/`_solve_right_environment`/`_energy_density_and_source_from_
left`/`_right` were all missing a conjugate on the dominant fixed point
used to close an `apply_transfer_from_left`/`apply_transfer` output --
invisible at D=1, where that fixed point is always real, see vumps.py's
own docstrings at those functions for the derivation), and the
`lambda_AC`-not-`e_cell` renormalization point above. With both fixes, the
D=2 TFIM dispersion matches MPSKit's own D=2 result to 6 significant
figures at every momentum tested, and H_eff(k) is Hermitian to machine
precision, at D=1, 2 and 3.
"""

import numpy as np
from scipy.linalg import lu_factor, lu_solve
from scipy.linalg import null_space as _null_space

from . import idmrg

# Automaton channel positions, matching idmrg._build_periodic_mpo's own
# fixed convention (chans[p][0]="S", chans[p][1]="F").
_S_IDX = 0
_F_IDX = 1


def is_reach_one(W):
    """False if the grouped automaton W has any nonzero entry directly
    connecting two distinct "pending" channels (anything other than
    _S_IDX/_F_IDX) -- the signature of a bond term with reach>1 (see
    idmrg._build_periodic_mpo's own "propagates one more site" branch, only
    reachable when a term's reach exceeds 1 unit cell). Read directly off
    the grouped automaton's own array rather than by re-inspecting the
    original Hamiltonian term lists, so it also sees a longer-range term
    written as `get_operator(name, i, group=c)` for a cell offset c>1, which
    idmrg.py's own automaton builder happily accepts.

    `vumps.vumps_ground_state` uses this to *dispatch* (the sequential
    multi-site solver, pyitensor/vumps_ms.py, keeps full channel-resolved
    environments and so handles any finite reach; the grouped reach-1
    specialization there does not).
    """
    Dw = W.shape[0]
    pending = [c for c in range(Dw) if c not in (_S_IDX, _F_IDX)]
    for p in pending:
        for q in pending:
            if not np.allclose(W[p, :, :, q], 0):
                return False
    return True


def _pending_channels(W):
    """[(mat_a, mat_b), ...] -- one pair per pending automaton channel,
    mat_a = the S->pending transition matrix (applied at the bond's own
    "earlier"/rel_a site), mat_b = the pending->F transition matrix (applied
    at the "later"/rel_b site) -- both read directly off the grouped
    automaton's array (W[chan_l, s_in, s_out, chan_r], idmrg._build_periodic_mpo's
    own axis convention), already in the M[i,o] convention idmrg._op_transfer
    uses (i=phys_in, o=phys_out)."""
    Dw = W.shape[0]
    out = []
    for p in range(Dw):
        if p in (_S_IDX, _F_IDX):
            continue
        out.append((W[_S_IDX, :, :, p], W[p, :, :, _F_IDX]))
    return out


def _pending_links(W):
    """[(i, j, mat), ...]: the transitions between two pending channels of
    the automaton, i and j in the enumeration of `_pending_channels`. A
    coupling that reaches R > 1 cells passes through R-1 of them, a
    nearest-cell one through none."""
    ps = [p for p in range(W.shape[0]) if p not in (_S_IDX, _F_IDX)]
    return [(i, j, W[p, :, :, q]) for i, p in enumerate(ps)
            for j, q in enumerate(ps) if np.any(np.abs(W[p, :, :, q]) > 0)]


def _channel_order(links, n):
    """The `n` pending channels in an order where every link goes from an
    earlier one to a later one. It exists, since a term of finite reach
    never comes back to a channel."""
    before = [set() for _ in range(n)]
    for i, j, _mat in links:
        before[j].add(i)
    order = []
    while len(order) < n:
        ready = [j for j in range(n) if j not in order
                 and before[j] <= set(order)]
        if not ready:
            raise RuntimeError("idmrg_excitations: the pending channels of "
                               "the automaton have a cycle")
        order += ready
    return order


def _onsite_matrix(W):
    """The direct S->F transition matrix -- this supersite's own onsite
    Hamiltonian content (M[i,o] convention), all-zero if there is none."""
    return W[_S_IDX, :, :, _F_IDX]


def _null_space_left(A):
    """V_L: (D*d_g, D*(d_g-1)) isometry spanning the null space of A_mat's
    own adjoint (A reshaped to (D*d_g, D)) -- i.e. V_L^dagger @ A_mat = 0,
    V_L^dagger @ V_L = I -- the standard left-gauge-fixing condition for the
    tangent-space excitation tensor B(X) = reshape(V_L @ X, A.shape)."""
    D, d_g, Dr = A.shape
    A_mat = A.reshape(D * d_g, Dr)
    V_L = _null_space(A_mat.conj().T)
    expected = D * d_g - Dr
    if V_L.shape[1] != expected:
        raise RuntimeError(
            "idmrg_excitations: the ground-state tensor's null space has "
            "dimension {}, expected {} (D*d_g - D) -- the left-canonical "
            "tensor is not full rank (a degenerate/non-injective ground "
            "state), which this module does not support.".format(
                V_L.shape[1], expected))
    return V_L


# Every contraction in this section is written with np.tensordot/@ rather
# than np.einsum. These four helpers are the innermost loops of *every*
# infinite-chain code path (idmrg.py's growth loop, vumps.py's H_AC/H_C
# Lanczos matvecs, this module's own excitation ansatz), and np.einsum
# without optimize= runs numpy's own c_einsum kernel, which never dispatches
# to BLAS: profiling a single VUMPS macro-iteration on a 2-site native-
# spinful chain (D=8, d_g=16) spent 7.2s of its 12.0s total inside c_einsum
# across ~102k calls. Measured per-call, on those exact shapes: _apply_op_ket
# 142us -> 37us, _cap_right 75us -> 14us, _op_transfer_matrix 563us -> 98us,
# and the gap *grows* with D (at D=30 _apply_op_ket is 1647us -> 164us, 10x).
# The tensordot forms below are index-for-index the same contractions -- the
# einsum subscripts they replace are kept in each docstring.


def _op_transfer_matrix(ket, bra, M=None):
    """E4[l,L,r,R] for an explicit ket/bra pair (D,d,D arrays, not
    necessarily the same tensor), with an explicit dense operator matrix M
    (M[i,o] convention, applied to the ket's physical leg only -- same
    convention as idmrg._op_transfer's own `einsum('io,lir->lor', M, A)`)
    -- M=None means plain identity/no operator. Reusing this exact
    convention (rather than a fresh derivation) is what lets every
    downstream contraction here feed straight into
    idmrg._apply_transfer/_apply_transfer_from_left unchanged."""
    if M is not None:
        ket = _apply_op_ket(M, ket)
    # einsum('lpr,LpR->lLrR', ket, conj(bra)): contract only over the
    # physical leg p, then reorder the four open legs into (l,L,r,R).
    #
    # np.ascontiguousarray, and it is not cosmetic: `.transpose` returns a
    # stride-permuted VIEW that is not C-contiguous, and every consumer of
    # this tensor (idmrg._apply_transfer, _apply_transfer_from_left)
    # immediately does `E4.reshape(chi*chi, -1)` -- which numpy cannot do
    # on a non-contiguous array without materializing a full chi^4 copy.
    # These tensors are built ONCE and then applied thousands of times
    # inside the iterative solves in vumps.py's _solve_left_environment/
    # _solve_right_environment, so that copy was being paid per iteration
    # for an operator that never changes: cProfile attributed 41% of a
    # D=24 VUMPS ground-state solve to `ndarray.reshape` called from
    # exactly those two functions. Paying the copy once here instead is
    # 1.3x/1.8x/2.6x end-to-end at D=16/24/32, and cannot change any
    # arithmetic -- the reshape was copying into a contiguous buffer
    # anyway. Same mistake, same fix as kernels.py:398's own note on the
    # finite-chain matvec ("since a transposed array is generally not
    # contiguous, that `.reshape` forces a full copy of the operator
    # tensor each time, not a view").
    return np.ascontiguousarray(
        np.tensordot(ket, np.conj(bra), axes=([1], [1])).transpose(0, 2, 1, 3))


class _SiteTransfer:
    """The transfer of a ket tensor against a bra tensor, both (D,d,D),
    applied to (D,D) matrices site by site, O(D^3 d). The (D,D,D,D) tensor
    of `_op_transfer_matrix`, 650 MB at D=80, is built only when a solve
    asks for the matrix."""

    def __init__(self, ket, bra):
        self.ket, self.bra = ket, bra

    def right(self, X):
        """`idmrg._apply_transfer(E, X)`."""
        return idmrg._apply_site_transfer(self.ket, None, X, bra=self.bra)

    def left(self, X):
        """`idmrg._apply_transfer_from_left(E, X)`."""
        return idmrg._apply_site_transfer_from_left(self.ket, None, X,
                                                    bra=self.bra)

    def apply(self, side):
        return self.left if side == "left" else self.right

    def matrix(self, side):
        """The (D*D, D*D) matrix of `apply(side)`."""
        n = self.ket.shape[0] ** 2
        T = _op_transfer_matrix(self.ket, self.bra).reshape(n, n)
        return T.T if side == "left" else T


def _apply_op_ket(M, T):
    """T (D,d,D) with operator M (M[i,o] convention) applied to its
    physical leg -- M=None returns T unchanged."""
    if M is None:
        return T
    # einsum('io,aic->aoc', M, T): T's physical leg against M's *in* leg,
    # M's *out* leg then moved back into the physical slot. Written as a
    # broadcasting matmul over T's leading (bond) axis rather than
    # np.tensordot: at these sizes np.tensordot's own Python-level shape
    # bookkeeping costs more than the arithmetic (measured 52us vs 26us per
    # call at D=8, d_g=16 -- and this is the single most-called helper here).
    return M.T @ T


def _cap_right(T, R):
    """T (D,d,D) with its right bond contracted against a (D,D) matrix R
    (ket-type contraction, i.e. R's *first* index matches T's right bond)
    -- used to close T's right bond against a fixed point/environment while
    keeping T's own (left, phys) legs open."""
    # einsum('aoc,cb->aob', T, R): a plain matrix product on T's last leg.
    return (T.reshape(-1, T.shape[2]) @ R).reshape(T.shape[0], T.shape[1], -1)


def _cap_left(L, T):
    """T's left bond contracted against a (D,D) matrix L: L's *first*
    index matches T's left bond (ket-type), L's *second* index becomes the
    new left index. NOT symmetric with `_cap_right` -- L and T play
    structurally different roles here (confirmed by direct derivation
    against idmrg.onsite_expectation's own one-site formula; see git
    history for the transpose bug this once caught)."""
    # einsum('ba,boc->aoc', L, T): contract L's *first* index against T's
    # left leg (see the docstring -- deliberately not the mirror of
    # _cap_right), leaving L's second index as the new left leg. One gemm
    # on T flattened to (left, phys*right), for the same reason
    # _apply_op_ket avoids np.tensordot (42us -> 17us at D=8, d_g=16).
    return (L.T @ T.reshape(T.shape[0], -1)).reshape(T.shape)


# (D*D)-sized linear systems below this size are solved by building the
# map densely and calling np.linalg.solve; above it, iteratively (GMRES on
# the same matvec). The dense build costs D*D applications of the action
# plus an O(D^6) solve, which is what made VUMPS impractical at the bond
# dimensions this module's own docstrings assume: profiling a D=12 run
# spent 5.6s of ~20s inside _dense_linear_map alone, and the cost grows
# like D^6. The threshold is deliberately low rather than "large enough to
# never trigger" -- a test monkeypatches it to 0 to check the two paths
# agree (see tests/test_infinite_chain.py).
_DENSE_SOLVE_MAX = 64

# Relative residual demanded of the iterative solve. This has to be far
# tighter than a typical GMRES default: the environments it computes feed
# straight into the reported energy density, which the infinite-chain tests
# compare at 1e-8..1e-10.
_ITERATIVE_SOLVE_RTOL = 1e-13

# The same dense-vs-iterative decision for `_channel_resolvent`, which needs
# its OWN, much higher threshold than `_solve_linear_map`'s -- the two solve
# genuinely different problems. `_solve_linear_map` is a one-shot solve, so
# there is nothing to amortize an O(D^6) factorization over and the dense
# build is pure overhead. `_channel_resolvent` returns a *reusable* solve
# callable that one `excitation_energies` call invokes ~2 per H_eff
# application; with the per-momentum cache (`_resolvents_for`) the LU
# factorization is paid once and every later solve is two triangular solves,
# which beats re-running GMRES to 1e-13 every time by a wide margin. So the
# threshold here is set by *memory*, not by flops: D*D=2048 is a
# (2048, 2048) complex factorization, ~67 MB.
_RESOLVENT_DENSE_MAX = 2048

# `excitation_energies` builds H_eff(k) densely at or below this dimension
# (dim = D*D*(d_g-1)) and uses an iterative eigensolver above it. The
# timings below are for a matrix built one column at a time; it is built
# from stacks of columns (`_build_H_eff_dense`), about twice as fast at
# dim=144, so the crossover is higher than they say. Below the threshold,
# assembling the matrix costs `dim` applications of `_h_eff_action` plus a
# dim^3 diagonalization, which is genuinely cheaper -- and exact -- for the
# small cases the test suite is full of; above it the assembly is what
# dominates, since the iterative solve's cost is set by ARPACK's own
# iteration count rather than by `dim`. That count is NOT small: measured on
# a D=12 TFIM chain (dim=144), n=2 took ~155-225 applications per momentum,
# not the "few tens" a first estimate suggests -- which is exactly why the
# threshold sits where it does rather than at 0.
#
# The true crossover depends on `n` (ARPACK needs more iterations for more
# eigenpairs) and so cannot be captured by one number: measured on TFIM,
# n=1 crosses over around dim~36-64 while n=2 still favours dense at
# dim=144. 256 is chosen to sit above the n=2 crossover, i.e. deliberately
# conservative -- the dense path is exact and cannot fail, so paying a
# little extra there is the safe direction to err.
# examples/idmrg/excitation_solver_scaling/main.py plots both curves.
#
# Those figures are for ONE ARPACK call returning all n values, which is
# what n=1 still is. For n>=2 the iterative path is now n deflated Lanczos
# runs (see `_lowest_iterative_deflated` for why one call cannot be
# trusted there), so its cost grows about linearly in n: measured on the
# critical n_uc=2 Heisenberg cell at maxm=10 (dim=300) over four momenta,
# 70 to 90 applications per run, i.e. 140 to 181 at n=2, 203 to 267 at n=3
# and 262 to 345 at n=4, against the dense path's 300 (0.42-0.54 s, 0.62-
# 0.80 s and 0.79-1.07 s, against 0.85-0.89 s dense). At this dim the two
# are therefore close for n=3 and dense is the cheaper one from n~4 on; the
# dense path stays exact either way, so this costs time, never accuracy.
_DENSE_EIG_MAX = 256

# Convergence tolerance handed to the iterative eigensolver, and the largest
# relative residual ||H x - lambda x|| / |lambda| accepted from it before
# falling back to the dense path.
#
# Unlike `_ITERATIVE_SOLVE_RTOL` (a linear solve, whose result feeds onward
# unchecked), this one is measured rather than argued: at D=12 asking ARPACK
# for machine precision (tol=0) cost 905 applications across a 4-momentum
# scan while tol=1e-10 cost 627 -- 30% cheaper for an answer that differed
# from the dense path by 1.15e-14 either way, i.e. no measurable accuracy at
# all. What actually guards accuracy here is the explicit residual check
# below, which is what a too-loose tolerance would trip.
_ITERATIVE_EIG_TOL = 1e-10
_ITERATIVE_EIG_RESIDUAL_MAX = 1e-7

# Krylov dimension cap of one deflated Lanczos run (n>=2, see
# `_lowest_iterative_deflated`); a run that has not converged by then is
# refused and the dense path answers instead. The same cap as the C++ port's
# vumps_h_eff_lanczos_niter_ (mpscpp3/chain_session.h).
_ITERATIVE_EIG_MAX_ITER = 300


def _solve_linear_map(D, action, rhs):
    """Solve `action(X) = rhs` for a (D,D) complex X, where `action` is a
    linear (D,D)->(D,D) map given as a Python callable.

    Small systems are solved exactly (dense build + LU); larger ones with
    GMRES on the same callable, falling back to the dense path if GMRES
    does not converge -- so this is never *less* robust than the dense
    solve it replaces, only faster when it works."""
    n = D * D
    if n > _DENSE_SOLVE_MAX:
        from scipy.sparse.linalg import LinearOperator, gmres
        op = LinearOperator((n, n), dtype=complex,
                             matvec=lambda x: action(x.reshape(D, D)).reshape(-1))
        try:
            x, info = gmres(op, rhs.reshape(-1), rtol=_ITERATIVE_SOLVE_RTOL,
                             atol=0.0, restart=min(n, 100), maxiter=200)
        except TypeError:  # scipy < 1.12 spells rtol "tol"
            x, info = gmres(op, rhs.reshape(-1), tol=_ITERATIVE_SOLVE_RTOL,
                             atol=0.0, restart=min(n, 100), maxiter=200)
        if info == 0:
            return x.reshape(D, D)
    Mat = _dense_linear_map(D, action)
    return np.linalg.solve(Mat, rhs.reshape(-1)).reshape(D, D)


def _dense_linear_map(D, action):
    """(D*D, D*D) dense matrix representing `action` (a (D,D) complex
    array -> (D,D) complex array linear map), built by applying `action` to
    each elementary basis matrix -- same "matvec, one basis vector at a
    time" style used throughout this module and vumps.py."""
    n = D * D
    mat = np.zeros((n, n), dtype=complex)
    basis = np.zeros((D, D), dtype=complex)
    for j in range(n):
        basis.flat[j] = 1.0
        mat[:, j] = action(basis).reshape(-1)
        basis.flat[j] = 0.0
    return mat


def _mixed_fixed_points(E_mixed):
    """(r, l): the dominant right/left fixed points of a mixed transfer
    E_mixed, a `_SiteTransfer`, normalized so trace(l @ r) = 1 --
    reuses idmrg._dominant_right_fixed_point/_dominant_left_fixed_point
    directly (already-validated, generic eigenproblem code, not specific to
    a self-overlap transfer) rather than hand-deriving the fixed point in
    closed form (e.g. via C/C^dagger algebra) -- deliberately, since a
    previous investigation pass's hand-derived mixed-transfer fixed points
    were later found to disagree with MPSKit.jl's own ground truth in
    a subtle conjugate/transpose way (see this module's own "History"
    section) -- reusing the same numerical machinery idmrg.py already uses
    everywhere else avoids re-introducing that class of bug. Raises
    RuntimeError (via the reused functions' own degeneracy guard) if
    E_mixed's dominant eigenvalue is not well-separated, and if either
    fixed point's own eigenvalue is not close to 1 (the expected
    normalization for a converged VUMPS mixed-gauge state -- a large
    deviation signals `vumps_result` is not actually converged)."""
    chain = idmrg._transfer_chain([E_mixed.ket], 1, bra_list=[E_mixed.bra])
    r, eta_r = idmrg._dominant_right_fixed_point(chain)
    l, eta_l = idmrg._dominant_left_fixed_point(chain)
    for name, eta in (("right", eta_r), ("left", eta_l)):
        if abs(abs(eta) - 1.0) > 1e-6:
            raise RuntimeError(
                "idmrg_excitations: the mixed transfer tensor's dominant {} "
                "eigenvalue is {} (expected magnitude 1) -- the VUMPS ground "
                "state this excitation environment was built from is not "
                "well converged.".format(name, eta))
    norm = np.trace(l @ r)
    l = l / norm
    return r, l


def _full_channel_contraction(left_full, ket, right_full, W, h1, pending,
                              links=()):
    """sum over every nonzero automaton channel pair (c,c') of
    `left_full[c] -cap_left- (ket, with W[c,:,:,c'] applied if c!=c'-of-
    onsite-type) -cap_right- right_full[c']`, returned in (D,d_g,D) shape
    (matching `ket`'s own shape) -- the generic "left-channel-environment *
    ket * H[site] * right-channel-environment" contraction this module's
    H_eff(k) is built from three times (see this module's own docstring,
    algorithm step 4), for whichever `ket`/`left_full`/`right_full` triple
    a given term needs.

    `left_full`/`right_full`: dicts (or any `[]`-indexable-by-channel
    object) covering every channel of the automaton -- {_S_IDX: ..., _F_IDX: ..., pending-channel-index: ...} for
    each pending channel (index = 2, 3, ... in `_pending_channels`' own
    enumeration order, matching W's own channel axis directly). Iterates
    the S->F (onsite h1), F->F (identity/background pass-through), S->S
    (identity/background pass-through), S->pending_p/pending_p->F (each
    bond) and pending_p->pending_q (`links`, a coupling longer than one
    cell) transitions explicitly, which are all that an automaton has.

    With (left_full, right_full) = (GL_full, GR_full) -- the *ordinary*,
    momentum-independent background environments {S: I, F: GL,
    pending_p: Lvec_a_p} / {F: I, S: GR, pending_p: Rvec_b_p} -- and
    ket=X, this reproduces vumps._h_ac_action(X, GL, GR, bond_envs, h1)
    exactly (confirmed directly, to ~1e-16) -- the "B in center" H_eff
    term (see `_h_eff_action`) is exactly this call. The other two H_eff
    terms reuse this same helper with the momentum-dependent, channel-
    resolved GBL(k)/GBR(k) (`_build_GBL`/`_build_GBR`) standing in for
    GL_full/GR_full on whichever side the excitation has already passed."""
    S, F = _S_IDX, _F_IDX
    Y = _cap_left(left_full[S], _cap_right(_apply_op_ket(h1, ket), right_full[F]))
    Y = Y + _cap_left(left_full[F], _cap_right(ket, right_full[F]))
    Y = Y + _cap_left(left_full[S], _cap_right(ket, right_full[S]))
    for idx, (mat_a, mat_b) in enumerate(pending):
        p = idx + 2
        Y = Y + _cap_left(left_full[S],
                           _cap_right(_apply_op_ket(mat_a, ket), right_full[p]))
        Y = Y + _cap_left(left_full[p],
                           _cap_right(_apply_op_ket(mat_b, ket), right_full[F]))
    for i, j, mat in links:
        Y = Y + _cap_left(left_full[i + 2],
                           _cap_right(_apply_op_ket(mat, ket), right_full[j + 2]))
    return Y


def _channel_resolvent(phase_factor, E_mixed, r_mixed, l_mixed, side, D,
                       lam=1.0):
    """A `solve(source) -> X` callable for (I - phase_factor*T + P)[X] =
    source, T[X] = E_mixed.apply(side)(X) with E_mixed a `_SiteTransfer`
    (side "left" for `_build_GBL`'s own use, "right" for `_build_GBR`'s) --
    built once per momentum
    and mixed-transfer direction, reused across every channel this
    momentum's GBL(k)/GBR(k) solve needs (`_build_GBL`/`_build_GBR` each
    call this exactly once, for their own shared self-loop channel).

    NOTHING here depends on the excitation tensor B -- only on the momentum
    and on the (k-independent) environment. That is what makes
    `_resolvents_for`'s per-momentum cache correct: one `excitation_energies`
    call applies H_eff(k) many times, each application with a different B,
    and every one of those applications used to rebuild BOTH of this
    momentum's resolvents from scratch. Since the dense build costs D*D
    applications of `action` plus an O(D^6) factorization, that was the
    dominant cost of the whole ansatz at any non-trivial bond dimension.

    T's own dominant eigenvalue sits exactly at 1 (E_mixed is always
    built with M=None -- the plain identity/background transfer -- for the
    two channels that ever hit this function's own self-loop, see
    `_build_GBL`/`_build_GBR`), so (I-phase_factor*T) is only singular
    exactly when phase_factor=1 (k=0 mod 2*pi for `_build_GBR`'s own
    direct `phase`, k=0 mod 2*pi for `_build_GBL`'s `1/phase` too, since
    |phase|=1 always) -- handled the same way idmrg_excitations' own
    (now-superseded) uniform-gauge resolvent handled its analogous k=0
    singularity: adding the r-outer-l-style projector P[X] = X0 *
    trace(Y0 @ X), X0 = T's own dominant *right* fixed point in the
    sense of that map (= `l_mixed`'s own defining fixed-point, NOT
    `r_mixed` -- the left action's own forward-
    iterated fixed point is `_dominant_left_fixed_point`'s result, an easy
    mix-up since the two dominant-fixed-point functions' own "left"/
    "right" naming refers to which SIDE of the transfer matrix they solve,
    not which direction they are the natural fixed point of), Y0
    = conj(r_mixed) (the *adjoint* map's own fixed point -- derived
    directly, and confirmed the conjugate is required by the same
    empirical D=2 cross-check that found vumps.py's own r_AL/l_AR
    conjugate bug, see this module's "History" section).

    `lam` is the dominant eigenvalue of T: 1 for the plain mixed transfer,
    the parity eta = +-1 of a cell for the transfer of the string sector
    (the map is then singular at phase_factor*eta = 1), and None when the
    spectral radius of T is below 1, where the map is never singular and
    no projector is added."""
    at_zero = (lam is not None and r_mixed is not None
               and abs(phase_factor * lam - 1.0) < 1e-10)

    transfer = E_mixed.apply(side)

    def action(X):
        out = X - phase_factor * transfer(X)
        if at_zero:
            out = out + l_mixed * np.trace(r_mixed.conj() @ X)
        return out

    def dense_matrix():
        # The map is I - phase_factor*E, with E read as a (D*D, D*D)
        # matrix (transposed for the action from the left), plus one outer
        # product: filled directly, not column by column through `action`.
        n = D * D
        Mat = -phase_factor * E_mixed.matrix(side)
        Mat[np.diag_indices(n)] += 1.0
        if at_zero:
            Mat = Mat + np.outer(l_mixed.reshape(-1),
                                 r_mixed.conj().T.reshape(-1))
        return Mat

    # Dense path: build the map once, LU-factor it once, and reuse that
    # factorization for every solve this resolvent is asked for (the
    # resolvent is cached per momentum, see `_resolvents_for`).
    lu_cache = []

    def dense_solve(source):
        if not lu_cache:
            lu_cache.append(lu_factor(dense_matrix()))
        if source.ndim == 3:  # a stack of sources, solved together
            m = len(source)
            return lu_solve(lu_cache[0],
                            source.reshape(m, -1).T).T.reshape(m, D, D)
        return lu_solve(lu_cache[0], source.reshape(-1)).reshape(D, D)

    if D * D <= _RESOLVENT_DENSE_MAX:
        return dense_solve

    # Above the threshold, never build the (D*D, D*D) matrix at all --
    # GMRES on the same callable, exactly as `_solve_linear_map` does (and
    # with the same tolerance, for the same reason: what this solves for
    # feeds straight into the reported dispersion). Falls back to the dense
    # path if GMRES does not converge, so this is never less robust than the
    # dense solve, only cheaper.
    from scipy.sparse.linalg import LinearOperator, gmres

    n = D * D
    op = LinearOperator((n, n), dtype=complex,
                         matvec=lambda x: action(x.reshape(D, D)).reshape(-1))

    def solve(source):
        if source.ndim == 3:  # a stack, as in dense_solve
            return np.array([solve(s) for s in source])
        rhs = source.reshape(-1)
        try:
            x, info = gmres(op, rhs, rtol=_ITERATIVE_SOLVE_RTOL, atol=0.0,
                             restart=min(n, 100), maxiter=200)
        except TypeError:  # scipy < 1.12 spells rtol "tol"
            x, info = gmres(op, rhs, tol=_ITERATIVE_SOLVE_RTOL, atol=0.0,
                             restart=min(n, 100), maxiter=200)
        if info == 0:
            return x.reshape(D, D)
        return dense_solve(source)

    return solve


# Memory allowed to one momentum cache of factorized resolvents, two complex
# (D*D, D*D) matrices per momentum: a dispersion scan at D=30 holds 26 MB
# per momentum and sector, so an unbounded cache reaches gigabytes.
_RESOLVENT_CACHE_BYTES = 2 ** 28


def _store_momentum(cache, key, value, D):
    """Put `value` in a per-momentum cache, dropping the oldest momenta
    above `_RESOLVENT_CACHE_BYTES`. The last one is always kept, which is
    what an eigensolve at one momentum needs."""
    keep = max(1, _RESOLVENT_CACHE_BYTES // (32 * D ** 4))
    while len(cache) >= keep:
        cache.pop(next(iter(cache)))
    cache[key] = value


def _resolvents_for(env, k):
    """(resolve_L, resolve_R): this momentum's two `_channel_resolvent`
    solve-callables, built on first use and cached on `env`.

    Both depend only on `k` and on the momentum-independent environment,
    never on the excitation tensor B (see `_channel_resolvent`'s own
    docstring), so one cache entry serves every `_h_eff_action` call at this
    momentum -- which is what turns the eigensolve's per-application cost
    from "rebuild and factorize two D^2-by-D^2 maps" into two triangular
    solves.

    Keyed on the momentum's exact float bit pattern rather than a rounded
    value: callers pass the same `k` object through a whole eigensolve, so
    exact equality always hits, and a near-miss would only cost a rebuild,
    never a wrong answer."""
    cache = env.resolvent_cache
    key = float(k)
    if key not in cache:
        phase = np.exp(1j * k)
        _store_momentum(cache, key, (
            _channel_resolvent(1.0 / phase, env.E_RL, env.r_RL, env.l_RL,
                                "left", env.D, lam=env.lam),
            _channel_resolvent(phase, env.E_LR, env.r_LR, env.l_LR,
                                "right", env.D, lam=env.lam),
        ), env.D)
    return cache[key]


def _build_GBL(env, B, k):
    """GBL(k): the channel-resolved "the excitation has already happened
    somewhere to the left" environment (MPSKit's own `lBs`,
    `environments/qp_envs.jl`) -- a dict {S: (D,D), F: (D,D),
    pending_p: (D,D), ...}, solved self-consistently for this specific
    excitation tensor `B` and momentum `k` (radians per unit cell).

    Recursion (MPSKit's own, mirrored exactly -- see
    docs/idmrg_excitation_mpskit_port_plan.md's "Environment"/"Oracle run"
    sections for how this was cross-checked): for each target channel c',

        GBL[c'] = (1/phase) * [
            sum_c apply_transfer_from_left(E_RL(W[c,:,:,c']), GBL[c])
          + sum_c apply_transfer_from_left(E_B(W[c,:,:,c']), GL_full[c]) ]

    where E_RL(M) = _op_transfer_matrix(AR, AL, M) (the *mixed*, ket=AR/
    bra=AL, transfer -- "everything since the excitation is now in the
    AR-ket region, but the bra is always AL", the standard mixed-gauge
    tangent-space convention) and E_B(M) = _op_transfer_matrix(B, AL, M)
    (the excitation itself, inserted directly at this recursion step).
    Because the automaton only has S->S/F->F (identity pass-through),
    S->pending_p, pending_p->F and pending_p->pending_q nonzero
    transitions, the last without a cycle, this decomposes into a
    solvable order: channel S (a genuine self-loop via S->S, solved via
    `_channel_resolvent`), then each pending_p (a *direct* formula from
    channel S and the earlier pending ones, no self-loop, no solve
    needed), then channel F (another self-loop, via F->F, its own
    inhomogeneous source built from the already-solved S and pending_p
    channels plus the S->F/pending_p->F transitions).

    A term easy to drop by pattern-matching too quickly from
    `_full_channel_contraction`'s own S->S/F->F self-terms: channel F's
    own source needs a `B` inserted directly into F's own identity pass-
    through slot, closed against `GL_full[F]=GL` (the *already*-
    accumulated ordinary background) -- i.e. "the excitation replaces
    exactly the site where the ordinary GL environment would otherwise
    grow by one more step". This is NOT optional/negligible: without it,
    D=1 still comes out exact (both terms vanish identically there -- V_L's
    own gauge condition, not this term's absence, is what keeps D=1
    correct either way) but D>1 fails Hermiticity by 10-30% (confirmed
    directly on the D=2 TFIM reproducer this module's own "History" section
    references); with it, Hermiticity is machine precision at every D
    tried. `_build_GBR` needs the mirror term (`GR_full[S]=GR` inserted
    into channel S's own identity self-loop) for the same reason."""
    D = env.D
    AL, AR = env.ALs, env.AR     # ALs: the tensor to the left of B
    h1, pending = env.h1, env.pending
    GL_full = env.GL_full
    phase = np.exp(1j * k)

    resolve = _resolvents_for(env, k)[0]

    def E_RL(M):
        return _op_transfer_matrix(AR, AL, M)

    def E_B(M):
        return _op_transfer_matrix(B, AL, M)

    src_S = idmrg._apply_transfer_from_left(E_B(None), GL_full[_S_IDX])
    G_S = resolve(src_S / phase)

    G_pending = {}
    for idx in env.order:
        mat_a = pending[idx][0]
        term_bg = idmrg._apply_transfer_from_left(E_RL(mat_a), G_S)
        term_src = idmrg._apply_transfer_from_left(E_B(mat_a), GL_full[_S_IDX])
        for i, j, mat in env.links:
            if j == idx:
                term_bg = term_bg + idmrg._apply_transfer_from_left(
                    E_RL(mat), G_pending[i + 2])
                term_src = term_src + idmrg._apply_transfer_from_left(
                    E_B(mat), GL_full[i + 2])
        G_pending[idx + 2] = (term_bg + term_src) / phase

    rhs_F = idmrg._apply_transfer_from_left(E_RL(h1), G_S)
    rhs_F = rhs_F + idmrg._apply_transfer_from_left(E_B(h1), GL_full[_S_IDX])
    rhs_F = rhs_F + idmrg._apply_transfer_from_left(E_B(None), GL_full[_F_IDX])
    for idx, (mat_a, mat_b) in enumerate(pending):
        p = idx + 2
        rhs_F = rhs_F + idmrg._apply_transfer_from_left(E_RL(mat_b), G_pending[p])
        rhs_F = rhs_F + idmrg._apply_transfer_from_left(E_B(mat_b), GL_full[p])
    G_F = resolve(rhs_F / phase)

    GBL = {_S_IDX: G_S, _F_IDX: G_F}
    GBL.update(G_pending)
    return GBL


def _build_GBR(env, B, k):
    """Mirror of `_build_GBL`: GBR(k), the channel-resolved "the excitation
    has already happened somewhere to the right" environment (MPSKit's own
    `rBs`). Recursion (note: MULTIPLIES by `phase`, `_build_GBL`'s own
    recursion DIVIDES -- confirmed against MPSKit's own source this is not
    a typo, both directions genuinely use the same `phase=exp(1j*k)`, just
    combined differently, see docs/idmrg_excitation_mpskit_port_plan.md's
    own "channel-resolved GBL/GBR recursion" section):

        GBR[c] = phase * [
            sum_c' apply_transfer(E_LR(W[c,:,:,c']), GBR[c'])
          + sum_c' apply_transfer(E_B(W[c,:,:,c']), GR_full[c']) ]

    where E_LR(M) = _op_transfer_matrix(AL, AR, M) (ket=AL/bra=AR, the
    mirror mixed transfer) and E_B(M) = _op_transfer_matrix(B, AR, M).
    Solve order mirrors `_build_GBL`'s (S<->F roles swapped, matching how
    GR_full's own channel roles are swapped relative to GL_full's -- see
    `build_excitation_environment`'s own docstring): channel F first (a
    self-loop via F->F, no incoming edges from any other channel), each
    pending_p next (a direct formula from channel F only), then channel S
    (a self-loop via S->S, with contributions from h1 (channel F),
    pending_p (via each mat_a) and its own identity self-term)."""
    D = env.D
    AL, AR = env.ALs, env.AR     # ALs: the tensor to the left of B
    h1, pending = env.h1, env.pending
    GR_full = env.GR_full
    phase = np.exp(1j * k)

    resolve = _resolvents_for(env, k)[1]

    def E_LR(M):
        return _op_transfer_matrix(AL, AR, M)

    def E_B(M):
        return _op_transfer_matrix(B, AR, M)

    src_F = idmrg._apply_transfer(E_B(None), GR_full[_F_IDX])
    G_F = resolve(src_F * phase)

    G_pending = {}
    for idx in reversed(env.order):
        mat_b = pending[idx][1]
        term_bg = idmrg._apply_transfer(E_LR(mat_b), G_F)
        term_src = idmrg._apply_transfer(E_B(mat_b), GR_full[_F_IDX])
        for i, j, mat in env.links:
            if i == idx:
                term_bg = term_bg + idmrg._apply_transfer(
                    E_LR(mat), G_pending[j + 2])
                term_src = term_src + idmrg._apply_transfer(
                    E_B(mat), GR_full[j + 2])
        G_pending[idx + 2] = (term_bg + term_src) * phase

    rhs_S = idmrg._apply_transfer(E_LR(h1), G_F)
    rhs_S = rhs_S + idmrg._apply_transfer(E_B(h1), GR_full[_F_IDX])
    rhs_S = rhs_S + idmrg._apply_transfer(E_B(None), GR_full[_S_IDX])
    for idx, (mat_a, mat_b) in enumerate(pending):
        p = idx + 2
        rhs_S = rhs_S + idmrg._apply_transfer(E_LR(mat_a), G_pending[p])
        rhs_S = rhs_S + idmrg._apply_transfer(E_B(mat_a), GR_full[p])
    G_S = resolve(rhs_S * phase)

    GBR = {_F_IDX: G_F, _S_IDX: G_S}
    GBR.update(G_pending)
    return GBR


class ExcitationEnvironment:
    """Everything the tangent-space excitation ansatz needs that does NOT
    depend on momentum k -- built once per converged `vumps.VUMPSResult`
    and reused across every `excitation_energies(k)` call, e.g. when
    scanning a dispersion or computing `excitation_gap`.

    `lam_AC` is the constant subtracted from H_eff(k)'s raw eigenvalues to
    get the excitation energy above the ground state -- H_AC's own
    Rayleigh quotient <AC|H_AC[AC]>/<AC|AC> on the converged AC=AL@C, NOT
    the ground state's own physical energy density `e_cell` (also stored,
    for reference/diagnostics only, and equal to `lam_AC - lam_C`, the
    difference of H_AC's and H_C's own eigenvalues at the VUMPS fixed
    point -- the standard VUMPS energy-density identity). This is because
    H_eff(k)'s own "B in center" term (`_full_channel_contraction(GL_full,
    B, GR_full, ...)`) is structurally identical to H_AC[B] (same object,
    X=B instead of X=AC) -- the natural zero-point that makes the ground
    state itself (B=AC) have zero excitation energy under just that term
    is H_AC's own eigenvalue, not the ground state's physical energy
    density. Using `e_cell` here instead was this module's single largest
    remaining discrepancy against MPSKit's own D=2 TFIM oracle after every
    other piece (the GBL/GBR construction, the vumps.py conjugate fix) was
    already exact/Hermitian -- a `lambda_C` = `e_cell - lam_AC` sized
    (`lambda_C` here being H_C's own eigenvalue, generally comparable in
    scale to `e_cell` itself) constant shift, the same at every momentum,
    found by directly comparing `<AC|H_AC[AC]>/<AC|AC>` against the
    dispersion offset empirically before confirming the two matched to
    ~1e-5 relative.

    One object is one tangent space. `ALs` is the tensor to the left of B:
    AL itself, or P.AL with the fermion parity P of a cell on the physical
    leg in the string sector of a fermionic chain (`cell_parity` is then
    the diagonal of P, and V_L, the left pending environments, the mixed
    transfers E_RL/E_LR and their dominant eigenvalue `lam` belong to
    P.AL). `mask`, `Uq`, `Uw` restrict the space to one parity when the
    ground state has one, see `_add_parity_sectors`: `pack`/`unpack` go
    between X, a (D*(d_g-1), D) matrix, and the `dim` coordinates the
    eigensolvers work in. `even` and `odd` are the two sectors of a
    fermionic chain; on any other chain `even` is the object itself and
    `odd` is None."""

    def __init__(self, AL, AR, C, GL, GR, W, D, d_g, V_L, GL_full, GR_full,
                 E_RL, E_LR, r_RL, l_RL, r_LR, l_LR, e_cell, lam_AC,
                 ALs=None, lam=1.0, cell_parity=None):
        self.AL, self.AR, self.C = AL, AR, C
        self.GL, self.GR, self.W = GL, GR, W
        self.D, self.d_g = D, d_g
        self.V_L = V_L
        self.pending = _pending_channels(W)
        self.links = _pending_links(W)
        self.order = _channel_order(self.links, len(self.pending))
        self.h1 = _onsite_matrix(W)
        self.GL_full, self.GR_full = GL_full, GR_full
        self.E_RL, self.E_LR = E_RL, E_LR
        self.r_RL, self.l_RL = r_RL, l_RL
        self.r_LR, self.l_LR = r_LR, l_LR
        self.e_cell = e_cell
        self.lam_AC = lam_AC
        self.ALs = AL if ALs is None else ALs
        self.lam = lam
        self.cell_parity = cell_parity
        self.gauge = None
        self.mask = self.Uq = self.Uw = None
        self.even, self.odd = self, None
        self.sites_uc = self.n_uc = None
        self._pieces = None
        # {k: (resolve_L, resolve_R)} -- see `_resolvents_for`. Lives on the
        # environment because the environment is itself cached per converged
        # ground state (infinitechain.py's `_excitation_env`), so a k asked
        # for again soon costs nothing; bounded, see `_store_momentum`.
        self.resolvent_cache = {}
        # The same two caches for the spectral-weight machinery, filled
        # lazily by `_spectral_cache`/`_spectral_resolvents_for` -- lazily
        # rather than here, so a chain that only ever asks for a dispersion
        # never pays for either (see `_spectral_source_vector`).
        self._spectral_pieces = None
        self._spectral_resolvent_cache = {}

    @property
    def dim(self):
        """Dimension of the tangent space of this sector."""
        if self.mask is not None:
            return int(np.count_nonzero(self.mask))
        return self.D * self.D * (self.d_g - 1)

    def unpack(self, x):
        """X, a (D*(d_g-1), D) matrix, from the `dim` coordinates x."""
        Dx = self.D * (self.d_g - 1)
        if self.mask is None:
            return np.asarray(x).reshape(Dx, self.D)
        Xt = np.zeros((Dx, self.D), dtype=complex)
        Xt[self.mask] = x
        return self.Uq @ Xt @ self.Uw.conj().T

    def pack(self, X):
        """The `dim` coordinates of X, its projection into the sector."""
        if self.mask is None:
            return np.asarray(X).reshape(-1)
        return (self.Uq.conj().T @ X @ self.Uw)[self.mask]

    def unpack_many(self, x):
        """`unpack` of every row of x (m, dim)."""
        Xs = np.zeros((len(x), self.D * (self.d_g - 1), self.D),
                      dtype=complex)
        if self.mask is None:
            Xs[:] = x.reshape(Xs.shape)
            return Xs
        Xs[:, self.mask] = x
        return self.Uq @ Xs @ self.Uw.conj().T

    def pack_many(self, Xs):
        """`pack` of every matrix of the stack Xs, one row each."""
        if self.mask is None:
            return Xs.reshape(len(Xs), -1)
        return (self.Uq.conj().T @ Xs @ self.Uw)[:, self.mask]

    def apply(self, k, x):
        """H_eff(k) in the coordinates of the sector."""
        return self.pack(_h_eff_action(k, self.unpack(x), self))


# ---------------------------------------------------------------------------
# Fermionic chains: the two parity sectors of the tangent space
# ---------------------------------------------------------------------------
#
# The MPS is written in the Jordan-Wigner language, so an added fermion at
# cell n carries the parity P of every cell to its left:
#
#     sum_n e^{ikn} c^dag_n |Psi>  =  sum_n e^{ikn} |..(P.AL)(P.AL) B_n AR AR..>
#
# This is the string sector: P.AL in place of AL to the left of B, in the
# ket and in the bra, with the left environments of P.AL. What P.AL is
# decides the rest, and the mixed transfer of AL against P.AL says it:
#
# - modulus 1: the ground state has a parity. Then P.AL_s = eta u AL_s u
#   with eta = +-1 the parity of one cell and u a Hermitian unitary on the
#   bond (w on the bond of AR, with u C = C w), and a tangent vector has the
#   parity of B -> eta P.(u B w) relative to the ground state. The even
#   vectors of the plain space and the odd vectors of the string space are
#   the excitations; the other two halves are the same states at a momentum
#   shifted by arg(eta) and are left out. Each sector is solved in the
#   coordinates of its parity.
# - below 1: P.AL is another ground state (the ordered phase of the spin
#   chain, the topological phase of a Kitaev chain). A fermion is then a
#   domain wall between the two, and both spaces are kept in full.

# Above 1 - this the mixed transfer of AL against P.AL has modulus 1.
_PARITY_UNIT_TOL = 1e-6
# Largest relative mismatch of P.AL = eta u AL u accepted for a state with
# a parity; 1 - |lambda| = 1e-6 allows about 1.4e-3.
_PARITY_GAUGE_RES = 1e-2
# Dense eigensolve of a (D*D, D*D) transfer map at or below this size.
_PARITY_DENSE_MAX = 256
# The parity must map the tangent space into itself: Q = V_L^dag (u x P) V_L
# then has eigenvalues +-1. Further than this from 1 in modulus, the state
# has bond directions it does not resolve. A deviation x moves the levels of
# a sector by up to about 2x of the width of H_eff, so the second, loose
# value is only the last resort of a state that is not converged, and warns.
_PARITY_Q_TOL = 1e-3
_PARITY_Q_LOOSE = 0.05
# Schmidt values at or below this fraction of the largest are dropped when
# the state is reduced to the bond directions it resolves; the next floor
# is tried when the parity still does not act inside the tangent space.
_SCHMIDT_FLOORS = (1e-8, 1e-6, 1e-4)


class _UnresolvedBond(Exception):
    """The fermion parity does not act inside the tangent space: the state
    has bond directions of no weight, whose tensors are arbitrary."""


def cell_parity(sites_uc, n_uc):
    """The diagonal (+-1) of the fermion parity of one cell, the product of
    the F of its sites, or None for a cell without fermionic sites."""
    from . import vumps as _vumps  # lazy: vumps.py imports this module at load time

    P = _vumps._embed_group_operator(
        sites_uc, n_uc,
        {p: sites_uc.site_type(p + 1).matrix("F") for p in range(n_uc)})
    Pd = np.diag(P)
    if (not np.allclose(P, np.diag(Pd)) or np.abs(Pd.imag).max() > 1e-12
            or not np.allclose(np.abs(Pd.real), 1.0)):
        return None
    Pd = np.where(Pd.real > 0, 1.0, -1.0)
    if np.all(Pd > 0):
        return None
    return Pd


def _parity_sign(M, Pd):
    """+1 or -1 when P M P = +-M, 0 for M = 0, None otherwise."""
    tol = 1e-12 * max(1.0, float(np.abs(M).max()))
    if not np.any(np.abs(M) > tol):
        return 0
    PMP = Pd[:, None] * M * Pd[None, :]
    if np.allclose(PMP, M, rtol=0.0, atol=tol):
        return 1
    if np.allclose(PMP, -M, rtol=0.0, atol=tol):
        return -1
    return None


def _parity_even_hamiltonian(env, Pd):
    """True when the cell Hamiltonian of `env` commutes with the parity:
    the onsite part, and the sum of the bonds to the next cell."""
    if _parity_sign(env.h1, Pd) not in (0, 1):
        return False
    if env.links:
        # A coupling longer than one cell: every channel has the parity of
        # what the term has applied so far.
        signs = {}
        for i in env.order:
            into = [_parity_sign(env.pending[i][0], Pd)] + [
                None if s is None else s * signs[h]
                for h, j, m in env.links if j == i
                for s in (_parity_sign(m, Pd),)]
            into = [s for s in into if s != 0]
            if None in into or len(set(into)) > 1:
                return False
            signs[i] = into[0] if into else 0
            if signs[i] * (_parity_sign(env.pending[i][1], Pd) or 0) < 0:
                return False
        return True
    definite = True
    for mat_a, mat_b in env.pending:
        sa, sb = _parity_sign(mat_a, Pd), _parity_sign(mat_b, Pd)
        if sa == 0 or sb == 0:
            continue
        if sa is None or sb is None:
            definite = False
            break
        if sa != sb:
            return False
    if definite:
        return True
    if env.d_g ** 2 > 4096:
        return False
    Hb = sum(np.kron(mat_a, mat_b) for mat_a, mat_b in env.pending)
    return _parity_sign(Hb, np.kron(Pd, Pd)) in (0, 1)


def _unit_eigenpairs(apply, D):
    """[(lam, X), ...]: the eigenpairs of the linear map `apply` on (D, D)
    matrices with |lam| > 1 - _PARITY_UNIT_TOL, largest modulus first.
    Empty when the spectral radius is below. No trace normalization: the
    eigenvector of a transfer with the parity inside can be traceless."""
    n = D * D
    w = v = None
    if n > _PARITY_DENSE_MAX:
        from scipy.sparse.linalg import ArpackError, LinearOperator, eigs
        op = LinearOperator(
            (n, n), dtype=complex,
            matvec=lambda x: apply(np.asarray(x).reshape(D, D)).reshape(-1))
        rng = np.random.default_rng(0)
        v0 = rng.normal(size=n) + 1j * rng.normal(size=n)
        try:
            w, v = eigs(op, k=4, which="LM", tol=0, maxiter=10000, v0=v0,
                        ncv=min(n - 1, 40))
        except (ArpackError, ValueError):
            w = v = None
    if w is None:
        w, v = np.linalg.eig(_dense_linear_map(D, apply))
    order = np.argsort(-np.abs(w))
    return [(w[j], v[:, j].reshape(D, D)) for j in order
            if abs(w[j]) > 1.0 - _PARITY_UNIT_TOL]


def _hermitian_involution(X):
    """The Hermitian unitary closest to X: the sign of its Hermitian part."""
    ev, V = np.linalg.eigh((X + X.conj().T) / 2)
    return (V * np.where(ev >= 0, 1.0, -1.0)) @ V.conj().T


class _ParityGauge:
    """P.AL_s = eta u AL_s u and P.AR_s = eta w AR_s w, u and w Hermitian
    unitaries with u C = C w."""

    def __init__(self, eta, u, w):
        self.eta, self.u, self.w = eta, u, w


def _polar_unitary(X):
    """The unitary factor of the polar decomposition of X."""
    U, _s, Vh = np.linalg.svd(X)
    return U @ Vh


def _parity_gauge(AL, AR, C, Pd):
    """The `_ParityGauge` of a ground state that has a fermion parity, or
    None when the parity maps it to another state (the mixed transfer of
    AL against P.AL has spectral radius below 1).

    u and w are the unitary factors of the eigenvectors of the two mixed
    transfers, so that a bond direction of no weight, where the tensors
    are arbitrary and the eigenvector is not unitary, does not spoil the
    others. The gauge is accepted on P.AC = eta u AC w, which weights each
    direction by its Schmidt value."""
    D = AL.shape[0]
    ph = Pd[None, :, None]
    ALp, ARp = ph * AL, ph * AR
    AC = np.tensordot(AL, C, axes=([2], [0]))
    PAC = ph * AC
    rho = C @ C.conj().T

    def left(X):    # sum_s AL_s^dag X (P.AL)_s, eigenvector u^dag
        tmp = np.tensordot(X, ALp, axes=([1], [0]))
        return np.tensordot(np.conj(AL), tmp, axes=([0, 1], [0, 1]))

    def right(Y):   # sum_s (P.AR)_s Y AR_s^dag, eigenvector w
        tmp = np.tensordot(ARp, Y, axes=([2], [0]))
        return np.tensordot(tmp, np.conj(AR), axes=([1, 2], [1, 2]))

    lefts = _unit_eigenpairs(left, D)
    if not lefts:
        return None
    rights = _unit_eigenpairs(right, D)
    best = None
    for lam, X in lefts:
        eta = 1.0 if lam.real > 0 else -1.0
        Xd = X.conj().T
        # the phase that makes u an involution where the state has weight
        Xd = Xd * np.exp(-0.5j * np.angle(np.trace(Xd @ Xd @ rho)))
        u0 = _hermitian_involution(_polar_unitary(Xd))
        for u in (u0, u0.T):
            uC = u @ C
            for lam2, Y in rights:
                if (lam2.real > 0) != (eta > 0):
                    continue
                for w0 in (Y, Y.T):
                    w0 = _polar_unitary(w0)
                    z = np.vdot(uC, C @ w0)     # its phase: u C = C w
                    if not abs(z) > 0:
                        continue
                    w = _hermitian_involution(w0 * np.exp(-1j * np.angle(z)))
                    rot = np.einsum('la,asb,br->lsr', u, AC, w)
                    res = (np.linalg.norm(PAC - eta * rot)
                           / np.linalg.norm(AC))
                    if best is None or res < best[0]:
                        best = (res, eta, u, w)
    if best is None or best[0] > _PARITY_GAUGE_RES:
        # An eigenvalue of modulus 1 that is no gauge transform of the
        # state: it can belong to bond directions of no weight (their
        # tensors are arbitrary, also in a phase that breaks the parity),
        # so the caller cuts them and asks again.
        raise _UnresolvedBond()
    return _ParityGauge(best[1], best[2], best[3])


def _parity_masks(env, Pd, gauge, tol):
    """(even, Uq, Uw): the parity of a tangent vector is X -> eta Q X w
    with Q = V_L^dag (u x P) V_L. In the eigenbases Uq of Q and Uw of w it
    is diagonal, and `even` marks the entries of Uq^dag X Uw of parity
    +1. `tol` is the largest distance of |Q| from 1 accepted."""
    D, d_g = env.D, env.d_g
    Dx = env.V_L.shape[1]
    T = Pd[None, :, None] * env.V_L.reshape(D, d_g, Dx)
    T = np.tensordot(gauge.u, T, axes=([1], [0])).reshape(D * d_g, Dx)
    Q = env.V_L.conj().T @ T
    q, Uq = np.linalg.eigh((Q + Q.conj().T) / 2)
    wv, Uw = np.linalg.eigh(gauge.w)
    if q.size and np.abs(np.abs(q) - 1.0).max() > tol:
        raise _UnresolvedBond()
    sign = (gauge.eta * np.where(q >= 0, 1.0, -1.0)[:, None]
            * np.where(wv >= 0, 1.0, -1.0)[None, :])
    return sign > 0, Uq, Uw


def _fixed_vector(apply, lam, guess, D):
    """The unit-norm eigenvector of the map `apply` on (D, D) matrices at
    the eigenvalue `lam` of modulus 1. `guess` is the closed form; it is
    taken in the orientation that the map itself confirms, and when none
    does the eigenvector is computed."""
    best = None
    for c in (guess, guess.T, guess.conj(), guess.conj().T):
        nrm = np.linalg.norm(c)
        if not nrm > 0:
            continue
        c = c / nrm
        res = np.linalg.norm(apply(c) - lam * c)
        if best is None or res < best[0]:
            best = (res, c)
    if best is not None and best[0] < 1e-6:
        return best[1]
    pairs = sorted(_unit_eigenpairs(apply, D), key=lambda t: abs(t[0] - lam))
    if not pairs or abs(pairs[0][0] - lam) > 1e-3:
        raise RuntimeError(
            "idmrg_excitations: a transfer of the string sector has no "
            "eigenvalue at the parity {:+.0f} of a cell -- the VUMPS "
            "ground state is not converged".format(lam))
    X = pairs[0][1]
    return X / np.linalg.norm(X)


def _string_environment(env, Pd, gauge):
    """The tangent space with the Jordan-Wigner string: `env` with P.AL to
    the left of B. GL is the one of AL, since the Hamiltonian conserves
    the parity; the left environment of a pending channel is rebuilt (it
    changes sign for a parity-odd channel). Without a gauge (P.AL another
    state) the mixed transfers have spectral radius below 1 and their
    resolvents need no projector."""
    D, d_g = env.D, env.d_g
    Dx = env.V_L.shape[1]
    ph = Pd[None, :, None]
    ALs = ph * env.AL
    V_Ls = (ph * env.V_L.reshape(D, d_g, Dx)).reshape(D * d_g, Dx)
    GL_full = {_S_IDX: env.GL_full[_S_IDX], _F_IDX: env.GL_full[_F_IDX]}
    for idx in env.order:
        T = _apply_op_ket(env.pending[idx][0], ALs)
        for i, j, mat in env.links:
            if j == idx:
                T = T + _cap_left(GL_full[i + 2], _apply_op_ket(mat, ALs))
        GL_full[idx + 2] = np.tensordot(T, np.conj(ALs),
                                        axes=([0, 1], [0, 1]))
    E_RL = _SiteTransfer(env.AR, ALs)   # ket=AR, bra=P.AL
    E_LR = _SiteTransfer(ALs, env.AR)   # ket=P.AL, bra=AR
    lam = r_RL = l_RL = r_LR = l_LR = None
    if gauge is not None:
        # Both transfers have the eigenvalue eta, with the eigenvectors
        # (u C)^T and u C. The projector of `_channel_resolvent` is
        # l * trace(r^dag X); l = e and r = e^T make it e <e, X>.
        lam = gauge.eta
        uC = gauge.u @ env.C
        e_L = _fixed_vector(E_RL.left, lam, uC.T, D)
        e_R = _fixed_vector(E_LR.right, lam, uC, D)
        r_RL, l_RL = e_L.T, e_L
        r_LR, l_LR = e_R.T, e_R
    odd = ExcitationEnvironment(env.AL, env.AR, env.C, env.GL, env.GR, env.W,
                                D, d_g, V_Ls, GL_full, env.GR_full,
                                E_RL, E_LR, r_RL, l_RL, r_LR, l_LR,
                                env.e_cell, env.lam_AC,
                                ALs=ALs, lam=lam, cell_parity=Pd)
    odd.sites_uc, odd.n_uc, odd.gauge = env.sites_uc, env.n_uc, gauge
    return odd


def _add_parity_sectors(env, tol=_PARITY_Q_TOL):
    """Give `env.even` and `env.odd` to the environment of a fermionic
    chain, see the comment at the top of this section. Nothing is done for
    a cell without fermionic sites, or for a Hamiltonian that does not
    conserve the parity."""
    import copy

    if env.sites_uc is None:
        return
    Pd = cell_parity(env.sites_uc, env.n_uc)
    if (Pd is None or len(Pd) != env.d_g
            or not _parity_even_hamiltonian(env, Pd)):
        return
    gauge = _parity_gauge(env.AL, env.AR, env.C, Pd)
    if gauge is not None:
        even_mask, Uq, Uw = _parity_masks(env, Pd, gauge, tol)
    odd = _string_environment(env, Pd, gauge)
    if gauge is not None:
        even = copy.copy(env)
        even.mask, even.Uq, even.Uw = even_mask, Uq, Uw
        even.even, even.odd, even.gauge = even, odd, gauge
        odd.mask, odd.Uq, odd.Uw = ~even_mask, Uq, Uw
        env.even = even
    odd.even, odd.odd = env.even, odd
    env.odd = odd
    env.gauge = gauge


def _state_environments(AL, AR, W, C):
    """(GL, GR, e_cell) of a grouped mixed-gauge state, by the solver that
    takes the reach of the couplings in W."""
    if is_reach_one(W):
        from . import vumps as _vumps  # lazy: vumps.py imports this module at load time
        GL, GR, e_cell, _bond_envs = _vumps._environments(
            AL, AR, W, _pending_channels(W), C=C)
        return GL, GR, e_cell
    from . import vumps_ms
    GL, GR, e_cell = vumps_ms.environments([AL], [AR], [W], AL.shape[0],
                                           C_cell=C)
    return GL[0][_F_IDX], GR[0][_S_IDX], e_cell


def _plain_environment(vumps_result):
    """Build an ExcitationEnvironment from a converged `vumps.VUMPSResult`
    (`vumps.vumps_ground_state`'s own return value) -- unlike an earlier,
    now-superseded version of this module (see this module's own "History"
    section), no separate Hamiltonian term lists / site types need to be
    passed in: AL, AR, C, GL, GR and the grouped automaton W are all
    already on `vumps_result`.

    A `.multisite` result is rejected: it holds per-site lists, and
    `vumps.grouped_state` with `environment_from_mixed_gauge` is its way in.

    This is the plain tangent space; `build_excitation_environment` adds
    the parity sectors of a fermionic chain."""
    from . import vumps as _vumps  # lazy: vumps.py imports this module at load time

    if getattr(vumps_result, "multisite", False):
        raise NotImplementedError(
            "idmrg_excitations.build_excitation_environment: this VUMPSResult "
            "came from the sequential solver (vumps_ms.py), so its AL/AR/C "
            "are per-site lists. Group it with vumps.grouped_state and use "
            "environment_from_mixed_gauge, as "
            "Infinite_Many_Body_Chain.excitation_energies does.")

    AL, AR, C = vumps_result.AL, vumps_result.AR, vumps_result.C
    GL, GR, W = vumps_result.GL, vumps_result.GR, vumps_result.W
    D, d_g = vumps_result.D, vumps_result.d_g
    pending = _pending_channels(W)
    h1 = _onsite_matrix(W)

    I = np.eye(D, dtype=complex)
    links = _pending_links(W)
    Lvec_a, Rvec_b = {}, {}
    if links:
        from . import vumps_ms
        Dw = W.shape[0]
        Ls = vumps_ms._nilpotent_channels_left([AL], [W], D, Dw)[0]
        Rs = vumps_ms._nilpotent_channels_right([AR], [W], D, Dw)[0]
        for p in range(2, Dw):
            Lvec_a[p], Rvec_b[p] = Ls[p], Rs[p]
    else:
        for idx, (mat_a, mat_b, Lv, Rv) in enumerate(
                _vumps._precompute_bond_environments(AL, AR, pending)):
            Lvec_a[idx + 2] = Lv
            Rvec_b[idx + 2] = Rv
    GL_full = {_S_IDX: I, _F_IDX: GL}
    GL_full.update(Lvec_a)
    GR_full = {_F_IDX: I, _S_IDX: GR}
    GR_full.update(Rvec_b)

    E_RL = _SiteTransfer(AR, AL)  # ket=AR, bra=AL
    E_LR = _SiteTransfer(AL, AR)  # ket=AL, bra=AR
    r_RL, l_RL = _mixed_fixed_points(E_RL)
    r_LR, l_LR = _mixed_fixed_points(E_LR)

    V_L = _null_space_left(AL)

    AC = np.einsum('lpm,mr->lpr', AL, C)
    H_AC = _full_channel_contraction(GL_full, AC, GR_full, W, h1, pending,
                                     links)
    lam_AC = float((np.vdot(AC, H_AC) / np.vdot(AC, AC)).real)

    env = ExcitationEnvironment(AL, AR, C, GL, GR, W, D, d_g, V_L,
                                GL_full, GR_full, E_RL, E_LR,
                                r_RL, l_RL, r_LR, l_LR,
                                vumps_result.e_cell, lam_AC)
    env.sites_uc = getattr(vumps_result, "sites_uc", None)
    env.n_uc = getattr(vumps_result, "n_uc", None)
    return env


def _gauge_error(vumps_result):
    """||AL C - C AR|| relative to C: a bond direction whose Schmidt value
    is below it is not resolved by the solver."""
    AL, AR, C = vumps_result.AL, vumps_result.AR, vumps_result.C
    return float(np.linalg.norm(np.tensordot(AL, C, axes=([2], [0]))
                                - np.tensordot(C, AR, axes=([1], [0])))
                 / np.linalg.norm(C))


def _resolved_state(vumps_result, floor, below):
    """The VUMPSResult cut to the bond directions the state resolves
    (Schmidt values above `floor` times the largest), in mixed gauge again
    and with its environments rebuilt, or None when that leaves `below`
    directions or more (nothing new to cut). The physical state is the
    same to the weight dropped."""
    from . import vumps as _vumps  # lazy: vumps.py imports this module at load time

    C = vumps_result.C
    U, S, Vh = np.linalg.svd(C)
    r = int(np.count_nonzero(S > floor * S[0]))
    if r < 1 or r >= below:
        return None
    Up, Vp = U[:, :r], Vh[:r, :].conj().T
    AC = np.tensordot(vumps_result.AL, C, axes=([2], [0]))
    AC = np.einsum('al,asb,br->lsr', Up.conj(), AC, Vp)
    C = np.diag(S[:r]).astype(complex)
    AL, AR = _vumps._update_AL_AR(AC, C)
    W = vumps_result.W
    GL, GR, e_cell = _state_environments(AL, AR, W, C)
    return _vumps.VUMPSResult(
        vumps_result.sites_uc, vumps_result.n_uc, r, vumps_result.d_g,
        AL, AR, C, AC, GL, GR, W, e_cell, vumps_result.converged,
        vumps_result.niter_done, vumps_result.gauge_mismatch)


def build_excitation_environment(vumps_result, strings=None):
    """The ExcitationEnvironment of a converged `vumps.VUMPSResult`: its
    tangent space (`_plain_environment`) and, for a cell with fermionic
    sites and a Hamiltonian that conserves the fermion parity, the two
    parity sectors (`_add_parity_sectors`). `strings=False` keeps the
    single tangent space, for a chain on fermionic sites whose
    Hamiltonian has no fermionic operator.

    The parity of a tangent vector is defined on the bond directions the
    state has weight in. A state with more bond dimension than it needs (a
    product state at maxm>1, an insulator at a large maxm) is first cut to
    the directions it resolves, see `_resolved_state`."""
    env = _plain_environment(vumps_result)
    if strings is not None and not strings:
        return env
    if env.sites_uc is not None and cell_parity(env.sites_uc,
                                                env.n_uc) is not None:
        # before the parity is read, not only when it fails: arbitrary
        # tensors can pass its tests by chance and add levels of their own
        # (as vumps.resolved_state: a spare direction at 1.3 times the gauge
        # error of a solve that did not converge gave 3.07 for 5)
        gauge = _gauge_error(vumps_result)
        small = _resolved_state(
            vumps_result, max(_SCHMIDT_FLOORS[0], gauge, min(10*gauge, 1e-3)),
            vumps_result.D)
        if small is not None:
            vumps_result, env = small, _plain_environment(small)
    try:
        _add_parity_sectors(env)
        return env
    except _UnresolvedBond:
        pass
    kept = vumps_result.D
    for floor in _SCHMIDT_FLOORS:
        small = _resolved_state(vumps_result, floor, kept)
        if small is None:
            continue
        kept = small.D
        env = _plain_environment(small)
        try:
            _add_parity_sectors(env)
        except _UnresolvedBond:
            continue
        if floor > _SCHMIDT_FLOORS[0]:
            import warnings
            warnings.warn(
                "Infinite chain excitations: the VUMPS state was cut to the "
                "{} bond directions with a Schmidt value above {:.0e} of the "
                "largest, since the fermion parity is not defined on the "
                "others. Converge the state further (etol, maxiter) or use "
                "a smaller maxm.".format(kept, floor),
                RuntimeWarning, stacklevel=3)
        return env
    env = _plain_environment(vumps_result)
    try:
        _add_parity_sectors(env, tol=_PARITY_Q_LOOSE)
    except _UnresolvedBond:
        pass
    else:
        import warnings
        warnings.warn(
            "Infinite chain excitations: the fermion parity holds only "
            "roughly on this VUMPS state, so its excitation energies can be "
            "off by some per cent. Converge the state further (etol, "
            "maxiter) or use a smaller maxm.", RuntimeWarning, stacklevel=3)
        return env
    raise RuntimeError(
        "idmrg_excitations: the fermion parity of the ground state does "
        "not act inside its tangent space -- the VUMPS state is not "
        "converged well enough to give a parity to its excitations "
        "(lower etol, raise maxiter, or use a smaller maxm)")


def environment_from_mixed_gauge(site_types, h_intra_op, h_inter_op, n_uc,
                                 AL, AR, C, strings=None):
    """The ExcitationEnvironment of a mixed-gauge state given as arrays:
    AL, AR (D, d_g, D) and C (D, D) of the grouped cell, in the basis of
    the pyitensor site types, with the Hamiltonian as the term lists that
    `vumps.vumps_ground_state` takes. The automaton and the environments
    GL, GR are built here from the tensors. This is how the state of
    another backend (the snapshot of an itensor_version=3 session) gets
    its excitations."""
    from . import vumps as _vumps  # lazy: vumps.py imports this module at load time

    sites_uc, W_bulk = idmrg._build_automaton(h_intra_op, h_inter_op,
                                              site_types, n_uc)
    W = _vumps._group_automaton(W_bulk, n_uc)
    AL = np.ascontiguousarray(AL, dtype=complex)
    AR = np.ascontiguousarray(AR, dtype=complex)
    C = np.ascontiguousarray(C, dtype=complex)
    D, d_g = AL.shape[0], AL.shape[1]
    if d_g != W.shape[1]:
        raise ValueError(
            "idmrg_excitations.environment_from_mixed_gauge: the tensors "
            "have physical dimension {}, the cell of the Hamiltonian "
            "{}".format(d_g, W.shape[1]))
    GL, GR, e_cell = _state_environments(AL, AR, W, C)
    AC = np.tensordot(AL, C, axes=([2], [0]))
    result = _vumps.VUMPSResult(sites_uc, n_uc, D, d_g, AL, AR, C, AC,
                                GL, GR, W, e_cell, True, 0, 0.0)
    return build_excitation_environment(result, strings=strings)


class _Pieces:
    """The parts of H_eff(k) that do not depend on B, for one sector."""

    def __init__(self, env):
        ALs, AR = env.ALs, env.AR
        npend = len(env.pending)
        self.GL = env.GL_full[_F_IDX]
        self.GR = env.GR_full[_S_IDX]
        self.Lp = [env.GL_full[i + 2] for i in range(npend)]
        self.Rp = [env.GR_full[i + 2] for i in range(npend)]
        # ALs with everything that ends at or to the left of its site
        WL = _apply_op_ket(env.h1, ALs) + _cap_left(self.GL, ALs)
        for (_a, b), L in zip(env.pending, self.Lp):
            WL = WL + _cap_left(L, _apply_op_ket(b, ALs))
        self.WL = WL
        # ALs with everything that leaves its site in a pending channel
        self.aAL = [_apply_op_ket(a, ALs) for a, _b in env.pending]
        for i, j, m in env.links:
            self.aAL[j] = self.aAL[j] + _cap_left(self.Lp[i],
                                                  _apply_op_ket(m, ALs))
        self.bAL = [_apply_op_ket(b, ALs) for _a, b in env.pending]
        self.bAR = [_apply_op_ket(b, AR) for _a, b in env.pending]
        # AR with everything that a pending channel meets to its right
        self.rAR = list(self.bAR)
        for i, j, m in env.links:
            self.rAR[i] = self.rAR[i] + _cap_right(_apply_op_ket(m, AR),
                                                   self.Rp[j])
        # the links by the channel that they enter and that they leave
        self.into = [[(i, m, _apply_op_ket(m, AR)) for i, j, m in env.links
                      if j == p] for p in range(npend)]
        self.out = [[(j, m, _apply_op_ket(m, ALs)) for i, j, m in env.links
                     if i == p] for p in range(npend)]
        self.cAL = ALs.conj().reshape(-1, env.D)
        self.cART = AR.conj().reshape(env.D, -1).T


def _pieces(env):
    if env._pieces is None:
        env._pieces = _Pieces(env)
    return env._pieces


def _h_eff_action(k, X, env):
    """H_eff(k)[X] -- the momentum-dependent effective Hamiltonian acting
    on a tangent-space parameter X ((D*(d_g-1), D) matrix), returned in the
    same shape. Exactly the 3 terms this module's own docstring (algorithm
    step 4) and `ExcitationEnvironment`'s own docstring describe.

    It is `_h_eff_action_reference` with every transfer applied to its
    (D, D) matrix site by site, O(D^3 d_g), in place of a (D, D, D, D)
    tensor built for one use, and without the two solves that cannot
    contribute: the source of channel S of GBL is V_L^dag ALs = 0, and
    channel S of GBR enters only as ALs G_S, which the final V_L^dag
    removes."""
    p = _pieces(env)
    D, d_g = env.D, env.d_g
    resolve_L, resolve_R = _resolvents_for(env, k)
    phase = np.exp(1j * k)
    B = (env.V_L @ X).reshape(D, d_g, D)

    def close_left(T):      # apply_transfer_from_left(E(T, ALs), I)
        return T.reshape(-1, D).T @ p.cAL

    def close_right(T):     # apply_transfer(E(T, AR), I)
        return T.reshape(D, -1) @ p.cART

    aB = [_apply_op_ket(a, B) for a, _b in env.pending]
    bB = [_apply_op_ket(b, B) for _a, b in env.pending]
    # every term that ends at or to the left of B
    Z = _apply_op_ket(env.h1, B) + _cap_left(p.GL, B)
    for L, T in zip(p.Lp, bB):
        Z = Z + _cap_left(L, T)
    # what leaves B in a pending channel
    for j, into in enumerate(p.into):
        for i, op, _opAR in into:
            aB[j] = aB[j] + _cap_left(p.Lp[i], _apply_op_ket(op, B))
    # B in the center
    Y = Z + _cap_right(B, p.GR)
    for T, R in zip(aB, p.Rp):
        Y = Y + _cap_right(T, R)
    # B to the left
    T = Z
    G = {}
    for j in env.order:
        Ta = aB[j]
        for i, _op, opAR in p.into[j]:
            Ta = Ta + _cap_left(G[i], opAR)
        G[j] = close_left(Ta) / phase
        q = _cap_left(G[j], p.bAR[j])
        T = T + q
        Y = Y + (_cap_left(G[j], p.rAR[j]) if p.out[j] else q)
    Y = Y + _cap_left(resolve_L(close_left(T) / phase), env.AR)
    # B to the right
    G_F = resolve_R(close_right(B) * phase)
    Y = Y + _cap_right(p.WL, G_F)
    G = {}
    for i in reversed(env.order):
        Tb = _cap_right(p.bAL[i], G_F) + bB[i]
        for j, op, opAL in p.out[i]:
            Tb = Tb + _cap_right(opAL, G[j]) + _cap_right(
                _apply_op_ket(op, B), p.Rp[j])
        G[i] = close_right(Tb) * phase
        Y = Y + _cap_right(p.aAL[i], G[i])
    return env.V_L.conj().T @ Y.reshape(D * d_g, D)


def _h_eff_action_reference(k, X, env):
    """H_eff(k)[X] term by term, with the channel-resolved environments
    GBL(k), GBR(k) of `_build_GBL`/`_build_GBR`: the reference that
    `_h_eff_action` is tested against."""
    D, d_g = env.D, env.d_g
    AL, AR = env.ALs, env.AR
    B = (env.V_L @ X).reshape(D, d_g, D)

    Y = _full_channel_contraction(env.GL_full, B, env.GR_full, env.W, env.h1, env.pending, env.links)

    GBL = _build_GBL(env, B, k)
    Y = Y + _full_channel_contraction(GBL, AR, env.GR_full, env.W, env.h1, env.pending, env.links)

    GBR = _build_GBR(env, B, k)
    Y = Y + _full_channel_contraction(env.GL_full, AL, GBR, env.W, env.h1, env.pending, env.links)

    Y_mat = Y.reshape(D * d_g, D)
    return env.V_L.conj().T @ Y_mat


def _h_eff_action_many(k, Xs, env):
    """`_h_eff_action` on a stack Xs of shape (m, D*(d_g-1), D), every
    contraction and both resolvents taken for all of it at once. It gains
    with factorized resolvents only, D*D <= `_RESOLVENT_DENSE_MAX`."""
    p = _pieces(env)
    m, D, d_g = len(Xs), env.D, env.d_g
    resolve_L, resolve_R = _resolvents_for(env, k)
    phase = np.exp(1j * k)
    B = (env.V_L @ Xs).reshape(m, D, d_g, D)

    # As _cap_right and _cap_left, where either factor may be one array or
    # a stack of m of them.
    def cap_right(T, R):
        return (T.reshape(T.shape[:-3] + (D * d_g, D)) @ R).reshape(
            m, D, d_g, D)

    def cap_left(L, T):
        return (np.swapaxes(L, -1, -2)
                @ T.reshape(T.shape[:-3] + (D, d_g * D))).reshape(
            m, D, d_g, D)

    def close_left(T):
        return np.swapaxes(T.reshape(m, D * d_g, D), 1, 2) @ p.cAL

    def close_right(T):
        return T.reshape(m, D, d_g * D) @ p.cART

    aB = [_apply_op_ket(a, B) for a, _b in env.pending]
    bB = [_apply_op_ket(b, B) for _a, b in env.pending]
    Z = _apply_op_ket(env.h1, B) + cap_left(p.GL, B)
    for L, T in zip(p.Lp, bB):
        Z = Z + cap_left(L, T)
    # what leaves B in a pending channel
    for j, into in enumerate(p.into):
        for i, op, _opAR in into:
            aB[j] = aB[j] + cap_left(p.Lp[i], _apply_op_ket(op, B))
    # B in the center
    Y = Z + cap_right(B, p.GR)
    for T, R in zip(aB, p.Rp):
        Y = Y + cap_right(T, R)
    # B to the left
    T = Z
    G = {}
    for j in env.order:
        Ta = aB[j]
        for i, _op, opAR in p.into[j]:
            Ta = Ta + cap_left(G[i], opAR)
        G[j] = close_left(Ta) / phase
        q = cap_left(G[j], p.bAR[j])
        T = T + q
        Y = Y + (cap_left(G[j], p.rAR[j]) if p.out[j] else q)
    Y = Y + cap_left(resolve_L(close_left(T) / phase), env.AR)
    # B to the right
    G_F = resolve_R(close_right(B) * phase)
    Y = Y + cap_right(p.WL, G_F)
    G = {}
    for i in reversed(env.order):
        Tb = cap_right(p.bAL[i], G_F) + bB[i]
        for j, op, opAL in p.out[i]:
            Tb = Tb + cap_right(opAL, G[j]) + cap_right(
                _apply_op_ket(op, B), p.Rp[j])
        G[i] = close_right(Tb) * phase
        Y = Y + cap_right(p.aAL[i], G[i])
    return env.V_L.conj().T @ Y.reshape(m, D * d_g, D)


# Memory of one stack of columns in `_build_H_eff_dense`, about 20 complex
# tensors (D, d_g, D) per column.
_DENSE_BUILD_BYTES = 2 ** 28


def _build_H_eff_dense(k, env):
    """Dense (Dx*D, Dx*D) matrix representing H_eff(k), Dx=D*(d_g-1) --
    built from stacks of basis vectors (`_h_eff_action_many`), and one
    vector at a time where the resolvents are not factorized.
    No metric reduction is needed (unlike the now-superseded uniform-gauge
    version of this module) -- see this module's own docstring, algorithm
    step 1, for why the mixed-gauge tangent-space norm is already the
    trivial Euclidean one in this (Dx, D)-shaped X basis."""
    n = env.dim
    D = env.D
    H = np.zeros((n, n), dtype=complex)
    if D * D <= _RESOLVENT_DENSE_MAX:
        step = max(1, _DENSE_BUILD_BYTES // (320 * D * D * env.d_g))
        for j in range(0, n, step):
            cols = np.arange(j, min(j + step, n))
            x = np.zeros((len(cols), n), dtype=complex)
            x[np.arange(len(cols)), cols] = 1.0
            H[:, cols] = env.pack_many(
                _h_eff_action_many(k, env.unpack_many(x), env)).T
        return H
    xt = np.zeros(n, dtype=complex)
    for j in range(n):
        xt[j] = 1.0
        H[:, j] = env.apply(k, xt)
        xt[j] = 0.0
    return H


def _lowest_dense(k, env, n):
    """(w, X_list): the `n` lowest eigenpairs of H_eff(k), by building the
    matrix and diagonalizing it. Exact, and the cheaper of the two paths
    when `dim` is small -- see `_DENSE_EIG_MAX`."""
    if env.dim == 0:
        return np.zeros(0), []
    Hmat = _build_H_eff_dense(k, env)
    # Hermitize. H_eff is Hermitian analytically; what this removes is
    # numerical noise, measured at ~1e-16 relative for k away from 0 and
    # ~1e-11 at exactly k=0, where `_channel_resolvent`'s own regularizing
    # projector is armed and its residual inherits the ground state's own
    # VUMPS convergence tolerance.
    Hmat = (Hmat + Hmat.conj().T) / 2
    w, V = np.linalg.eigh(Hmat)
    order = np.argsort(w)[:n]
    return w[order], [env.unpack(V[:, j]) for j in order]


def _lowest_iterative(k, env, n):
    """(w, X_list) via Lanczos on `_h_eff_action` directly, or None if the
    iterative solve did not produce eigenpairs good enough to trust.

    This is the whole point of not assembling H_eff(k): the dense build
    costs `dim` = D*D*(d_g-1) applications of `_h_eff_action`, while ARPACK
    needs a few hundred of them regardless of `dim` (measured, see
    `_ITERATIVE_EIG_TOL`) -- so this wins once `dim` is the larger of the
    two, and `_DENSE_EIG_MAX` is where that happens. Returning None rather
    than a bad answer keeps the same contract `_solve_linear_map` has -- the
    iterative path is never allowed to be *less* reliable than the dense one
    it replaces, only cheaper.

    What follows is the n=1 route, a single ARPACK call; n>=2 goes to
    `_lowest_iterative_deflated` instead, one deflated Lanczos run per
    value, since a single Krylov space cannot hold the second copy of a
    degenerate eigenvalue (see that function for the measurement). Two
    details of the n=1 route are not optional:

    - `v0` is fixed and deterministic. ARPACK's default start vector is
      random, which would make a near-degenerate or gapless dispersion come
      out slightly differently run to run -- exactly the regime the n_uc=2
      Heisenberg cross-checks live in.
    - the eigenpairs are residual-checked before being returned, which also
      covers the Hermiticity question: Lanczos assumes a Hermitian operator,
      and if the H-vs-H^dagger asymmetry that `_lowest_dense` averages away
      were ever structural rather than noise, it would show up here as a
      residual this check rejects."""
    if n >= 2:
        return _lowest_iterative_deflated(k, env, n)

    from scipy.sparse.linalg import ArpackError, ArpackNoConvergence
    from scipy.sparse.linalg import LinearOperator, eigsh

    dim = env.dim

    def matvec(x):
        return env.apply(k, x)

    op = LinearOperator((dim, dim), dtype=complex, matvec=matvec)
    v0 = np.ones(dim, dtype=complex) / np.sqrt(dim)
    try:
        w, V = eigsh(op, k=n, which="SA", v0=v0, tol=_ITERATIVE_EIG_TOL)
    except (ArpackNoConvergence, ArpackError):
        return None

    order = np.argsort(w)
    w, V = w[order], V[:, order]
    scale = max(np.max(np.abs(w)), 1.0)
    for j in range(len(w)):
        resid = np.linalg.norm(matvec(V[:, j]) - w[j] * V[:, j])
        if resid / scale > _ITERATIVE_EIG_RESIDUAL_MAX:
            return None
    return w, [env.unpack(V[:, j]) for j in range(len(w))]


def _deflated_lanczos_run(act, v0, found, niter, residual_tol):
    """(value, vector, top): the lowest eigenpair of the Hermitian map
    `act` by Lanczos with full reorthogonalization, from the unit vector
    `v0`, kept orthogonal to the columns of `found` (an orthonormal
    (dim, j) array, possibly empty), plus the run's largest Ritz value,
    which the caller sizes its deflation shift from. None when the run did
    not converge within `niter` or broke down first. One run of the C++
    port's vx_lanczos_lowest (mpscpp3/chain_session.h), step for step.

    The stopping test is the RESIDUAL of the lowest Ritz pair, beta*|s_m|
    (free from the tridiagonal problem), not "the lowest Ritz value stopped
    moving": the value error is quadratic in the vector error, so a value
    that has settled at 1e-12 leaves the vector at ~1e-6, and here the
    vector is what the next run deflates against. A breakdown (beta below
    1e-12) before that test passes is refused too: the invariant subspace
    it found is genuine, but nothing here says it holds the lowest
    eigenvalue of the whole map."""
    from scipy.linalg import eigh_tridiagonal, eigvalsh_tridiagonal

    dim = v0.size
    mmax = min(niter, dim)
    Q = np.zeros((min(mmax, 64), dim), dtype=complex)   # grown on demand
    Q[0] = v0
    alphas, betas = [], []
    w = act(v0)
    alpha = float(np.vdot(v0, w).real)
    alphas.append(alpha)
    w = w - alpha * v0
    for step in range(1, mmax + 1):
        m = len(alphas)
        a = np.asarray(alphas)
        b = np.asarray(betas)
        if m == 1:
            ev, s = a.copy(), np.ones((1, 1))
        else:
            ev, s = eigh_tridiagonal(a, b, select="i", select_range=(0, 0))
        beta = float(np.linalg.norm(w))
        if beta * abs(s[-1, 0]) < residual_tol * max(1.0, abs(ev[0])):
            vec = s[:, 0] @ Q[:m]
            top = ev[0] if m == 1 else eigvalsh_tridiagonal(
                a, b, select="i", select_range=(m - 1, m - 1))[0]
            return float(ev[0]), vec, float(top)
        if step == mmax or beta < 1e-12:
            return None
        betas.append(beta)
        q = w / beta
        if m == Q.shape[0]:
            Q = np.concatenate([Q, np.zeros((min(m, mmax + 1 - m), dim),
                                            dtype=complex)])
        Q[m] = q
        w = act(q)
        alpha = float(np.vdot(q, w).real)
        alphas.append(alpha)
        w = w - alpha * q - beta * Q[m - 1]
        # Full reorthogonalization, twice (classical Gram-Schmidt needs the
        # second pass to be as good as the modified one), against every
        # Lanczos vector and against the vectors already found, which keeps
        # the run inside the subspace the deflation confines it to.
        for _ in range(2):
            w = w - Q[:m + 1].T @ (Q[:m + 1].conj() @ w)
            if found.shape[1]:
                w = w - found @ (found.conj().T @ w)
    return None


def _lowest_iterative_deflated(k, env, n):
    """(w, X_list) for n>=2: the n lowest eigenpairs of H_eff(k), with
    multiplicity, by n SEQUENTIAL Lanczos runs, each on the operator with
    the previous runs' eigenvectors deflated away, or None if any run
    produced something this cannot vouch for, in which case the caller
    takes the dense path. The C++ port's vx_lanczos_lowest, ported.

    Why not the single ARPACK call n=1 uses: a single-vector Krylov space
    holds only one direction out of a degenerate eigenspace, so the second
    copy of a degenerate eigenvalue is absent from it and the n lowest Ritz
    values are then a list of DISTINCT eigenvalues. Each one is a genuine
    eigenpair, so no residual test catches it. Measured on the critical
    n_uc=2 Heisenberg cell at maxm=10 (dim=300), whose lowest level at
    k!=0 is the exactly degenerate transverse pair of the magnon triplet,
    that call returned [0.289896072 0.291597913 0.313428946] at k=0.37
    against the dense [0.289896072 0.289896072 0.291597913]. The audit's
    probe found it wrong in 24 of 36 (seed, k, n) calls over three seeds,
    four momenta and n=2,3,4, and another VUMPS run of the same cell in 7
    of 16 over the same momenta and n=1..4; which calls miss moves with the
    state, and n=1 never did.

    What the port keeps, each for a measured reason:

    - A FRESH generic start per run, orthogonalized against the vectors
      already found. Deflation alone is not enough: a run started from the
      previous run's start (or from the constant vector) has no component
      in the rest of the eigenspace and fails exactly like the single call,
      measured to every printed digit on that same cell. The starts are
      seeded by the run index through their own `default_rng`, so the
      answer is the same run to run and the caller's global numpy stream is
      not touched.
    - Deflation by SHIFT, y += shift*u<u,x>, not by projection: a converged
      vector is converged to the residual tolerance, not exactly, and the
      shift pushes whatever of it leaks back above the rest of the spectrum
      rather than letting the next run rediscover it. The shift is sized
      from the first run's own Ritz range, 2*(top-bottom) + 2*max(1,|bottom|),
      the C++ port's expression; the range is a lower bound on the width of
      the spectrum, hence the margin.
    - Each value's residual is re-measured against the UNDEFLATED operator
      (one extra application per run), and the values must come out
      ascending: a run that lands below the previous one means an earlier
      run missed something, so the whole answer is refused rather than
      sorted into shape.

    Returns the values in the order found, ascending to within
    `_ITERATIVE_EIG_RESIDUAL_MAX`, and the vectors as an orthonormal set, so
    inside a degenerate multiplet they are one arbitrary basis of it."""
    dim = env.dim

    def matvec(x):
        return env.apply(k, x)

    found = np.zeros((dim, 0), dtype=complex)
    vals = []
    shift = 0.0
    for run in range(n):
        def act(x, F=found, shift=shift):
            y = matvec(x)
            if F.shape[1]:
                y = y + shift * (F @ (F.conj().T @ x))
            return y

        rng = np.random.default_rng(run)
        v0 = rng.standard_normal(dim) + 1j * rng.standard_normal(dim)
        if found.shape[1]:
            v0 = v0 - found @ (found.conj().T @ v0)
        nrm = np.linalg.norm(v0)
        if not nrm > 0:
            return None
        got = _deflated_lanczos_run(act, v0 / nrm, found,
                                    _ITERATIVE_EIG_MAX_ITER, _ITERATIVE_EIG_TOL)
        if got is None:
            return None
        val, vec, top = got
        if run == 0:
            shift = 2.0 * abs(top - val) + 2.0 * max(1.0, abs(val))
        scale = max(1.0, abs(val))
        if np.linalg.norm(matvec(vec) - val * vec) > _ITERATIVE_EIG_RESIDUAL_MAX * scale:
            return None
        if vals and val < vals[-1] - _ITERATIVE_EIG_RESIDUAL_MAX * scale:
            return None
        if found.shape[1]:
            vec = vec - found @ (found.conj().T @ vec)
        nv = np.linalg.norm(vec)
        if not nv > 0.5:    # a Ritz vector of the deflated run has norm ~1 here
            return None
        found = np.concatenate([found, (vec / nv)[:, None]], axis=1)
        vals.append(val)
    return np.asarray(vals), [env.unpack(found[:, j]) for j in range(n)]


def _sectors(env, sector):
    """The tangent spaces that `sector` names: None for all of them (one
    on a chain without fermions, the even and the odd one on a fermionic
    chain), "even" or "odd" for one."""
    if sector not in (None, "even", "odd"):
        raise ValueError("idmrg_excitations: sector must be None, \"even\" "
                         "or \"odd\", got {!r}".format(sector))
    if env.odd is None:
        if sector == "odd":
            raise ValueError(
                "idmrg_excitations: this chain has no fermion parity "
                "sectors, so it has no parity-odd excitations")
        return [env]
    if sector == "even":
        return [env.even]
    if sector == "odd":
        return [env.odd]
    return [env.even, env.odd]


def excitation_energies(env, k, n=1, return_vectors=False, sector=None):
    """The lowest `n` excitation energies (above the ground state) at
    momentum `k` (radians, per unit cell) of the tangent-space/
    quasiparticle excitation ansatz.

    On a fermionic chain (`env.odd` is not None) they are the lowest `n`
    over the two sectors, the parity-even one and the parity-odd one with
    its Jordan-Wigner string, see `_add_parity_sectors`; `sector="even"`
    or `"odd"` asks for one of them. The momentum of an odd level is that
    of sum_n e^{ikn} c^dag_n |Psi>.

    Solves the *ordinary* (not generalized -- see this module's own
    docstring, algorithm step 1) Hermitian eigenproblem H_eff(k)[X] =
    lambda*X, then subtracts `env.lam_AC` from every raw eigenvalue -- see
    `ExcitationEnvironment`'s own docstring for why this, not `env.e_cell`,
    is the correct renormalization constant.

    Two solvers, picked by problem size (`_DENSE_EIG_MAX`): assemble
    H_eff(k) and call `eigh` for small ones, Lanczos on `_h_eff_action`
    directly for large ones (one ARPACK call at n=1, one deflated run per
    value at n>=2, so that a degenerate level comes back with its
    multiplicity -- see `_lowest_iterative_deflated`), falling back to the
    dense path if the iterative solve does not converge to an acceptable
    residual or comes out non-ascending. Both are
    exercised by the test suite (the threshold is monkeypatched, the same
    way `_DENSE_SOLVE_MAX` is). The dense path is not vestigial: `dim` can
    legitimately be 1 (a D=1 spin-1/2 chain), where `eigsh` cannot be used
    at all since ARPACK needs `nev < dim`.

    `return_vectors=True` additionally returns the tangent-space parameters
    X (a list of (D*(d_g-1), D) arrays, one per returned energy, in the same
    order). The excitation tensor itself is B = (V_L @ X).reshape(D, d_g, D)
    -- what a spectral weight <Psi|O|Phi_k(B)> is built from."""
    found = []
    for sec in _sectors(env, sector):
        dim = sec.dim
        m = min(n, dim)
        got = None
        if dim > _DENSE_EIG_MAX and m < dim:  # ARPACK needs nev < dim
            got = _lowest_iterative(k, sec, m)
        if got is None:
            got = _lowest_dense(k, sec, m)
        w, X_list = got
        found.append((np.asarray(w) - sec.lam_AC, X_list))

    if len(found) == 1:
        w, X_list = found[0]
    else:
        if return_vectors:
            raise ValueError(
                "idmrg_excitations.excitation_energies: the vectors of the "
                "two parity sectors live in different tangent spaces, ask "
                "for them with sector=\"even\" or sector=\"odd\"")
        w = np.sort(np.concatenate([f[0] for f in found]))[:n]
        X_list = None
    if return_vectors:
        return w, X_list
    return w


# ---------------------------------------------------------------------------
# Spectral weights: <Phi_k(B)|O(k)|Psi>, the exact delta-peak weight of each
# excitation branch (docs/idmrg_improvement_plan.md item 2).
# ---------------------------------------------------------------------------

def _spectral_resolvent(phase_factor, E, X0, side, D):
    """A `solve(source) -> G` callable for the *transposed*, deflated
    geometric-series map

        (I - phase_factor*T + Pi)[G] = source,   T[G] = E.apply(side)(G)

    where `T`'s dominant eigenvalue is exactly 1 with right eigenvector the
    identity and left eigenvector `X0` (normalized to trace(X0)=1), and
    `Pi[G] = I * sum(X0 * G)` is that eigenvalue's own spectral projector
    written in the *bilinear* pairing `<X,Y> = sum_a X[a]*Y[a]` (no
    conjugation anywhere -- this whole helper lives on the transposed side
    of `_spectral_source_vector`'s own derivation, see its docstring).

    `Pi` is added at EVERY momentum, not only at the singular one. That is
    deliberate and is exactly what makes this well-conditioned near k=0:
    deflating replaces the identity direction's own eigenvalue 1-phase_factor
    (which vanishes at k=0, and is merely tiny just next to it) by
    2-phase_factor, leaving every other direction untouched. The resulting
    G differs from the un-deflated solution by a multiple of the identity,
    and `_spectral_source_vector` contracts that multiple into a multiple of
    AC, which its own final V_L^dagger projection annihilates exactly (V_L
    is built as the null space of AL_mat^dagger, and AC = AL_mat @ C) -- so
    the returned spectral weight is unchanged while the conditioning is
    bounded uniformly in k. Doing this only at k==0, the way
    `_channel_resolvent` has to, would leave a genuinely ill-conditioned
    solve at every small-but-nonzero momentum.

    Same dense-vs-iterative split (and same threshold) as
    `_channel_resolvent`: LU-factor the (D*D,D*D) map once and reuse it,
    or GMRES on the callable above `_RESOLVENT_DENSE_MAX`.

    `X0` is that matrix, or a pair `(R0, X0)` when the right eigenvector
    of `T` is `R0` and not the identity (the transfer with the parity
    string, `Pi[G] = R0 * sum(X0 * G)`), or None for a `T` of spectral
    radius below 1, which needs no deflation."""
    if X0 is None:
        R0 = None
    elif isinstance(X0, tuple):
        R0, X0 = X0
    else:
        R0 = np.eye(D)

    transfer = E.apply(side)

    def action(G):
        out = G - phase_factor * transfer(G)
        if R0 is not None:
            out = out + R0 * np.sum(X0 * G)
        return out

    def dense_matrix():
        # I - phase_factor*E as a matrix plus one outer product, filled
        # directly as in `_channel_resolvent`
        n = D * D
        Mat = -phase_factor * E.matrix(side)
        Mat[np.diag_indices(n)] += 1.0
        if R0 is not None:
            Mat = Mat + np.outer(R0.reshape(-1), X0.reshape(-1))
        return Mat

    lu_cache = []

    def dense_solve(source):
        if not lu_cache:
            lu_cache.append(lu_factor(dense_matrix()))
        return lu_solve(lu_cache[0], source.reshape(-1)).reshape(D, D)

    if D * D <= _RESOLVENT_DENSE_MAX:
        return dense_solve

    from scipy.sparse.linalg import LinearOperator, gmres

    n = D * D
    op = LinearOperator((n, n), dtype=complex,
                         matvec=lambda x: action(x.reshape(D, D)).reshape(-1))

    def solve(source):
        rhs = source.reshape(-1)
        try:
            x, info = gmres(op, rhs, rtol=_ITERATIVE_SOLVE_RTOL, atol=0.0,
                             restart=min(n, 100), maxiter=200)
        except TypeError:  # scipy < 1.12 spells rtol "tol"
            x, info = gmres(op, rhs, tol=_ITERATIVE_SOLVE_RTOL, atol=0.0,
                             restart=min(n, 100), maxiter=200)
        if info == 0:
            return x.reshape(D, D)
        return dense_solve(source)

    return solve


def _spectral_cache(env):
    """The momentum-independent pieces `_spectral_source_vector` needs,
    built on first use and stashed on the environment: (AC, E_RR, E_LL,
    rho_R, rho_L).

    `rho_R = C^dagger C` and `rho_L = C C^dagger` are the two transfer
    matrices' own non-trivial fixed points, written in closed form rather
    than found by an eigensolve -- both are exact identities of the mixed
    canonical gauge (AC = AL@C = C@AR, AL left-orthonormal, AR right-
    orthonormal), confirmed directly: propagating C^dagger C forward
    through E_RR gives sum_p AC_p^dagger AC_p = C^dagger (sum_p AL_p^dagger
    AL_p) C = C^dagger C, and the mirror for C C^dagger through E_LL. The
    *other* fixed point of each is the identity on both sides, by the same
    orthonormality. Normalized to trace 1 so the deflation projector
    `_spectral_resolvent` builds from them is idempotent."""
    cached = env._spectral_pieces
    if cached is not None:
        return cached
    AL, AR, C = env.AL, env.AR, env.C
    AC = np.tensordot(AL, C, axes=([2], [0]))
    if env.cell_parity is None:
        rho_R = C.conj().T @ C
        rho_L = C @ C.conj().T
        rho_R = rho_R / np.trace(rho_R)
        rho_L = rho_L / np.trace(rho_L)
        cached = (AC, AC, _SiteTransfer(AR, AR), _SiteTransfer(AL, AL),
                  rho_R, rho_L)
    else:
        # The string sector, see `_spectral_source_vector`: the cells
        # between the excitation and an operator to its right carry P on
        # the ket, and the bra to the left of the excitation is P.AL.
        ph = env.cell_parity[None, :, None]
        E_RR = _SiteTransfer(ph * AR, AR)
        E_LL = _SiteTransfer(AL, env.ALs)
        defl_R = defl_L = None
        if env.gauge is not None:
            eta, D = env.gauge.eta, env.D
            R0 = _fixed_vector(E_RR.right, eta, env.gauge.w, D)
            L0 = _fixed_vector(E_LL.left, eta, env.gauge.u.T, D)
            defl_R = (R0, R0.conj())
            defl_L = (L0, L0.conj())
        cached = (AC, ph * AC, E_RR, E_LL, defl_R, defl_L)
    env._spectral_pieces = cached
    return cached


def _spectral_resolvents_for(env, k):
    """(solve_R, solve_L): this momentum's two `_spectral_resolvent`
    callables, cached on the environment exactly the way `_resolvents_for`
    caches the H_eff(k) ones -- the matrices depend only on `k`, never on
    the operator, so one entry serves every operator asked for at this
    momentum (and every branch, since `_spectral_source_vector` needs the
    two solves once in total, not once per branch)."""
    cache = env._spectral_resolvent_cache
    key = float(k)
    if key not in cache:
        _, _, E_RR, E_LL, rho_R, rho_L = _spectral_cache(env)
        phase = np.exp(1j * k)
        _store_momentum(cache, key, (
            _spectral_resolvent(phase, E_RR, rho_R, "right", env.D),
            _spectral_resolvent(1.0 / phase, E_LL, rho_L, "left", env.D),
        ), env.D)
    return cache[key]


def _spectral_source_vector(env, M, k):
    """v: the (Dx, D) matrix (Dx = D*(d_g-1)) representing the linear
    functional `X -> <Phi_k(V_L X) | O(k) | Psi>` as `trace(X^dagger @ v)`,
    for the supersite-local operator `M` (a d_g x d_g dense matrix in this
    module's own M[i,o] convention) and momentum `k` (radians per unit
    cell).

    == What is being computed ==

    With this module's own momentum convention |Phi_k(B)> = sum_n e^{ikn}
    |...AL AL B_n AR AR...> and O(k) = (1/sqrt(N)) sum_m e^{ikm} O_m, the
    overlap of the *normalized* ansatz state (norm sqrt(N * trace(X^dagger
    X)), the cross terms vanishing by the left gauge fixing) with O(k)|Psi>
    is exactly the per-site, N-independent quantity

        S(k) = sum_j e^{ikj} <B at 0 | O_j | Psi>

    (both factors of N cancel), which is what this returns in the X basis.
    Vanderstraeten, Haegeman & Verstraete, arXiv:1810.07006 Sec. 6.3
    ("dynamical correlations"), and Osborne & McCulloch, arXiv:2408.17117,
    for the same object written recursively.

    == The three regions ==

    Put the ket in mixed canonical form with its center at site 0 (AL to
    the left, AC at 0, AR to the right -- a valid gauge choice at any cut,
    see vumps.two_point_correlator's own docstring) and the bra with its
    excitation tensor B at site 0. Then, since AL is left- and AR is
    right-orthonormal, both semi-infinite background halves close to the
    identity and only three regions survive:

    - `j == 0`: the operator sits on the excitation itself, contributing
      `_apply_op_ket(M, AC)` directly.
    - `j > 0`: an (AR,AR) transfer chain to the right of the excitation,
      resummed as a geometric series `sum_{m>=0} (e^{ik} E_RR)^m` and
      capped by one operator-carrying transfer and the identity.
    - `j < 0`: the mirror, an (AL,AL) chain with `e^{-ik}`.

    Both series converge even at k=0 despite the transfer matrices' own
    unit dominant eigenvalue, because the source of each is orthogonal to
    the corresponding dominant eigenvector: both reduce to
    `sum conj(B) * AC = trace(X^dagger V_L^dagger AL_mat C) = 0`, which is
    the left gauge-fixing condition itself. The deflation
    `_spectral_resolvent` applies is therefore a conditioning device only,
    never a physical regularization -- see its own docstring.

    == Why the solves are transposed ==

    Written forwards, each geometric series takes a B-dependent source and
    the whole expression is one scalar, so producing `v` (i.e. keeping B's
    legs open) would need one linear solve per basis element of B --
    D^2*d_g solves per momentum. Transposing each solve instead (the map
    `_apply_transfer_from_left` and `_apply_transfer` are each other's
    transpose under the bilinear pairing, with the *same* E) moves the
    solve to the B-independent end of the contraction, so the whole source
    vector -- every branch's weight, and the sum rule below -- costs
    exactly two solves per momentum regardless of D, d_g or how many
    branches the caller wants.

    == Sum rule ==

    For a supersite-local O, O(k)|Psi> lies *exactly* inside the
    tangent space (B = O.A is itself a valid excitation tensor), so
    summing |<X_alpha, v>|^2 over a complete eigenbasis {X_alpha} of
    H_eff(k) -- i.e. `norm(v)**2` -- is the per-site *connected* static
    structure factor sum_r e^{ikr} (<O_0 O_r> - <O>^2). The connectedness
    is automatic and needs no explicit <O> subtraction: the disconnected
    piece lives entirely along the identity direction the transposed solves
    leave undetermined, and `V_L^dagger` annihilates it (see
    `_spectral_resolvent`). `spectral_weights(..., return_total=True)`
    exposes this number, and tests/test_infinite_chain_spectral.py checks
    it against an independent real-space correlator sum."""
    D, d_g = env.D, env.d_g
    AL, AR = env.AL, env.AR
    AC, AC_right = _spectral_cache(env)[:2]
    solve_R, solve_L = _spectral_resolvents_for(env, k)
    phase = np.exp(1j * k)
    I = np.eye(D, dtype=complex)

    # j == 0.
    v = _apply_op_ket(M, AC)

    # j > 0: cap = trace(apply_transfer_from_left(E_RR_O, Y)), so the
    # transposed chain starts from apply_transfer(E_RR_O, I), applied site
    # by site. In the string sector AC_right is P.AC.
    G = solve_R(idmrg._apply_site_transfer(AR, M, I))
    v = v + phase * _cap_right(AC_right, G)

    # j < 0: the mirror. cap = trace(apply_transfer(E_LL_O, Y)), so the
    # transposed chain starts from apply_transfer_from_left(E_LL_O, I),
    # with the bra of the sector (AL, or P.AL in the string sector).
    G = solve_L(idmrg._apply_site_transfer_from_left(AL, M, I, bra=env.ALs))
    v = v + _cap_left(G, AC) / phase

    return env.V_L.conj().T @ v.reshape(D * d_g, D)


def spectral_weights(env, k, M, n=1, return_total=False, odd=False):
    """(energies, weights): the lowest `n` excitation energies at momentum
    `k` (radians per unit cell) together with their exact delta-peak
    spectral weights for the supersite-local operator `M` (a d_g x d_g
    dense matrix, M[i,o] convention -- `vumps._embed_group_operator` builds
    one from a named operator on a chosen sub-site of the unit cell).

    `weights[a] = |<k,a| O(k) |Psi>|^2` for the normalized ansatz state
    `|k,a>` and `O(k) = N^{-1/2} sum_m e^{ikm} O_m`, i.e. exactly the
    residue of the delta peak that branch contributes to the zero-
    temperature dynamical structure factor

        S(k, w) = sum_a weights[a] * delta(w - energies[a])

    -- a *momentum-resolved* dynamical correlator directly in the
    thermodynamic limit, with no finite window and no broadening beyond
    whatever the caller chooses to apply afterwards. Both arrays are
    ordered by energy, matching `excitation_energies`' own ordering.

    `return_total=True` additionally returns the branch-complete total
    `sum_a |<k,a|O(k)|Psi>|^2` over EVERY branch, not just the `n`
    requested -- the per-site connected static structure factor at this
    momentum (see `_spectral_source_vector`'s own "Sum rule" section for
    why that identity is exact here). Comparing `weights.sum()` against it
    says how much of the k-resolved spectral weight the branches actually
    returned carry, which is the practical measure of whether a
    single-mode picture is adequate at that momentum. It costs nothing
    extra: it is the squared norm of the same source vector every weight is
    an inner product against.

    Two things to know before reading an individual weight:

    - **Within a degenerate multiplet the split between branches is
      basis-arbitrary**, since both solvers return an arbitrary
      orthonormal basis of a degenerate eigenspace (`numpy.linalg.eigh`
      on the dense path; on the iterative path one member per deflated
      Lanczos run, each from its own generic start). Both return every
      member, i.e. the n lowest values with multiplicity, which is what
      makes the multiplet sum below formable at all: before
      `_lowest_iterative_deflated` existed, a single ARPACK call above
      `_DENSE_EIG_MAX` could return one member of a degenerate pair and
      the next level in place of the other. Only the
      multiplet-summed weight is physical. This is not a corner case on a
      symmetric model: on the AKLT chain at D=2 the eight branches split
      into an SU(2) triplet and a quintuplet at every momentum, and the
      triplet's three individual weights come out ~0.08/0.84/0.08 while
      their sum is the whole `return_total`. At finite D on a model with
      no exact MPS ground state the multiplet is only *approximately*
      degenerate -- split by the variational error, not by machine
      precision: measured at 1.6e-5 on the Haldane chain at D=16, against
      a 1e-13 splitting at D=12 of the same chain, i.e. not even monotonic
      in D, since it tracks how well that particular VUMPS run converged.
      So group branches by the multiplet's own size (the physics), not by
      a fixed energy tolerance -- a 1e-6 tolerance silently reports one
      member's arbitrary share (0.43 instead of 0.97) on exactly that
      D=16 case.
    - **A near-zero fraction means the wrong branches were asked for, not
      that there is no response.** The operator can be forbidden by a
      selection rule from reaching the branches returned -- exactly what
      happens above the multiplet crossing on that same AKLT chain, where
      below k~0.9 the *lowest* branch is the quintuplet and `Sz` cannot
      reach it at all (weight ~1e-23), while the triplet carrying all of
      the weight sits above it. Raising `n` is the fix; `return_total` is
      what makes the situation visible rather than silent.

    The momentum sign convention is this module's own (|Phi_k> = sum_n
    e^{ikn}|...B_n...>); flipping it relabels k <-> -k and nothing else.

    On a fermionic chain the energies are those of the sector the operator
    reaches: the even sector for an operator that conserves the fermion
    parity, and with `odd=True` the odd sector for a fermionic operator,
    where `M` holds the operator with F on the sites of the cell to its
    left and the cells further left carry the string (O(k) is then
    N^{-1/2} sum_m e^{ikm} c_m). The total is the weight of O(k)|Psi> in
    that sector."""
    name = "odd" if odd else ("even" if env.odd is not None else None)
    sec = _sectors(env, name)[0]
    w, X_list = excitation_energies(env, k, n=n, return_vectors=True,
                                    sector=name)
    v = _spectral_source_vector(sec, M, k)
    weights = np.array([abs(np.vdot(X, v)) ** 2 for X in X_list])
    if return_total:
        vs = sec.pack(v)
        return w, weights, float(np.vdot(vs, vs).real)
    return w, weights
