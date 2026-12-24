"""Matrix-free, pure-Python Implicitly Restarted Arnoldi Method (IRAM),
adapted from ARPACK (https://bitbucket.org/chaoyang2013/arpack, SRC/zn*.f
-- the double-complex non-symmetric driver znaupd/znaup2/znaitr/znapps/
zneigh/zngets/zsortc) so it runs directly against dmrgpy's own MPS/ED
wavefunction objects instead of flat numpy arrays, with no BLAS/LAPACK
Fortran dependency and no reverse-communication interface (there is no
separate process here, so Op(x) is just called directly).

Why the *complex* ARPACK routines, not the real double-precision ones
(dnaupd/...)?  dmrgpy's Hamiltonians and wavefunctions are complex-valued
already (non-Hermitian models routinely have complex spectra), so there is
nothing to gain from ARPACK's real-arithmetic double-shift trick (which
exists purely to keep dnaupd's *dense linear algebra* in real BLAS/LAPACK
for speed on flat arrays). Working in complex arithmetic throughout lets
each implicit-restart shift be a single (possibly complex) Ritz value,
applied with a single-shift QR step -- no need for dnapps's paired
double-shift bookkeeping to keep complex-conjugate Ritz pairs together.

Why numpy.linalg.qr instead of porting znapps's Givens-rotation bulge
chase? Sorensen's 1992 "Implicit Application of Polynomial Filters in a
k-Step Arnoldi Method" (the paper both dnapps and znapps implement) shows
that applying a shift mu via a single-shift QR step of the *whole* current
Hessenberg matrix H (Q,R = qr(H-mu*I); H <- Q^H H Q) produces exactly the
same orthogonal transform as ARPACK's O(ncv^2) hand-rolled bulge chase --
bulge chasing is only ARPACK's dense-linear-algebra *implementation*
detail for that identity, not part of the mathematical algorithm. Since
the Krylov subspace size ncv here is tiny (order 10-50) while a single
Op(x) is an MPO*MPS application, the O(ncv^3) cost of a plain dense QR per
shift is negligible -- there is nothing to gain from bulge chasing's extra
implementation complexity. Applying each shift's QR to the *already
transformed* H (not to a freshly-formed product polynomial prod(H-mu_i*I))
keeps the conditioning equivalent to sequential bulge chasing rather than
the numerically worse direct-polynomial formulation.

Ported pieces, and their ARPACK sources:
  arnoldi_extend  <- znaitr.f  (build/extend a length-k factorization by
                      classical Gram-Schmidt with iterative refinement,
                      the 0.717 ratio test and 2-pass retry policy taken
                      directly from znaitr's STEP5/STEP6 comments)
  hessenberg_ritz <- zneigh.f  (eigenvalues + Ritz estimates of H;
                      zneigh needs zlahqr+ztrevc to get eigenvectors of a
                      real-arithmetic-friendly Schur form -- here
                      numpy.linalg.eig gives the same normalized
                      eigenvectors of the small complex H directly)
  select_shifts   <- zngets.f/zsortc.f (sort so the "wanted" Ritz values
                      per `which` end up last; unwanted ones become
                      shifts, most-uncertain-first)
  apply_shifts    <- znapps.f (implicit restart -- see above for why QR
                      replaces the bulge chase)
  mpsiram         <- znaupd.f/znaup2.f (the outer driver: extend, check
                      convergence, adjust kev to avoid stagnation exactly
                      as znaup2 does, restart, repeat)

The core (``mpsiram``) is the *matrix-free, mode-1* subset of ARPACK
(OP=A, B=I; no reverse communication, no B-inner product) -- everything
dmrgpy's own MPS/ED objects need (``self.random_mps()``/``EDchain``,
``.dot()``, ``.normalize()``, ``.copy()``, ``+``/``-``/scalar ``*``) and
nothing more. Two more ARPACK modes build on it:

  ``mpsiram_shift_invert`` -- ARPACK mode 3, OP=inv(A-sigma*I), B=I,
  adapted to dmrgpy's only *approximate* matrix inverse
  (``self.applyinverse``, an iterative correction-vector solve, not an
  exact linear solve) -- see its own docstring for how that changes the
  convergence/selection machinery relative to ARPACK's own mode-3
  assumption of an exact inverse.

  ``mpsiram_generalized`` -- ARPACK mode 2, the generalized eigenproblem
  A*x=lambda*M*x (OP=inv(M)*A, B=M): the Krylov basis must be
  orthonormal in the M-weighted inner product <u,v>_M=<u|M|v> instead of
  the plain one, so it uses a separate ``arnoldi_extend_generalized``
  rather than ``arnoldi_extend`` (see that function's own docstring for
  why it's kept separate rather than adding a conditional B to
  ``arnoldi_extend`` itself). Reuses ``self.applyinverse`` too (the same
  approximate-inverse caveat as mode 3 applies, here with the trivial
  shift sigma=0), but -- unlike mode 3 -- OP's own Hessenberg matrix
  eigenvalues remain directly meaningful (no shift to untransform
  through), so convergence/selection stay on the standard ``mpsiram``
  pattern, just built with the M-inner product.
"""
import numpy as np

from .arnolditk import random_state
from . import arnolditk
from .krylov import krylov_matrix_representation
from .krylov import diagonalize as krylov_diagonalize
from .krylov import select_states as krylov_select_states


# Directions of the Gram matrix of a Rayleigh-Ritz basis that are kept,
# relative to its largest eigenvalue (nhlevels.GRAM_FLOOR's value)
GRAM_FLOOR = 1e-10


# Operands of one exact MPS sum. The exact sum places every operand in one
# block per site, (sum of bond dimensions)^2 numbers per site, so the sum
# of many states is done in groups, each truncated once, and the group
# sums are summed the same way.
EXACT_SUM_GROUP = 4


def _weighted_sum(self, wfs, coefs):
    """sum_k coefs[k]*wfs[k]. On "python" and on v3 outside a conserved
    sector: the session's exact sum (sum_mps_weighted(method="exact"),
    the direct sum truncated once), in groups of EXACT_SUM_GROUP, since
    the coefficients of a Ritz vector of non-orthogonal states cancel and
    the default sums floor at about 1e-8 of the inputs. The sketch, the
    default, is linear in their number and takes all of them at once. In a sector (v3
    refuses the exact sum there): the session's default sum. Elsewhere
    (ED vectors, which it sums exactly, v2 and julia_live): the generic
    pairwise +."""
    wfs = list(wfs)
    coefs = [complex(c) for c in coefs]
    session = getattr(self, "_session", None)
    if getattr(wfs[0], "cpp_handle", None) is not None and \
            hasattr(session, "sum_mps_weighted"):
        from ..mps import MPS
        if getattr(self, "conserved_sector", None):
            h = session.sum_mps_weighted([w.cpp_handle for w in wfs], coefs)
            return MPS(self, cpp_handle=h).copy()
        handles = [w.cpp_handle for w in wfs]
        group = EXACT_SUM_GROUP
        if getattr(self, "compress_method", None) != "deterministic":
            group = len(handles)
        while len(handles) > 1:
            out = []
            for k in range(0, len(handles), group):
                hs, cs = handles[k:k + group], coefs[k:k + group]
                out.append(session.sum_mps_weighted(hs, cs, method="exact"))
            handles, coefs = out, [1.0] * len(out)
        if coefs[0] != 1.0:
            handles = [session.sum_mps_weighted(handles, coefs, method="exact")]
        return MPS(self, cpp_handle=handles[0]).copy()
    out = coefs[0] * wfs[0]
    for w, c in zip(wfs[1:], coefs[1:]):
        out = out + c * w
    return out


def _overlaps(wfs, w):
    """The array of <v|w> for v in wfs. On "python" one environment is built
    for the whole list (pyitensor.mpsalgebra.overlap_matrix)."""
    chain = getattr(w, "MBO", None)
    if getattr(w, "cpp_handle", None) is not None and \
            getattr(chain, "itensor_version", None) == "python":
        from ..nhlevels import _gram
        return np.asarray(_gram(list(wfs), [w]))[:, 0].astype(complex)
    return np.array([v.dot(w) for v in wfs], dtype=complex)


def _combination(wfs, coefs):
    """sum_k coefs[k]*wfs[k] without the zero terms, in one sum on MPS"""
    terms = [(c, w) for c, w in zip(coefs, wfs) if c != 0]
    if not terms: return 0. * wfs[0]
    return _weighted_sum(getattr(wfs[0], "MBO", None),
                         [w for _, w in terms], [c for c, _ in terms])


def _ritz_order(which, theta, e=None):
    """Indices of the Ritz values theta, most wanted first: for
    which="SR" the smallest real part, with the imaginary part ascending
    among real parts tied inside NH-DMRG's Ritz tie window
    (nhlevels._tie_window, 1e-6 of the real spread of the Ritz values),
    since on MPS a tied level carries an error far above eigen_order's own
    1e-10 and its members would otherwise come back in an order set by
    noise; the distance to e for which="nearest"; ARPACK's `which`
    otherwise."""
    from .algebra import eigen_order, _level_tolerance
    if which == "SR":
        from ..nhlevels import _tie_window
        theta = np.asarray(theta)
        return eigen_order(theta, tol=max(_level_tolerance(theta),
                _tie_window(theta)))
    if which == "nearest":
        return np.argsort(np.abs(theta - e), kind="stable")
    return np.argsort(-_goodness(which, theta), kind="stable")


def rayleigh_ritz(self, H, wfs, which="SR", nkeep=None, M=None, e=None,
        constraint=None):
    """The eigenpairs of H in the span of the states wfs, for H*x =
    theta*x, or H*x = theta*M*x with M Hermitian positive definite: the
    small problem Q^dag H Q y = theta Q^dag M Q y (M = 1 when None), with
    both matrices measured, so wfs need not be orthonormal, and the
    directions of the Gram matrix below GRAM_FLOOR of its largest dropped.

    This is the step a search that deflates one state at a time is missing
    for a non-Hermitian H: its states are the Schur vectors, orthogonal to
    each other, and not the eigenvectors, which are not. Measured on two
    10-site chains, the second state of such a search had a residual of
    0.28 to 0.59 for an eigenvalue right to 3e-9, and 1e-8 after this step
    (docs/nh_eigensolver_plan.md).

    constraint: a Hermitian positive operator whose null space is the
    space wanted, as sum_k (Q_k - q_k)^2 for a conserved sector. Its
    matrix in the span is measured, and H is diagonalized only in the
    directions where it is below 1/2, so the returned vectors lie in that
    space up to what the span holds of it. An integer charge one unit off
    gives at least 1.

    Returns (es, vectors): the nkeep (default all) most wanted pairs in the
    order of _ritz_order(which, theta, e), each vector normalized and each
    energy its own Rayleigh quotient <x|H|x> (over <x|M|x> with M), not the
    Ritz value. Fewer than nkeep when the Gram matrix has lower rank."""
    wfs = list(wfs)
    nb = len(wfs)
    S = np.zeros((nb, nb), dtype=complex)
    for i in range(nb):
        for j in range(i, nb):
            S[i, j] = wfs[i].dot(wfs[j]) if M is None else wfs[i].aMb(M, wfs[j])
            S[j, i] = np.conjugate(S[i, j])
    A = np.array([[wfs[i].aMb(H, wfs[j]) for j in range(nb)]
            for i in range(nb)], dtype=complex)
    w, U = np.linalg.eigh(S)
    keep = w > GRAM_FLOOR * w.max()
    P = U[:, keep] / np.sqrt(w[keep])
    if constraint is not None:
        G = np.array([[wfs[i].aMb(constraint, wfs[j]) for j in range(nb)]
                for i in range(nb)], dtype=complex)
        G = P.conj().T @ G @ P
        g, V = np.linalg.eigh((G + G.conj().T) / 2)
        P = P @ V[:, g < 0.5]
        if P.shape[1] == 0: return np.array([]), []
    theta, Y = np.linalg.eig(P.conj().T @ A @ P)
    C = P @ Y
    order = _ritz_order(which, theta, e)
    if nkeep is not None: order = order[:nkeep]
    vectors, es = [], []
    for k in order:
        x = _weighted_sum(self, wfs, C[:, k])
        x = x * (1. / np.sqrt(abs(x.dot(x))))
        if M is None: es.append(x.aMb(H, x))
        else: es.append(x.aMb(H, x) / x.aMb(M, x))
        vectors.append(x)
    return np.array(es), vectors


def _proven_hermitian(H):
    """True only when the canonical form proves H Hermitian (the one-sided
    proof of MultiOperator.is_hermitian), so that a call never pays for the
    random-witness probe of the chain."""
    try: return bool(H.is_hermitian())
    except Exception: return False


def _goodness(which, ritz):
    """Score used to sort Ritz values so the *wanted* ones (per ARPACK's
    which={LM,SM,LR,SR,LI,SI} convention) end up at the end of the array
    -- see zngets.f/zsortc.f: after sorting ascending by this score, the
    last kev entries are wanted, the first np are unwanted (shift
    candidates)."""
    if which == "LM": return np.abs(ritz)
    if which == "SM": return -np.abs(ritz)
    if which == "LR": return ritz.real
    if which == "SR": return -ritz.real
    if which == "LI": return ritz.imag
    if which == "SI": return -ritz.imag
    raise ValueError("Unknown which='%s'" % which)


def arnoldi_extend(self, Op, V, H, resid, rnorm, k, npsteps,
        wfskip=None, verbose=0):
    """Port of znaitr: extend a length-k Arnoldi factorization
    (Op*V_k - V_k*H_k = resid*e_k^T, V_k^H*resid = 0, ||resid|| = rnorm)
    by npsteps more steps, using only Op(x) plus the generic wavefunction
    operations (dot/normalize/+/-/scalar*). Every new vector costs
    exactly one Op(x) call, same as arnolditk's own build_arnoldi_chain,
    so existing Op(x)-counting instrumentation (see
    examples/groundstate/arnoldi_benchmark) applies unmodified."""
    if wfskip is None: wfskip = []
    kplusp = k + npsteps
    Hnew = np.zeros((kplusp, kplusp), dtype=complex)
    if k > 0: Hnew[:k, :k] = H
    Vout = list(V)
    beta = rnorm
    for j in range(k, kplusp):
        if beta < 1e-12:
            # invariant subspace hit mid-extension: restart from a fresh
            # random vector orthogonal to the basis built so far (mirrors
            # znaitr's dgetv0-based restart, minus the give-up-after-3-
            # tries limit -- random_state() already loops until it finds
            # a usable vector)
            if verbose > 0: print("arnoldi_extend: invariant subspace, restarting")
            resid = random_state(self, orthogonal=Vout + wfskip)
            beta = 1.0
            hsub = 0.0 # znaitr's betaj = rzero: the new vector is not H*v_{j-1}
        else:
            hsub = beta
        vj = resid * (1. / beta)
        Vout.append(vj)
        w = Op(vj)
        if wfskip:
            for s in wfskip:
                w = w - s.dot(w) * s
        coeffs = _overlaps(Vout, w)
        r = _combination([w] + Vout, [1.] + list(-coeffs))
        if j > 0: Hnew[j, j - 1] = hsub
        Hnew[:j + 1, j] = coeffs
        wnorm = np.sqrt(abs(w.dot(w)))
        rnorm1 = np.sqrt(abs(r.dot(r)))
        if wnorm > 0 and rnorm1 <= 0.717 * wnorm:
            # iterative refinement (re-orthogonalization), up to 2 passes
            # -- znaitr's STEP5, same 0.717 acceptance ratio and 2-try
            # give-up policy
            converged = False
            for _try in range(2):
                if wfskip:
                    for s in wfskip:
                        r = r - s.dot(r) * s
                s = _overlaps(Vout, r)
                r = _combination([r] + Vout, [1.] + list(-s))
                Hnew[:j + 1, j] += s
                rnorm2 = np.sqrt(abs(r.dot(r)))
                prev = rnorm1
                rnorm1 = rnorm2
                if rnorm2 > 0.717 * prev:
                    converged = True
                    break
            if not converged:
                # r lies numerically in span(V): treat as invariant subspace
                r = r * 0.0
                rnorm1 = 0.0
        resid = r
        beta = rnorm1
    return Vout, Hnew, resid, beta


def _bdot(B, u, v):
    """<u|B|v>, the inner product of ARPACK mode 2"""
    return u.dot(B(v))


def _b_orthonormalize(B, wf, states):
    """wf without its components along states, which are orthonormal in
    <u|B|v>, and with <wf|B|wf> = 1; None when nothing of it is left. Twice,
    against the rounding of the first pass."""
    norm0 = np.sqrt(abs(_bdot(B, wf, wf)))
    if norm0 == 0.: return None
    for _ in range(2):
        for s in states: wf = wf - _bdot(B, s, wf) * s
    norm = np.sqrt(abs(_bdot(B, wf, wf)))
    if not norm > 1e-8 * norm0: return None
    return wf * (1. / norm)


def _random_state_generalized(self, B, states):
    """arnolditk.random_state(orthogonal=states) in the inner product
    <u|B|v>, for states orthonormal in it, with <wf|B|wf> = 1."""
    for _ in range(arnolditk.RANDOM_STATE_TRIES):
        wf = _b_orthonormalize(B, random_state(self), states)
        if wf is not None: return wf
    raise RuntimeError("the generalized Arnoldi search found no random "
        "direction outside the %d given states in %d tries, so they span "
        "the space the starts reach; ask for fewer states or a smaller "
        "Krylov space (ncv)" % (len(states), arnolditk.RANDOM_STATE_TRIES))


def arnoldi_extend_generalized(self, Op, B, V, H, resid, rnorm, k, npsteps,
        wfskip=None, verbose=0):
    """Generalized-inner-product counterpart of arnoldi_extend, for
    ARPACK mode 2 (A*x=lambda*M*x, M Hermitian positive definite,
    OP=inv(M)*A, B=M): the identical classical-Gram-Schmidt-with-
    iterative-refinement algorithm, but every inner product/norm uses
    <u,v>_B = <u|B|v> instead of the plain <u|v>, matching mode 2's
    B-orthogonal Krylov basis (V^H*B*V=I) rather than mode 1/3's plain
    orthogonal one (B=I). Kept as a separate function rather than adding
    an optional B to arnoldi_extend itself (mirroring how
    mpsiram_shift_invert is a separate function from mpsiram, not a
    branch inside it): the extra per-inner-product B-application this
    needs throughout would otherwise have to be threaded past every one
    of arnoldi_extend's .dot() calls behind a conditional, for no benefit
    to the already-tested, B=I-only mode-1/mode-3 callers. B is applied
    fresh wherever needed here (no incremental linear-combination
    caching of B images, unlike e.g. the Ritz-estimate bookkeeping
    elsewhere) -- simpler to verify correct at the cost of a few extra
    (cheap MPO-application-class, not full Op(x)-class) B-evaluations
    per Krylov step, acceptable for a mode with no established dmrgpy
    call site yet to optimize against.

    The states of wfskip must be orthonormal in <u|B|v>, as V is, or
    w - <s|B|w>*s is not a projection and leaves the found state s in the
    space (mpsiram_generalized makes them so)."""
    def bdot(u, v): return _bdot(B, u, v)
    if wfskip is None: wfskip = []
    kplusp = k + npsteps
    Hnew = np.zeros((kplusp, kplusp), dtype=complex)
    if k > 0: Hnew[:k, :k] = H
    Vout = list(V)
    beta = rnorm
    for j in range(k, kplusp):
        if beta < 1e-12:
            if verbose > 0:
                print("arnoldi_extend_generalized: invariant subspace, restarting")
            resid = _random_state_generalized(self, B, Vout + wfskip)
            beta = 1.0
            hsub = 0.0 # as in arnoldi_extend
        else:
            hsub = beta
        vj = resid * (1. / beta)
        Vout.append(vj)
        w = Op(vj)
        if wfskip:
            for s in wfskip:
                w = w - bdot(s, w) * s
        coeffs = np.array([bdot(Vout[i], w) for i in range(j + 1)], dtype=complex)
        r = w
        for i in range(j + 1): r = r - coeffs[i] * Vout[i]
        if j > 0: Hnew[j, j - 1] = hsub
        Hnew[:j + 1, j] = coeffs
        wnorm = np.sqrt(abs(bdot(w, w)))
        rnorm1 = np.sqrt(abs(bdot(r, r)))
        if wnorm > 0 and rnorm1 <= 0.717 * wnorm:
            # iterative refinement, same 0.717/2-try policy as arnoldi_extend
            converged = False
            for _try in range(2):
                if wfskip:
                    for s in wfskip:
                        r = r - bdot(s, r) * s
                s = np.array([bdot(Vout[i], r) for i in range(j + 1)], dtype=complex)
                for i in range(j + 1): r = r - s[i] * Vout[i]
                Hnew[:j + 1, j] += s
                rnorm2 = np.sqrt(abs(bdot(r, r)))
                prev = rnorm1
                rnorm1 = rnorm2
                if rnorm2 > 0.717 * prev:
                    converged = True
                    break
            if not converged:
                r = r * 0.0
                rnorm1 = 0.0
        resid = r
        beta = rnorm1
    return Vout, Hnew, resid, beta


def hessenberg_ritz(H, rnorm):
    """Port of zneigh: eigenvalues of the (small, dense) Hessenberg
    matrix H and their Ritz estimates (= rnorm * |last eigenvector
    component|, from the Arnoldi relation Op*V - V*H = resid*e_k^T).
    numpy.linalg.eig already returns eigenvectors normalized to unit
    Euclidean norm, exactly what zneigh's own post-processing does by
    hand after zlahqr+ztrevc -- nothing extra needed here."""
    ritz, Y = np.linalg.eig(H)
    bounds = rnorm * np.abs(Y[-1, :])
    return ritz, bounds, Y


def sort_ritz(which, ritz, bounds):
    """Sort (ritz,bounds) ascending by _goodness(which,ritz) -- the
    wanted entries (per `which`) end up last, per zngets.f/zsortc.f's
    convention (see _goodness's own docstring)."""
    order = np.argsort(_goodness(which, ritz))
    return ritz[order], bounds[order]


def select_shifts(ritz, bounds, np_apply):
    """Port of zngets.f: given an already which-sorted (ritz,bounds)
    pair (see sort_ritz), the first np_apply entries are the unwanted
    directions to use as implicit-restart shifts. Returns them reordered
    so the most-uncertain one (largest Ritz estimate) is applied first,
    limiting the forward instability of the shift sweep -- used
    identically by both mpsiram (which="LM"/"SM"/.../the caller's own
    criterion) and mpsiram_shift_invert (always which="LM" on OP's own
    Hessenberg matrix, see its docstring)."""
    shifts = ritz[:np_apply]
    shift_bounds = bounds[:np_apply]
    order = np.argsort(-np.abs(shift_bounds))
    return shifts[order]


def apply_shifts(V, H, resid, shifts, kev, B=None):
    """Port of znapps (see module docstring for why dense QR replaces the
    bulge chase): compress a length len(V) Arnoldi factorization down to
    length kev by applying the given shifts. B (optional): the ARPACK
    mode-2/generalized inner-product weight (B=None, the default, is
    mode 1/3's B=I) -- only affects the final residual norm, since the
    rest of this routine is pure dense linear algebra on the Hessenberg
    matrix plus linear combinations of V, agnostic to which inner
    product built them.

    Hc is put back to exact Hessenberg form after every shift, as the
    bulge chase of znapps keeps it. The QR factor of a Hessenberg matrix
    is then exactly upper Hessenberg, so after p shifts column i of Q is
    exactly zero below row i+p, and those terms are left out of V*Q:
    kev(kev-1)/2 of the (kev+1)*len(V) MPS sums of a restart. Without
    the re-zeroing the roundoff below the subdiagonal of Hc, divided by a
    small subdiagonal next to a converged Ritz pair, put entries up to
    2.6e-9 there (10-site PT chain, ED vectors)."""
    kplusp = H.shape[0]
    Hc = np.triu(H, -1).astype(complex)
    Q = np.eye(kplusp, dtype=complex)
    Ident = np.eye(kplusp, dtype=complex)
    for mu in shifts:
        Qi, _ = np.linalg.qr(Hc - mu * Ident)
        Hc = np.triu(Qi.conj().T @ Hc @ Qi, -1)
        Q = Q @ Qi
    p = len(shifts)
    Vnew = []
    for i in range(kev + 1):
        m = min(kplusp, i + p + 1)
        Vnew.append(_combination(V[:m], Q[:m, i]))
    betak = Hc[kev, kev - 1]
    sigmak = Q[kplusp - 1, kev - 1]
    resid_new = sigmak * resid
    if abs(betak) > 1e-13:
        resid_new = resid_new + betak * Vnew[kev]
    Hnew = Hc[:kev, :kev].copy()
    Bresid = resid_new if B is None else B(resid_new)
    rnorm_new = np.sqrt(abs(resid_new.dot(Bresid)))
    return Vnew[:kev], Hnew, resid_new, rnorm_new


def mpsiram(self, H, which="SR", nev=1, ncv=None, tol=1e-8, maxiter=200,
        verbose=0, wfskip=None):
    """Implicitly Restarted Arnoldi Method (port of znaupd/znaup2),
    matrix-free: finds the nev eigenpairs of H selected by `which`
    ({LM,SM,LR,SR,LI,SI}, ARPACK's own convention) using only Op(x)=H*x
    applications plus generic wavefunction algebra -- no auxiliary
    spectral-radius shift is needed the way arnolditk's mode="GS" uses
    one, since which="SR" already targets the smallest-real-part
    eigenvalues directly (exact shifts, not an ad hoc global one).

    Returns (es, wfs): es are <wf|H|wf> recomputed against the original
    (unshifted) H for accuracy/parity with arnolditk's own convention,
    wfs are normalized MPS/ED-state linear combinations of the final
    Krylov basis, ordered most-wanted-first.
    """
    if wfskip is None: wfskip = []
    if ncv is None: ncv = 2 * nev + 4
    ncv = max(ncv, nev + 2)
    M = self.toMPO(H, mode=arnolditk.arnoldimode)
    Op = lambda x: M * x

    eps23 = np.finfo(float).eps ** (2. / 3.)
    kev = nev
    resid = random_state(self, orthogonal=wfskip if wfskip else None)
    rnorm = 1.0
    V, Hm = [], np.zeros((0, 0), dtype=complex)
    V, Hm, resid, rnorm = arnoldi_extend(self, Op, V, Hm, resid, rnorm,
            0, kev, wfskip=wfskip, verbose=verbose)

    for it in range(maxiter):
        npcur = ncv - kev
        if npcur > 0:
            V, Hm, resid, rnorm = arnoldi_extend(self, Op, V, Hm, resid,
                    rnorm, kev, npcur, wfskip=wfskip, verbose=verbose)

        ritz, bounds, Y = hessenberg_ritz(Hm, rnorm)
        ritz, bounds = sort_ritz(which, ritz, bounds)

        np_apply = ncv - kev
        wanted_ritz = ritz[np_apply:]
        wanted_bounds = bounds[np_apply:]
        scale = np.maximum(eps23, np.abs(wanted_ritz))
        nconv = int(np.sum(wanted_bounds <= tol * scale))

        if verbose > 0:
            print("IRAM iter", it, "kev", kev, "nconv", nconv,
                    "ritz", np.round(wanted_ritz, 6))

        if nconv >= nev or np_apply == 0:
            break

        # stagnation-avoidance: temporarily grow kev, exactly as
        # znaup2's own heuristic (nev = nev + min(nconv,np/2)), so
        # repeatedly-shifted-away near-converged directions don't stall
        # the iteration
        if nconv > 0:
            bump = min(nconv, np_apply // 2)
            if bump > 0:
                kev = min(kev + bump, ncv - 2)

        np_apply = ncv - kev
        shifts = select_shifts(ritz, bounds, np_apply)
        V, Hm, resid, rnorm = apply_shifts(V, Hm, resid, shifts, kev)

    ritz, bounds, Y = hessenberg_ritz(Hm, rnorm)
    order = np.argsort(_goodness(which, ritz))
    ritz, Y = ritz[order], Y[:, order]
    nsel = min(nev, Hm.shape[0])
    Y_sel = Y[:, -nsel:]

    wfs = []
    for i in range(nsel):
        y = Y_sel[:, i]
        wfs.append(_combination(V, y).normalize())
    es = np.array([wf.aMb(H, wf) for wf in wfs])
    # most-wanted first (Y_sel's last column was the most wanted)
    return es[::-1], wfs[::-1]


def mpsiram_shift_invert(self, H, e=0.0, nev=1, ncv=None, delta=1e-3,
        maxn=20, maxiter=50, verbose=0, wfskip=None):
    """Shift-invert IRAM (ARPACK mode 3: OP=inv(A-sigma*I), B=I),
    adapted for dmrgpy's own ``self.applyinverse``, which is only an
    *approximate* inverse (an iterative correction-vector solve, not an
    exact linear solve) -- the same accommodation arnolditk's own
    mode="ShiftInv" (``op_is_affine=False``) path makes. Finds the nev
    eigenvalues of H closest to the target `e`.

    ARPACK's own mode 3 assumes OP's eigenvalues theta are *exactly*
    1/(lambda-sigma), so it can cheaply select/report Ritz pairs from
    OP's own (free) Hessenberg matrix and untransform at the end. That
    assumption breaks once OP is only approximate, so -- exactly like
    arnolditk -- the reported eigenpairs are instead recomputed every
    outer iteration from H's own exact (still cheap, O(ncv^2))
    representation on the Krylov basis OP builds
    (``krylov_matrix_representation``/``diagonalize``/``select_states``,
    reused directly from ``krylov.py`` rather than re-derived, since that
    machinery -- including its Ritz-value conjugation convention for
    non-Hermitian H -- is already exercised by arnolditk's own ShiftInv
    path). Only the *restart direction* (which unwanted Krylov
    directions IRAM's implicit shifts filter away) uses OP's own cheap
    Hessenberg matrix with which="LM": largest |OP-eigenvalue|
    corresponds to the H-eigenvalue closest to `e`, exactly the
    criterion a shift-invert operator is built to sharpen -- that part
    of the algorithm only cares about OP's own Krylov factorization,
    regardless of what physical operator OP approximates.

    Convergence is certified with a genuine residual
    ``||H*wf - theta*wf||`` against the *original* H directly (one extra
    H-application per candidate per outer iteration -- cheap next to the
    several correction-vector solves, each itself an iterative multi-step
    matvec loop, already spent building/extending the Krylov chain this
    iteration), not the cheaper ``rnorm*|last Krylov component|`` proxy
    ``mpsiram`` uses for its own (non-shift-invert, Op-is-exact)
    Hessenberg residual. That proxy measures how well *Op's* Krylov
    chain has converged, not whether a candidate is a genuine H
    eigenvector -- confirmed directly to matter here: OP's chain can
    report a vanishing residual (e.g. after ``arnoldi_extend`` gives up
    re-orthogonalizing and hard-zeros its own residual, or once the
    Krylov basis V has numerically drifted from orthonormality after
    several restarts) for a candidate that is nowhere near an actual
    eigenvector of H, which silently corrupted ~20% of trials in testing
    (e.g. a 4-site non-Hermitian degeneracy count landing on 1 instead of
    the true 2) before this genuine-residual check was added. Also
    guards against a reconstruction with collapsed (numerically zero)
    norm directly (rather than letting the ``wf.normalize()`` inside
    ``krylov.unitary_transformation`` return ``None`` and crash on the
    next ``.copy()``): treated as unconverged during the loop, and raised
    as a clear error if it persists at the very end.
    """
    if wfskip is None: wfskip = []
    else: wfskip = list(wfskip)
    if ncv is None: ncv = 2 * nev + 4
    ncv = max(ncv, nev + 2)
    Mi = H - e
    Op = lambda x: self.applyinverse(Mi, x, delta=delta, maxn=maxn)
    MH = self.toMPO(H, mode=arnolditk.arnoldimode)

    def fe_target(es):
        es = np.abs(es - e)
        return np.where(es == np.min(es))[0][0]

    def candidates(V):
        Htrue = krylov_matrix_representation(H, V)
        ritz_true, vs_true = krylov_diagonalize(Htrue)
        nsel = min(nev, len(V))
        estore, vstore = krylov_select_states(ritz_true, vs_true.T,
                fe_target, ne=nsel)
        wfs, errs = [], []
        for theta, y in zip(estore, vstore):
            wf = np.conjugate(y[0]) * V[0]
            for i in range(1, len(V)):
                wf = wf + np.conjugate(y[i]) * V[i]
            nrm = np.sqrt(abs(wf.dot(wf)))
            if nrm < 1e-8: # collapsed reconstruction: certainly not converged
                wfs.append(None)
                errs.append(np.inf)
                continue
            wf = wf * (1. / nrm)
            r = MH * wf - theta * wf
            errs.append(np.sqrt(abs(r.dot(r))))
            wfs.append(wf)
        return np.array(estore), wfs, np.array(errs)

    kev = nev
    resid = random_state(self, orthogonal=wfskip if wfskip else None)
    rnorm = 1.0
    V, Hm = [], np.zeros((0, 0), dtype=complex)
    V, Hm, resid, rnorm = arnoldi_extend(self, Op, V, Hm, resid, rnorm,
            0, kev, wfskip=wfskip, verbose=verbose)

    estore = wfs_cand = errs = None
    for it in range(maxiter):
        npcur = ncv - kev
        if npcur > 0:
            V, Hm, resid, rnorm = arnoldi_extend(self, Op, V, Hm, resid,
                    rnorm, kev, npcur, wfskip=wfskip, verbose=verbose)

        estore, wfs_cand, errs = candidates(V)
        nconv = int(np.sum(errs <= delta))

        if verbose > 0:
            print("ShiftInv IRAM iter", it, "kev", kev, "nconv", nconv,
                    "ritz", np.round(estore, 6), "error", np.round(errs, 6))

        np_apply = ncv - kev
        if nconv >= nev or np_apply == 0:
            break

        # stagnation-avoidance: temporarily grow kev, mirroring mpsiram's
        # own heuristic, since the same repeatedly-shifted-away
        # near-converged directions can stall this loop too
        if nconv > 0:
            bump = min(nconv, np_apply // 2)
            if bump > 0:
                kev = min(kev + bump, ncv - 2)
        np_apply = ncv - kev

        ritz_op, bounds_op, _ = hessenberg_ritz(Hm, rnorm)
        ritz_op, bounds_op = sort_ritz("LM", ritz_op, bounds_op)
        shifts = select_shifts(ritz_op, bounds_op, np_apply)

        V, Hm, resid, rnorm = apply_shifts(V, Hm, resid, shifts, kev)
        estore = wfs_cand = errs = None # V changed: last candidates() is stale

    if estore is None: # loop ran out of maxiter right after a restart
        estore, wfs_cand, errs = candidates(V)
    if any(wf is None for wf in wfs_cand):
        raise RuntimeError(
            "mpsiram_shift_invert: a requested eigenvector reconstruction "
            "collapsed to numerically zero norm (the Krylov basis lost "
            "orthonormality after too many restarts) -- retry with a "
            "larger ncv, fewer nev, or a tighter maxn/delta for the "
            "correction-vector solve")
    return estore, wfs_cand


def shift_invert_excited_states(self, H, e=0.0, nwf=1, wfskip=None, **kwargs):
    """Find nwf eigenvalues closest to `e`, one at a time, each deflated
    against the previously found ones via wfskip -- generally more
    reliable than a single simultaneous multi-target search (nev=nwf in
    one mpsiram_shift_invert call), exactly like excited_states' own
    recursive=True default for the non-shift-invert search (see its
    docstring): a shared Krylov subspace across several targets can fail
    to resolve near-degenerate clusters.

    Caveat specific to deflation for non-Hermitian H: the wfskip
    mechanism removes a candidate's overlap with already-found states
    using the plain Hermitian inner product (``.dot()``), the same
    mechanism arnolditk's own wfskip uses. That is only a rigorous
    orthogonal projection when the eigenvectors involved are mutually
    orthogonal -- true for a Hermitian H, *not* guaranteed for a
    non-Hermitian one, whose right eigenvectors for distinct eigenvalues
    need not be orthogonal under the standard inner product (only
    biorthogonal with the *left* eigenvectors are, which this deflation
    does not use). Confirmed directly: for an exact complex-conjugate
    degenerate ground-state pair, |<v1|v2>| ~= 0.40, and recursive
    deflation still would not reliably resolve the exact partner of an
    already-found member (it reliably lands on *some* other genuine
    eigenvalue, just not necessarily that specific one) -- a structural
    limitation of this (and arnolditk's) deflation approach for
    non-orthogonal clusters, not something one-at-a-time search alone
    fixes. Genuinely reliable resolution of such pairs would need
    biorthogonal deflation (using left eigenvectors too, as NH-DMRG
    does) -- out of scope here.

    For nwf > 1 and an H the canonical form does not prove Hermitian, H
    is then diagonalized in the span of the nwf states (rayleigh_ritz),
    ordered by the distance to e: the deflated states are Schur vectors,
    not eigenvectors, and this turns them into eigenvectors of H in their
    span."""
    if wfskip is None: wfskip = []
    else: wfskip = list(wfskip)
    eout, wfout = [], []
    for i in range(nwf):
        es, wfs = mpsiram_shift_invert(self, H, e=e, nev=1, wfskip=wfskip,
                **kwargs)
        eout.append(es[0])
        wfout.append(wfs[0])
        wfskip.append(wfs[0])
    if nwf > 1 and not _proven_hermitian(H):
        return rayleigh_ritz(self, H, wfout, which="nearest", e=e)
    return np.array(eout), wfout


def mpsiram_generalized(self, A, M, which="SR", nev=1, ncv=None, tol=1e-8,
        maxiter=200, delta=1e-3, maxn=20, verbose=0, wfskip=None):
    """Generalized-eigenvalue IRAM (ARPACK mode 2: A*x = lambda*M*x, M
    Hermitian positive definite, OP=inv(M)*A, B=M), finding the nev
    eigenpairs selected by `which` ({LM,SM,LR,SR,LI,SI}, same convention
    as mpsiram).

    OP(x) applies A, then the approximate inv(M) via
    self.applyinverse(M, A*x, delta, maxn) -- the identical iterative
    correction-vector solve mpsiram_shift_invert already uses for
    inv(A-sigma*M), here with the trivial shift sigma=0 (dmrgpy has no
    exact MPO inverse, same caveat as mode 3). Unlike mode 1/3 (B=I),
    the Krylov basis here must be orthonormal in the M-weighted inner
    product <u,v>_M = <u|M|v>, not the plain Hermitian one -- see
    arnoldi_extend_generalized. Because OP is only approximate, its own
    Hessenberg matrix's eigenvalues are still directly meaningful here
    (unlike mode 3): mode 2 has no shift to untransform through, OP's
    eigenvalues approximate A's own generalized eigenvalues directly
    (OP=inv(M)*A, so an exact OP would have exactly A's eigenvalues), so
    the standard mpsiram-style convergence/selection (on OP's own
    Hessenberg matrix) is used, just built with the M-inner product.

    Returns (es, wfs): es are the generalized Rayleigh quotient
    <wf|A|wf>/<wf|M|wf> -- invariant under wf's overall scale, so this
    is correct regardless of which normalization convention wfs
    themselves carry. wfs are plain-normalized (<wf|wf>=1, the same
    convention every other wavefunction in this codebase uses, *not*
    M-normalized), MPS/ED-state linear combinations of the final Krylov
    basis, ordered most-wanted-first.

    wfskip: states to deflate against, of any norm. They are made
    orthonormal in <u|M|v> here, and the start is made orthogonal to them
    in it: a found state normalized to <s|s> = 1 kept the eigenvalue
    lambda*(1-<s|M|s>) in the deflated operator, and the search returned it
    again whenever that was the most wanted one, as for M -> 0.01*M or
    A -> A + 10*M.
    """
    if ncv is None: ncv = 2 * nev + 4
    ncv = max(ncv, nev + 2)
    MA = self.toMPO(A, mode=arnolditk.arnoldimode)
    MM = self.toMPO(M, mode=arnolditk.arnoldimode)
    Op = lambda x: self.applyinverse(M, MA * x, delta=delta, maxn=maxn)
    B = lambda x: MM * x

    eps23 = np.finfo(float).eps ** (2. / 3.)
    kev = nev
    skip = []
    for s in (wfskip or []):
        s = _b_orthonormalize(B, s, skip)
        if s is not None: skip.append(s)
    wfskip = skip
    resid = _random_state_generalized(self, B, wfskip)
    rnorm = 1.0 # its M-norm
    V, Hm = [], np.zeros((0, 0), dtype=complex)
    V, Hm, resid, rnorm = arnoldi_extend_generalized(self, Op, B, V, Hm,
            resid, rnorm, 0, kev, wfskip=wfskip, verbose=verbose)

    for it in range(maxiter):
        npcur = ncv - kev
        if npcur > 0:
            V, Hm, resid, rnorm = arnoldi_extend_generalized(self, Op, B,
                    V, Hm, resid, rnorm, kev, npcur, wfskip=wfskip,
                    verbose=verbose)

        ritz, bounds, Y = hessenberg_ritz(Hm, rnorm)
        ritz, bounds = sort_ritz(which, ritz, bounds)

        np_apply = ncv - kev
        wanted_ritz = ritz[np_apply:]
        wanted_bounds = bounds[np_apply:]
        scale = np.maximum(eps23, np.abs(wanted_ritz))
        nconv = int(np.sum(wanted_bounds <= tol * scale))

        if verbose > 0:
            print("Generalized IRAM iter", it, "kev", kev, "nconv", nconv,
                    "ritz", np.round(wanted_ritz, 6))

        if nconv >= nev or np_apply == 0:
            break

        if nconv > 0:
            bump = min(nconv, np_apply // 2)
            if bump > 0:
                kev = min(kev + bump, ncv - 2)

        np_apply = ncv - kev
        shifts = select_shifts(ritz, bounds, np_apply)
        V, Hm, resid, rnorm = apply_shifts(V, Hm, resid, shifts, kev, B=B)

    ritz, bounds, Y = hessenberg_ritz(Hm, rnorm)
    order = np.argsort(_goodness(which, ritz))
    ritz, Y = ritz[order], Y[:, order]
    nsel = min(nev, Hm.shape[0])
    Y_sel = Y[:, -nsel:]

    wfs = []
    for i in range(nsel):
        y = Y_sel[:, i]
        wf = y[0] * V[0]
        for j in range(1, len(V)):
            wf = wf + y[j] * V[j]
        wfs.append(wf.normalize())
    es = np.array([wf.aMb(A, wf) / wf.aMb(M, wf) for wf in wfs])
    return es[::-1], wfs[::-1]


def generalized_excited_states(self, A, M, nwf=1, which="SR", recursive=True,
        wfskip=None, **kwargs):
    """Find nwf generalized eigenpairs (A*x=lambda*M*x), either
    recursively -- one at a time, each deflated against the previously
    found ones via wfskip -- or as a single simultaneous block IRAM
    search (nev=nwf in one mpsiram_generalized call). Mirrors
    excited_states' own recursive toggle; see its docstring and
    shift_invert_excited_states' docstring for the same caveat about
    .dot()-based deflation not being rigorous for non-Hermitian A.

    For nwf > 1 and an A the canonical form does not prove Hermitian, A is
    then diagonalized in the span of the nwf states with the measured M
    (rayleigh_ritz, A y = theta M y), as excited_states does with M = 1."""
    if wfskip is None: wfskip = []
    else: wfskip = list(wfskip)
    if nwf == 1:
        return mpsiram_generalized(self, A, M, which=which, nev=1,
                wfskip=wfskip, **kwargs)
    if not recursive:
        eout, wfout = mpsiram_generalized(self, A, M, which=which, nev=nwf,
                wfskip=wfskip, **kwargs)
    else:
        eout, wfout = [], []
        for i in range(nwf):
            es, wfs = mpsiram_generalized(self, A, M, which=which, nev=1,
                    wfskip=wfskip, **kwargs)
            eout.append(es[0])
            wfout.append(wfs[0])
            wfskip.append(wfs[0])
        eout = np.array(eout)
    if not _proven_hermitian(A):
        return rayleigh_ritz(self, A, wfout, which=which, M=M)
    return eout, wfout


def excited_states(self, H, nwf=1, which="SR", recursive=True,
        wfskip=None, nkeep=None, rayleigh_ritz_step=None, constraint=None,
        **kwargs):
    """Find nwf eigenpairs of H, either recursively -- one at a time,
    each deflated against the previously found ones via wfskip -- or as
    a single simultaneous block IRAM search (nev=nwf in one call).

    For nwf > 1, H is then diagonalized in the span of the nwf states
    (rayleigh_ritz) and the nkeep (default nwf) most wanted pairs are
    returned. For a non-Hermitian H the recursive search alone returns
    Schur vectors, not eigenvectors (see rayleigh_ritz), and one search
    for nwf states leaves the last ones less converged than the first.
    rayleigh_ritz_step=None takes the step unless the canonical form
    proves H Hermitian, where it changes nothing beyond rounding for
    converged searches; True and False force it. constraint is passed to
    rayleigh_ritz (the charges of a conserved sector)."""
    if wfskip is None: wfskip = []
    else: wfskip = list(wfskip)
    if nwf == 1:
        return mpsiram(self, H, which=which, nev=1, wfskip=wfskip, **kwargs)
    if not recursive:
        eout, wfout = mpsiram(self, H, which=which, nev=nwf, wfskip=wfskip,
                **kwargs)
    else:
        eout, wfout = [], []
        for i in range(nwf):
            es, wfs = mpsiram(self, H, which=which, nev=1, wfskip=wfskip,
                    **kwargs)
            eout.append(es[0])
            wfout.append(wfs[0])
            wfskip.append(wfs[0])
        eout = np.array(eout)
    if rayleigh_ritz_step is None:
        rayleigh_ritz_step = not _proven_hermitian(H)
    if rayleigh_ritz_step:
        return rayleigh_ritz(self, H, wfout, which=which, nkeep=nkeep,
                constraint=constraint)
    if nkeep is not None: return eout[:nkeep], wfout[:nkeep]
    return eout, wfout


def lowest_energy_non_hermitian(self, H, n=1, **kwargs):
    """Smallest-real-part eigenpairs of a (possibly non-Hermitian) H via
    IRAM -- drop-in comparison point for
    arnolditk.lowest_energy_non_hermitian (mode="GS")."""
    return mpsiram(self, H, which="SR", nev=n, **kwargs)


def lowest_energy(self, H, n=1, **kwargs):
    """Ground state(s) of a Hermitian H via IRAM -- for a Hermitian H the
    smallest-real-part eigenvalue is the ground state, same convention as
    arnolditk.lowest_energy."""
    return mpsiram(self, H, which="SR", nev=n, **kwargs)
