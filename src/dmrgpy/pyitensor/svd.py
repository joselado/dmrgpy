"""svd(): the one tensor-factorization primitive the rest of this engine is
built on -- every truncation in the library (MPS canonicalization, sum(),
applyMPO(), nmultMPO(), the DMRG/TDVP local update) is "reshape into a
matrix across some index partition, SVD, keep the largest singular values
up to Cutoff/MaxDim, reshape back". mpscpp3/chain_session.h only calls it
directly once (bond_entropy()); every other MPS/MPO-level truncation goes
through this same function via mps.py/mpo.py in a later phase.
"""

import numpy as np

from . import backend as bk
from .index import Index
from .tensor import ITensor, _find


class Spectrum:
    """The truncated singular-value spectrum of one svd() call. `probs` are
    the kept singular values squared and normalized against the *original*
    (pre-truncation) total, so sum(probs) + truncerr == 1 -- mirrors
    ITensor's Spectrum::eigs()/truncerr(), which bond_entropy() uses
    directly to compute the von Neumann entropy of a bond."""

    def __init__(self, singular_values, probs, truncerr):
        self.singular_values = singular_values
        self._probs = probs
        self.truncerr = truncerr

    def eigs(self):
        return self._probs


def _truncate(s, cutoff, maxdim, mindim):
    """s: singular values, sorted descending. Returns (keep, discarded_weight)
    -- how many of the largest to keep, and the normalized weight (sum of
    p_i over the dropped tail) that was discarded. Mirrors ITensor's own
    truncation rule: drop the smallest singular values first, stopping as
    soon as either mindim is reached, or dropping the next one would exceed
    `cutoff` of discarded weight -- except maxdim is a hard cap that's
    enforced regardless of cutoff.

    Vectorized: the cutoff floor is equivalent to keeping the smallest
    prefix of the ascending cumulative tail sum that stays <= cutoff (ties
    broken like the old one-at-a-time loop, which drops p[keep-1] only when
    the running total including it does *not* exceed cutoff), then clamped
    to [mindim, maxdim or n]."""
    n = len(s)
    p = s.astype(float) ** 2
    total = p.sum()
    if total <= 0:
        return max(1, mindim), 0.0
    p = p / total
    hi = min(maxdim, n) if maxdim is not None else n  # max keep allowed (maxdim cap)
    j_upper = max(0, n - mindim)  # can never drop past mindim, even to satisfy maxdim
    j_forced = min(max(0, n - hi), j_upper)  # maxdim-mandated drops, still capped by mindim
    if j_upper <= j_forced:
        j = j_forced
    else:
        # tail[k] = sum of the k smallest values beyond the forced drops
        # (p is descending, so the smallest are its last entries);
        # monotonically increasing in k, so the largest cutoff-satisfying
        # k is a simple prefix scan.
        p_asc = p[::-1]
        forced = float(p_asc[:j_forced].sum())
        tail = forced + np.concatenate(([0.0], np.cumsum(p_asc[j_forced:j_upper])))
        window = tail <= cutoff
        j = j_forced + (int(np.nonzero(window)[0].max()) if window.any() else 0)
    keep = n - j
    return keep, float(p[keep:].sum())


def eigh_truncate(rho, cutoff, maxdim, mindim=1):
    """Truncated eigendecomposition of a Hermitian matrix rho (typically a
    reduced/companion density matrix): diagonalize, sort eigenvalues
    descending, treat their (clipped, non-negative) square roots as an
    SVD-like singular-value spectrum, and keep the largest via _truncate()'s
    usual Cutoff/MaxDim/mindim rule. Returns (Uk, keep): Uk is rho's
    eigenvectors for the kept eigenvalues as columns (descending order),
    keep is how many were kept. Factored out because pyitensor/gse.py's
    Krylov-subspace basis enrichment and pyitensor/nhdmrg.py's fidelity
    truncation both reduce to exactly this step, once each has built its
    own (differently constructed) rho."""
    values, evecs, order = eigh_descending(rho)
    svals = np.sqrt(np.clip(values, 0.0, None))
    keep, _discarded = _truncate(svals, cutoff, maxdim, mindim)
    # only the kept columns are gathered, not the whole D x D matrix
    return evecs[:, order[:keep]], keep


def eigh_descending(rho):
    """Eigendecomposition of a Hermitian matrix rho, for a caller that
    applies its own truncation rule (gse.py). Returns (values, evecs,
    order): values are the eigenvalues on the host in descending order,
    and evecs[:, order[k]] is the eigenvector of values[k]. The columns
    are not gathered here, so a caller gathers only those it keeps."""
    if bk.is_device():
        evals, evecs = bk.xp().linalg.eigh(rho)
    else:
        # The same LAPACK divide and conquer (syevd/heevd) as numpy's
        # eigh, the same lower triangle, and the same vectors on the
        # matrices of the density-matrix apply and sum, with less wrapper
        # work around it: 4.1 ms against 3.5 ms at D=256 on d22.
        evals, evecs = _scipy_linalg().eigh(rho, driver="evd", check_finite=False)
    values = bk.to_host(evals)          # O(chi): the spectrum goes to the host
    order = np.argsort(values)[::-1]
    return values[order], evecs, order


def _scipy_linalg():
    import scipy.linalg
    return scipy.linalg


# Smallest kept singular value, relative to the largest, that the
# Gram-matrix route below is still trusted for. It diagonalizes M M^dag (or
# M^dag M) instead of factorizing M, so a singular value comes back as the
# square root of an eigenvalue known only to ~eps*s_max**2 absolute, with a
# relative error ~eps*(s_max/s)**2/2, and its singular vector is off by an
# angle of the same order. At 1e-7 that angle reaches 1e-2 for the smallest
# kept vectors, and the 1e-12 Cutoff keeps s/s_max down to ~1e-6. A unitary
# sweep does not notice; a dissipative TDVP step does, since its backward
# bond step amplifies the error by exp(tau R): the stiff seeded
# Bose-Hubbard Lindbladian (tests/test_lindblad.py) came out 8.6e-3 off ED
# in the occupations at 1e-7 and 5.4e-5 at 1e-5, against 2.6e-5 with the
# full SVD. At 1e-5 the angle is below ~1e-6. The price, measured on one
# core: a 30-site Heisenberg ground state at maxm=50 1.34 s -> 1.53 s, a KPM
# correlator at kpmmaxm=50 55.4 s -> 59.3 s, since more bonds now take the
# exact SVD.
_GRAM_MIN_RELATIVE_SV = 1e-5

# Below this size the O(min(m,n)^3) eigendecomposition doesn't dominate
# anything and the extra matmuls aren't worth their own call overhead.
_GRAM_MIN_DIM = 16


def thin_svd(mat):
    """xp.linalg.svd(mat, full_matrices=False), with LAPACK's QR-iteration
    driver gesvd when the divide-and-conquer driver gesdd that numpy calls
    does not converge on a finite matrix. gesdd is known to fail this way
    on some finite matrices: the MPS sum of the residual H x - e x of the
    Phase 5 runs of docs/nh_eigensolver_plan.md raised "SVD did not
    converge" in 16 runs (14 and 16 sites, maxm 30 and 64, MKL on Triton),
    after 6 minutes to 3 hours of a run, on finite matrices on which gesvd
    converges. A matrix with NaN or inf
    entries still raises, naming them. On a device there is no second
    driver, and a device SVD returns NaN instead of raising, so the check
    of the singular values in _svd_truncated is what catches it there."""
    try:
        return bk.xp().linalg.svd(mat, full_matrices=False)
    except np.linalg.LinAlgError:
        if bk.is_device():
            raise
        if not np.all(np.isfinite(mat)):
            raise np.linalg.LinAlgError("SVD of a %dx%d matrix with NaN or "
                                        "inf entries" % mat.shape)
        import scipy.linalg
        return scipy.linalg.svd(mat, full_matrices=False,
                                lapack_driver="gesvd")


def _gram_spectrum_impl(mat, left):
    """The Gram route's data-touching half: form the smaller of M M^dag /
    M^dag M, diagonalize it, and turn its (descending) eigenvalues into
    singular values. Five eager dispatches -- matmul, eigh, two reversals,
    sqrt-of-clip -- fused into one kernel under `backend.jit`, which
    matters because every truncation in the engine goes through here.
    `left` is static: it selects which of the two Gram matrices to build,
    a branch XLA must resolve at trace time rather than per call."""
    _xp = bk.xp()
    gram = mat @ mat.conj().T if left else mat.conj().T @ mat
    evals, evecs = _xp.linalg.eigh(gram)
    evals = evals[::-1]
    evecs = evecs[:, ::-1]
    return _xp.sqrt(_xp.clip(evals, 0.0, None)), evecs


_gram_spectrum = bk.jit(_gram_spectrum_impl, static_argnums=(1,))


def _svd_truncated(mat, cutoff, maxdim, mindim, gram=True):
    """(U_keep, S_all, S_all_on_host, Vh_keep, keep, discarded) for `mat`,
    i.e. a thin SVD already truncated by _truncate()'s Cutoff/MaxDim/mindim
    rule.

    The host copy of the spectrum is handed back rather than left to the
    caller to fetch again: bringing it home is a synchronization, and on a
    device a synchronization costs far more than the O(chi) it moves --
    it drains JAX's asynchronous dispatch queue, which is the thing hiding
    the per-call floor. svd() below needs exactly the same numbers this
    function already has, and used to call bk.to_host(S) a second time to
    get them.

    Prefers a Gram-matrix route -- eigendecompose the smaller of M M^dag /
    M^dag M, take singular values as square roots of its eigenvalues, and
    recover the *kept* factor on the other side by one matmul -- over
    np.linalg.svd of M itself. Same idea ITensor's own
    densityMatrixApplyMPOImpl uses (diagPosSemiDef of a companion density
    matrix rather than an SVD of the MPO-applied tensor), and for exactly
    the same reason: every MPS-algebra truncation here factorizes a
    strongly rectangular matrix -- MPS bond dim d times physical dim on one
    side, MPS bond dim times MPO bond dim on the other -- and only ever
    keeps at most maxdim of the resulting vectors. Measured on the shapes
    the KPM Chebyshev recursion actually produces at L=30, kpmmaxm=50:
    1.3-2.4x faster than np.linalg.svd (100x250: 7.7 -> 3.2 ms; 200x100:
    5.8 -> 2.8 ms), reconstructing the kept part to ~3e-14.

    Falls back to the exact SVD whenever the smallest *kept* singular value
    is too small for the squared spectrum to resolve (see
    _GRAM_MIN_RELATIVE_SV) -- so this is a speedup, never a silent
    accuracy trade.

    gram=False takes the thin SVD at once. The local split of a DMRG
    ground-state sweep asks for it (dmrg.py's _apply_local_update): there
    the smallest kept singular value is below _GRAM_MIN_RELATIVE_SV of the
    largest on most bonds (591 of 780 splits at 40 sites), so the Gram
    attempt was thrown away and the exact SVD followed anyway."""
    m, n = mat.shape
    use_gram = gram
    gram = None
    if use_gram and min(m, n) >= _GRAM_MIN_DIM:
        left = m <= n
        try:
            gram = _gram_spectrum(mat, left)
        except np.linalg.LinAlgError:
            pass # the eigh of the Gram matrix did not converge: exact SVD below
    if gram is not None:
        S, evecs = gram
        # The truncation rule is a cumulative sum plus data-dependent
        # branching over O(chi) numbers -- worthless on a device, and a
        # device array cannot be compared with a Python float. So the
        # singular values (and only they) come back to the host; the
        # eigenvectors, which are O(chi^2), never move.
        S_host = bk.to_host(S) if bk.is_device() else S
        keep, discarded = _truncate(S_host, cutoff, maxdim if maxdim else None,
                                    max(1, mindim))
        if np.isfinite(S_host).all() and S_host[0] > 0.0 and \
                S_host[keep - 1] >= _GRAM_MIN_RELATIVE_SV * S_host[0]:
            # The eigenvectors W are orthonormal to eps, but the factor on
            # the other side, recovered as W^dag M / s, is orthonormal only
            # to ~eps*(s_max/s)**2: at s/s_max = 1e-6 its columns overlap by
            # ~1e-4, 1 - A A^dag is then no projector, and a sweep built on
            # it (CBE's projected two-site space) raised the energy from
            # sweep to sweep. So the kept block W^dag M (keep x n, or M W)
            # is factorized once more by a thin SVD, which leaves both sides
            # orthonormal to eps and the product equal to the projection of
            # M on span(W). Cost O(keep^2 max(m,n)), below the full SVD
            # whenever keep < min(m,n).
            _xp = bk.xp()
            W = evecs[:, :keep]
            if left:
                U2, S2, Vh = thin_svd(W.conj().T @ mat)
                U = W @ U2
            else:
                U, S2, Vh2 = thin_svd(mat @ W)
                Vh = Vh2 @ W.conj().T
            # S_host keeps the Gram values: they enter only weights s**2,
            # where their error is ~eps*s_max**2 absolute, and refetching
            # S2 would cost a device synchronization.
            S = _xp.concatenate([S2.astype(S.dtype), S[keep:]])
            return U, S, S_host, Vh, keep, discarded

    U, S, Vh = thin_svd(mat)
    S_host = bk.to_host(S) if bk.is_device() else S
    if not np.isfinite(S_host).all():
        # numpy returns inf singular values without raising for some inf
        # entries, and a device SVD returns NaN for a NaN entry
        raise np.linalg.LinAlgError("SVD of a %dx%d matrix gave NaN or inf "
                                    "singular values" % (m, n))
    keep, discarded = _truncate(S_host, cutoff, maxdim if maxdim else None,
                                max(1, mindim))
    return U[:, :keep], S, S_host, Vh[:keep, :], keep, discarded


def svd(T, left_inds, cutoff=0.0, maxdim=None, mindim=1, tags="Link",
        gram=True):
    """Split ITensor T into U * S * V (contracting U*S*V reconstructs T up
    to the requested truncation), grouping `left_inds` onto U and every
    other index of T onto V. Returns (U, S, V, spectrum) -- mirrors
    ITensor's own svd(T,U,S,V) (there an in/out-param triple plus a
    returned Spectrum; here a 4-tuple since Python has no out-params).

    U and V each get their own freshly minted bond index (both dimension
    `keep`, both tagged `tags`) rather than sharing one -- so U's columns
    and V's rows are each independently orthonormal, and callers can absorb
    S into either side (`U*S` for a right-canonical partner, `S*V` for a
    left-canonical one) depending on which way an MPS sweep is moving,
    exactly as ITensor's own three-tensor split allows.

    gram=False skips the Gram-matrix route of _svd_truncated and takes the
    thin SVD directly; every caller but the DMRG local split keeps it.
    """
    left_inds = list(left_inds)
    for ind in left_inds:
        if not T.hasindex(ind):
            raise ValueError("svd: {} is not an index of {}".format(ind, T))
    right_inds = [ind for ind in T.inds if _find(left_inds, ind) is None]

    order = left_inds + right_inds
    arr = T.transpose_to(order)
    ldim = int(np.prod([ind.dim for ind in left_inds], dtype=int)) if left_inds else 1
    rdim = int(np.prod([ind.dim for ind in right_inds], dtype=int)) if right_inds else 1
    mat = arr.reshape(ldim, rdim)

    U, S, S_host, Vh, keep, discarded = _svd_truncated(mat, cutoff, maxdim,
                                                       mindim, gram)

    keep_true = keep          # before any padding: what was actually kept
    pad_to = bk.pad_bonds()
    if pad_to and keep < pad_to:
        # Freeze this bond at pad_to by appending zero singular values (see
        # backend.set_pad_bonds). Exact for the represented STATE: the
        # appended columns/rows are zero, so they contribute nothing to it,
        # to an overlap or to an expectation value -- they only keep the
        # shape constant so XLA compiles each kernel once instead of once
        # per bond dimension. Not inert for every algorithm, though: a
        # later split that is not rank-revealing (qr_split, below) turns
        # them into live orthonormal directions, and one-site TDVP then
        # populates them, so the one-site route (TDVP_GSE) runs with
        # padding suspended and its input stripped (chain.py's
        # _strip_bond_padding; 2026-09-24 audit, finding 16).
        _xp = bk.xp()
        npad = pad_to - keep
        U = _xp.concatenate([U[:, :keep],
                             _xp.zeros((U.shape[0], npad), dtype=U.dtype)], axis=1)
        Vh = _xp.concatenate([Vh[:keep, :],
                              _xp.zeros((npad, Vh.shape[1]), dtype=Vh.dtype)], axis=0)
        S = _xp.concatenate([S[:keep], _xp.zeros(npad, dtype=S.dtype)])
        # The host mirror is padded alongside rather than re-fetched: the
        # appended values are known zeros, so this needs no second
        # synchronization to learn them.
        S_host = np.concatenate([np.asarray(S_host)[:keep_true],
                                 np.zeros(npad, dtype=float)])
        keep = pad_to

    # The spectrum is O(chi) and everything downstream of it (entanglement
    # entropy, truncation weight, the Spectrum below) is host-side
    # bookkeeping. It came home once already, inside _svd_truncated, where
    # the truncation rule needed it -- so it is reused here rather than
    # transferred a second time.
    S_host = np.asarray(S_host).real
    probs_full = (S_host.astype(float) ** 2)
    total = probs_full.sum()
    # probs/Spectrum describe the *physical* spectrum, so they stop at
    # keep_true: the padded entries are exact zeros, and feeding them to an
    # entanglement entropy would evaluate 0*log(0). U/S/V keep their padded
    # shape -- that is the whole point of the padding.
    probs = probs_full[:keep_true] / total if total > 0 else probs_full[:keep_true]

    bond_u = Index(keep, tags=tags)
    bond_v = Index(keep, tags=tags)
    left_shape = tuple(ind.dim for ind in left_inds) + (keep,)
    right_shape = (keep,) + tuple(ind.dim for ind in right_inds)

    Utensor = ITensor(tuple(left_inds) + (bond_u,), U.reshape(left_shape))
    Vtensor = ITensor((bond_v,) + tuple(right_inds), Vh.reshape(right_shape))
    # Built from the device-resident S, not from S_host: np.diag() of the
    # host copy would make a keep x keep *host* matrix that ITensor.__init__
    # then has to push back across the bus, i.e. an O(chi^2) host->device
    # transfer per factorization -- and svd() runs at every bond of every
    # half-sweep, so on a TDVP/TDZ run that is the single most frequent
    # O(chi^2) transfer in the engine. Only the O(chi) spectrum needs to be
    # on the host (for the truncation rule and the Spectrum below), and it
    # already is. Bit-identical on NumPy, where S_host *is* S.
    # complex, except inside backend.real_arithmetic() with real factors,
    # where the whole sweep stays float64
    sdt = float if (bk.real_ok() and not bk.xp().iscomplexobj(U)
                    and not bk.xp().iscomplexobj(Vh)) else complex
    Stensor = ITensor((bond_u, bond_v), bk.xp().diag(S[:keep].astype(sdt)))
    spectrum = Spectrum(S_host[:keep_true], probs, discarded)
    return Utensor, Stensor, Vtensor, spectrum


def qr_split(T, left_inds, tags="Link", orthonormal="left"):
    """Lossless split T = A * B via QR, for the specific case svd() is
    otherwise called with cutoff=0, maxdim=None -- i.e. no truncation is
    wanted, only an orthogonal basis for one side of the bond. QR gets
    there in about half the FLOPs of a full SVD (LAPACK's geqrf/orgqr vs
    gesdd) since it never computes the singular values or bothers
    resolving degenerate subspaces, exactly what one-site TDVP's per-site
    forward split needs (tdvp.py's _half_sweep_lr_onesite/
    _half_sweep_rl_onesite). Not a general svd() replacement: unlike SVD,
    plain QR isn't rank-revealing, so callers relying on exact-zero
    singular values being dropped (gse.py, mpsalgebra.py's randomMPS,
    kpm_energy_truncation.py) must keep using svd(cutoff=0, maxdim=None)
    instead.

    orthonormal='left' (QR): groups `left_inds` onto A with orthonormal
    columns (A^H A = I, like svd()'s U), returns (A, B) with B carrying
    every other index of T. orthonormal='right' (LQ, via QR on T^H):
    groups every index *other than* `left_inds` onto B with orthonormal
    rows (B B^H = I, like svd()'s V), returns (A, B) with A carrying
    `left_inds`. Either way A*B reconstructs T exactly, and the two
    tensors share one freshly minted bond Index (tagged `tags`) -- unlike
    svd(), which mints one for each side."""
    left_inds = list(left_inds)
    for ind in left_inds:
        if not T.hasindex(ind):
            raise ValueError("qr_split: {} is not an index of {}".format(ind, T))
    right_inds = [ind for ind in T.inds if _find(left_inds, ind) is None]

    order = left_inds + right_inds
    arr = T.transpose_to(order)
    ldim = int(np.prod([ind.dim for ind in left_inds], dtype=int)) if left_inds else 1
    rdim = int(np.prod([ind.dim for ind in right_inds], dtype=int)) if right_inds else 1
    mat = arr.reshape(ldim, rdim)

    if orthonormal == "left":
        Amat, Bmat = bk.xp().linalg.qr(mat, mode="reduced")
    elif orthonormal == "right":
        Q, R = bk.xp().linalg.qr(mat.conj().T, mode="reduced")
        Amat, Bmat = R.conj().T, Q.conj().T
    else:
        raise ValueError("qr_split: orthonormal must be 'left' or 'right', got {}".format(orthonormal))

    k = Amat.shape[1]
    bond = Index(k, tags=tags)
    Atensor = ITensor(tuple(left_inds) + (bond,), Amat.reshape(tuple(ind.dim for ind in left_inds) + (k,)))
    Btensor = ITensor((bond,) + tuple(right_inds), Bmat.reshape((k,) + tuple(ind.dim for ind in right_inds)))
    return Atensor, Btensor, bond
