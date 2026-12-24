"""Free functions over MPS/MPO chains: sum, applyMPO, nmultMPO, inner
(=innerC -- see the note below), traceC, randomMPS. Mirrors the subset of
ITensor v3's own free-function API mpscpp3/chain_session.h calls directly.

Every one of these that grows bond dimension (sum, applyMPO, nmultMPO)
builds the exact result first and only then compresses it, with a single
truncating SVD sweep (_Chain.position) down to the requested
cutoff/maxdim, run in the gauge where discarding the smallest singular
values is the 2-norm-optimal truncation -- the standard, correct way to
compress a tensor-train sum/product, though not necessarily bit-for-bit
the same intermediate bond dimensions ITensor's own variational methods
would produce. (Truncating *while* building, which applyMPO/nmultMPO used
to do, is not the same thing and is not bounded by cutoff/maxdim at all;
see _apply_chain's docstring.) That's an intentional simplification (see autompo.py's
module docstring for the same reasoning applied to MPO construction):
dmrgpy only ever observes final numerical results bounded by
Cutoff/MaxDim, never internal bond dimensions. The two opt-in exceptions
are applyMPO(method="densitymatrix") and sum_many/sum(method=
"densitymatrix") for MPS, which truncate while they build but keep the
same basis at every bond (see _apply_densitymatrix and
_sum_densitymatrix).

ITensor v3 itself has both inner() (throws on complex operands) and
innerC() (always works) because IQTensor/ITensor's real-vs-complex type
split survives into v3 (see chain_session.h's long comment on this).
Phase 1 dropped that whole distinction on purpose -- every ITensor here is
unconditionally complex128 -- so there is exactly one implementation below,
exposed under both names purely so a later phase's transcription of
`innerC(...)` call sites needs no renaming.
"""

import builtins

import numpy as np

from . import backend as bk

from .index import Index
from .mpscontainer import MPO, MPS, _link_at
from .svd import eigh_truncate, qr_split, svd
from .tensor import ITensor, commonIndex, contract_many
from .tensor import dag as _t_dag
from .tensor import prime as _t_prime


def _fresh_link_copy(chain):
    """A new list of tensors representing the same chain, but with every
    Link index replaced by a freshly minted one (physical indices
    untouched, and consistent across each bond so the chain still hangs
    together). Needed for the *bra* side of every inner()/traceC-adjacent
    contraction below: dag() conjugates values but leaves Index identity
    alone, so `dag(X.A(i)) * X.A(i)` for literally the same chain object X
    (e.g. inner(psi,psi), the single most common call pattern in
    chain_session.h -- every normalization and every same_mps() check is a
    self-overlap) would otherwise auto-contract the *Link* legs too, not
    just the physical one, silently collapsing each site to its own
    Frobenius norm instead of building the correct environment. Relabeling
    the bra's links first means only the physical leg can ever match the
    ket's (or an operator's) indices, exactly as intended."""
    n = chain.length()
    old_links = {k: _link_at(chain, k, k + 1) for k in range(1, n)}
    new_links = {k: old_links[k].sim() for k in range(1, n)}
    tensors = []
    for i in range(1, n + 1):
        T = chain.A(i)
        old_l, old_r = old_links.get(i - 1), old_links.get(i)
        new_inds = []
        for ind in T.inds:
            if old_l is not None and ind == old_l:
                new_inds.append(new_links[i - 1])
            elif old_r is not None and ind == old_r:
                new_inds.append(new_links[i])
            else:
                new_inds.append(ind)
        tensors.append(ITensor(tuple(new_inds), T.array))
    return tensors


def inner(*args):
    """inner(A,B) = <A|B> for two MPS, or inner(bra,M,ket) = <bra|M|ket>
    for an MPS/MPO/MPS triple. Each site's local contribution and the
    running environment are all contracted together via contract_many()
    (see tensor.py), not a naive left-to-right `*` chain -- correct
    regardless of gauge/canonical form either way, since it's just one big
    contraction performed incrementally, but the 3-arg case in particular
    used to build `piece = bra_i*M.A(i)*ket.A(i)` *before* ever touching
    the accumulated environment, which is exactly the same
    intermediate-tensor blowup dmrg.py's environment extension had (see
    contract_many()'s docstring for the measured numbers) -- confirmed
    directly here too: inner(psi,H,psi) on a 14-site, maxdim=60 chain,
    14.09s before this fix, 0.007s after, same result."""
    if len(args) == 2:
        A, B = args
        n = A.length()
        bra_tensors = _fresh_link_copy(A)
        env = None
        for i in range(1, n + 1):
            piece = _dag_local(bra_tensors[i - 1])
            pieces = [p for p in (env, piece, B.A(i)) if p is not None]
            env = contract_many(pieces)
        return env.scalar()
    if len(args) == 3:
        bra, M, ket = args
        n = bra.length()
        bra_tensors = _fresh_link_copy(bra)
        env = None
        for i in range(1, n + 1):
            # M.A(i)'s "in" (unprimed) leg must contract against ket's
            # physical leg, and its "out" (primed) leg against the bra's --
            # so the bra's physical leg needs priming first, exactly like
            # dmrg.py's own <psi|H|psi> environments (_relabel_bra_local)
            # do. Without this, both legs accidentally match the *ket*
            # (same plev), leaving M's output leg and the bra's own
            # physical leg dangling uncontracted instead.
            piece = _dag_local(_t_prime(bra_tensors[i - 1], "Site"))
            pieces = [p for p in (env, piece, M.A(i), ket.A(i)) if p is not None]
            env = contract_many(pieces)
        return env.scalar()
    raise ValueError("inner: expected 2 or 3 arguments, got {}".format(len(args)))


innerC = inner


def _mps_arrays_lpr_device(psi):
    """Every site tensor of `psi` as a (chi_left, d, chi_right) array in
    the *active* array backend, length-1 axes inserted at the open ends.

    chain.py has a `_mps_arrays_lpr` that does the same reordering and then
    calls `np.ascontiguousarray`, which is correct there (the four-point
    kernel converts once, deliberately, and wants a host array) and exactly
    wrong here: this feeds a batch that must stay wherever the MPS already
    lives. Same explicit transpose-against-named-indices, since index order
    on an MPS tensor is not guaranteed."""
    n = psi.length()
    tensors = [psi.A(i) for i in range(1, n + 1)]
    cache = getattr(psi, "_lpr_cache", None)
    if cache is not None and len(cache[0]) != n:
        cache = None
    out = []
    for i in range(1, n + 1):
        T = tensors[i - 1]
        if cache is not None and all(
                cache[0][k] is tensors[k] for k in range(max(0, i - 2),
                                                         min(n, i + 1))):
            # the same tensor with the same neighbours: the same array
            out.append(cache[1][i - 1])
            continue
        phys = next(ind for ind in T.inds if ind.hastags("Site"))
        left = commonIndex(psi.A(i - 1), T) if i > 1 else None
        right = commonIndex(T, psi.A(i + 1)) if i < n else None
        order = [ind for ind in (left, phys, right) if ind is not None]
        arr = T.transpose_to(order)
        if left is None:
            arr = arr.reshape((1,) + arr.shape)
        if right is None:
            arr = arr.reshape(arr.shape + (1,))
        out.append(arr)
    # Kept on the MPS, with the tensors it was read from: a site whose
    # tensor and neighbours are the same objects (ITensors are never
    # changed in place) gives the same array, so a state read by several
    # sums and overlaps is transposed once (nhfilter.py reads each iterate
    # four times).
    try:
        psi._lpr_cache = (tensors, out)
    except AttributeError:
        pass
    return out


def _batched_overlap_site(E, bra, ket):
    """One site of BatchedBras.overlaps(): E[b,aL,cL] -> E'[b,aR,cR], as
    the two batched GEMMs described in that class's docstring.

    bra is already conjugated and padded, shape (B, AL, d, AR); ket is
    (cL, d, cR); E is (B, AL, cL)."""
    _xp = bk.xp()
    B, AL, d, AR = bra.shape
    cL, _, cR = ket.shape
    # X[b, cL, d*AR] = sum_aL E[b, aL, cL] * bra[b, aL, d*AR]
    X = _xp.matmul(E.transpose(0, 2, 1), bra.reshape(B, AL, d * AR))
    # E'[b, AR, cR] = sum_{cL,d} X[b, cL, d, AR] * ket[cL, d, cR]
    X = X.reshape(B, cL * d, AR)
    return _xp.matmul(X.transpose(0, 2, 1), ket.reshape(cL * d, cR))


_batched_overlap_site = bk.jit(_batched_overlap_site)


class BatchedBras:
    """A fixed set of bra MPS, prepared once so that <bra_b|ket> for every
    b comes from a single sweep instead of one sweep per bra.

    Why this exists. tdz.py's complex-time correlator (submode "TDZ",
    arXiv:2311.10909) needs n_max+1 overlaps of the *same* evolving state
    against a *fixed* family of bras -- phi^(n)(t) = <H^n B GS|psi(t)> --
    at every one of hundreds of time steps. Written as a loop over
    `inner()` that is (n_max+1) independent left-to-right sweeps, i.e.
    (n_max+1) * N environment updates of a few array operations each, all
    of them chi x chi and none of them big enough to occupy a GPU. Batched,
    it is N steps of two GEMMs carrying all n_max+1 environments at once:
    the same arithmetic, a fifth of the dispatches, which on a device is
    the quantity that decides the cost (see docs/pyitensor_gpu_port_plan.md
    Sec. 9's four-point entry for the same lesson learned the expensive
    way).

    The bras never change, so the transpose-to-(left,site,right), the
    conjugation and the zero-padding to a common per-bond width all happen
    here, once, rather than per step. Zero padding is exact rather than an
    approximation: a padded column of the bra contracts against the ket to
    zero and contributes nothing to any overlap, which is the same argument
    backend.set_pad_bonds relies on.

    Bond widths are equalized *per bond*, not to one global maximum: near
    the chain ends the true dimensions are 2, 4, 8, ... and padding those up
    to the middle's width would do a great deal of arithmetic on blocks
    known to be zero.

    The prepared copy roughly doubles what the bras already occupy (B x N
    padded site tensors: ~276 MB for B=5, N=30 at chi=240, complex128).
    That is the cost of preparing once instead of per step, and it is
    bounded by the caller's own maxm, but it is worth knowing before
    batching a large family of bras rather than a handful.
    """

    __slots__ = ("_bras", "_n", "_nsites", "_batch")

    def __init__(self, chains):
        if not chains:
            raise ValueError("BatchedBras: needs at least one bra")
        _xp = bk.xp()
        self._batch = len(chains)
        self._nsites = chains[0].length()
        for c in chains:
            if c.length() != self._nsites:
                raise ValueError("BatchedBras: every bra must have the same "
                                 "number of sites")
        per_bra = [_mps_arrays_lpr_device(c) for c in chains]
        stacked = []
        for i in range(self._nsites):
            mats = [arrs[i] for arrs in per_bra]
            AL = max(m.shape[0] for m in mats)
            d = mats[0].shape[1]
            AR = max(m.shape[2] for m in mats)
            padded = []
            for m in mats:
                if m.shape != (AL, d, AR):
                    buf = bk.zeros((AL, d, AR))
                    buf = bk.setblock(buf, (slice(0, m.shape[0]), slice(None),
                                            slice(0, m.shape[2])), m)
                    m = buf
                padded.append(m.conj())
            stacked.append(_xp.stack(padded))
        self._bras = stacked
        self._n = self._nsites

    def __len__(self):
        return self._batch

    def overlaps(self, ket):
        """[<bra_b|ket> for b] as a NumPy complex array of length B, from
        one batched sweep. One host transfer at the end, of B numbers."""
        _xp = bk.xp()
        kets = _mps_arrays_lpr_device(ket)
        if len(kets) != self._nsites:
            raise ValueError("BatchedBras.overlaps: ket has %d sites, bras "
                             "have %d" % (len(kets), self._nsites))
        E = _xp.ones((self._batch, 1, 1), dtype=complex)
        for i in range(self._nsites):
            E = _batched_overlap_site(E, self._bras[i], kets[i])
        return np.asarray(bk.to_host(E.reshape(self._batch)))

    def sandwiches(self, mpo, ket):
        """[<bra_b|mpo|ket> for b] from one batched sweep, `mpo` given as
        mpo_arrays_device(W) so that a caller sandwiching many kets with
        one operator converts it once. The same numbers as a loop of
        inner(bra_b, W, ket), with every bra carried through each GEMM at
        once; on small chains the loop is dominated by Python overhead
        (2729 inner calls were 65% of a 4-site Lindblad spectrum)."""
        _xp = bk.xp()
        kets = _mps_arrays_lpr_device(ket)
        if len(kets) != self._nsites or len(mpo) != self._nsites:
            raise ValueError("BatchedBras.sandwiches: the ket, the MPO and "
                             "the bras need the same number of sites")
        E = _xp.ones((self._batch, 1, 1, 1), dtype=complex)
        for i in range(self._nsites):
            E = _batched_sandwich_site(E, self._bras[i], mpo[i], kets[i])
        return np.asarray(bk.to_host(E.reshape(self._batch)))


def mpo_arrays_device(W):
    """Every site tensor of the MPO W as a (w_left, s_out, s_in, w_right)
    array in the active backend, length-1 axes at the open ends; s_out is
    the primed (output) site index, contracted with the bra."""
    n = W.length()
    out = []
    for i in range(1, n + 1):
        T = W.A(i)
        sites = [ind for ind in T.inds if ind.hastags("Site")]
        s_in = next(ind for ind in sites if ind.plev == 0)
        s_out = next(ind for ind in sites if ind.plev == 1)
        left = commonIndex(W.A(i - 1), T) if i > 1 else None
        right = commonIndex(T, W.A(i + 1)) if i < n else None
        order = [ind for ind in (left, s_out, s_in, right) if ind is not None]
        arr = T.transpose_to(order)
        if left is None:
            arr = arr.reshape((1,) + arr.shape)
        if right is None:
            arr = arr.reshape(arr.shape + (1,))
        out.append(bk.asarray(arr))
    return out


def _batched_sandwich_site(E, bra, W, ket):
    """One site of BatchedBras.sandwiches(): E[b,a,w,c] -> E'[b,A,v,C],
    with bra (B, a, e, A) conjugated and padded, W (w, e, d, v) and ket
    (c, d, C): three GEMMs, ket first, then the MPO, then the bras."""
    _xp = bk.xp()
    B, a, w, c = E.shape
    _, d, C = ket.shape
    _, e, _, v = W.shape
    A = bra.shape[3]
    X = _xp.matmul(E.reshape(B * a * w, c), ket.reshape(c, d * C))
    X = X.reshape(B, a, w, d, C).transpose(0, 1, 4, 2, 3)
    Y = _xp.matmul(X.reshape(B * a * C, w * d),
                   W.transpose(0, 2, 1, 3).reshape(w * d, e * v))
    Y = Y.reshape(B, a, C, e, v).transpose(0, 2, 4, 1, 3)
    Z = _xp.matmul(Y.reshape(B, C * v, a * e), bra.reshape(B, a * e, A))
    return Z.reshape(B, C, v, A).transpose(0, 3, 2, 1)


_batched_sandwich_site = bk.jit(_batched_sandwich_site)


def _dag_local(T):
    from .tensor import dag
    return dag(T)


def traceC(mpo):
    """Tr[A] for an MPO -- mirrors v3's traceC(), which mpscpp3/
    chain_session.h's trace_operator() uses directly instead of building an
    explicit identity MPO the way the old file-based backend had to."""
    n = mpo.length()
    env = None
    for i in range(1, n + 1):
        T = mpo.A(i)
        site_inds = [ind for ind in T.inds if ind.hastags("Site")]
        in_ind = next(ind for ind in site_inds if ind.plev == 0)
        out_ind = next(ind for ind in site_inds if ind.plev == 1)
        ax_in = T.inds.index(in_ind)
        ax_out = T.inds.index(out_ind)
        remaining = [ind for ind in T.inds if ind != in_ind and ind != out_ind]
        arr = bk.xp().trace(T.array, axis1=ax_in, axis2=ax_out)
        piece = ITensor(tuple(remaining), arr)
        env = piece if env is None else env * piece
    return env.scalar()


def mpo_dagger(A):
    """A^dagger for an MPO: every tensor conjugated, with its two Site
    legs swapped."""
    from .tensor import dag, swapPrime
    out = A.copy()
    for j in range(1, out.length() + 1):
        out.set_A(j, dag(swapPrime(out.A(j), 0, 1, "Site")))
    return out


def _mpo_frobenius_norm(M):
    """||M||_F = sqrt(Tr M^dagger M), read off the orthogonality center
    after one lossless right-to-left sweep. The sweep is forced from the
    far end, since a chain fresh out of sum_many() claims center=n while
    being in no canonical form at all; from there every site it passes is
    right-orthogonalized whatever its gauge (_shift_right's argument in
    mpscontainer.py)."""
    out = M.copy()
    n = out.length()
    out.center = n
    out.position(1)
    return float(bk.to_host(bk.xp().linalg.norm(out.A(1).array)))


# Relative size of H - H^dagger below which an MPO counts as Hermitian.
# The norm of the difference is computed without cancellation (see
# mpo_is_hermitian), so its rounding floor is ~1e-15 times ||H||_F, and
# this sits three orders above it -- the level of
# multioperator.clean_threshold.
_HERMITIAN_RTOL = 1e-12


def mpo_is_hermitian(H, rtol=_HERMITIAN_RTOL):
    """Whether ||H - H^dagger||_F <= rtol * ||H||_F for an MPO H.

    The difference is built as an exact direct sum and canonicalized, so
    its norm comes from the center tensor rather than from 2 Tr(H^dag H) -
    2 Re Tr(H H), a difference of two numbers of order ||H||_F^2 that
    would only resolve the ratio down to ~1e-8. The cost is one SVD sweep
    over an MPO of twice H's bond dimension, far below one TDVP step.
    An exact zero operator counts as Hermitian."""
    scale = _mpo_frobenius_norm(H)
    if scale == 0.0:
        return True
    D = sum_many([H, mpo_dagger(H) * (-1.0)])
    return _mpo_frobenius_norm(D) <= rtol * scale


def _bond_dims(chain):
    """{k: dim of the Link between site k and k+1} for k=1..N-1."""
    n = chain.length()
    return {k: _link_at(chain, k, k + 1).dim for k in range(1, n)}


# Which algorithm sum_many and sum use when the caller names none, read at
# call time: "exact" (the direct sum, then one truncating sweep) or
# "densitymatrix" (_sum_densitymatrix, for MPS only).
SUM_METHOD = "densitymatrix"  # the author's pick of 2026-11-15

_SUM_METHODS = ("exact", "densitymatrix")


# Which implementation _sum_densitymatrix runs, read at call time: "arrays"
# (_sum_densitymatrix_arrays, the default since 2026-12-06) or "itensor"
# (_sum_densitymatrix_itensor, the reference it is tested against).

def _pad_kept(U, keep):
    """The kept eigenvectors U of a density-matrix truncation, with zero
    columns appended up to the dimension of backend.set_pad_bonds when it
    is on, as svd() pads its bonds; (U, keep) as they are otherwise.

    The density-matrix apply and sum choose every bond by eigh_truncate,
    never by svd(), so before 2026-12-16 they ignored the padding, and
    since they became the KPM default (2026-12-06) every Chebyshev step
    minted new bond shapes. Under JAX each new shape compiles its kernels
    again: on 30 sites at kpmmaxm=128, 40 moments compiled about 15000
    kernels cold and 14000 more warm, padded or not. Exact for the state:
    a zero column contributes nothing to it, the carries along it are
    zero, and an output stays right-orthogonal on its kept directions
    (what right_orthogonal= of the sum relies on), as for svd()'s
    padding."""
    pad_to = bk.pad_bonds()
    if not pad_to or keep >= pad_to:
        return U, keep
    xp = bk.xp()
    U = xp.concatenate([U, xp.zeros((U.shape[0], pad_to - keep),
                                    dtype=U.dtype)], axis=1)
    return U, pad_to

SUM_DENSITYMATRIX_KERNEL = "arrays"


def _sum_densitymatrix(chains, cutoff=0.0, maxdim=None, right_orthogonal=None):
    """The density-matrix sum of MPS; see _sum_densitymatrix_itensor for
    the algorithm and its limits, and _sum_densitymatrix_arrays for the
    kernel that runs by default and for `right_orthogonal`."""
    if SUM_DENSITYMATRIX_KERNEL == "arrays":
        return _sum_densitymatrix_arrays(chains, cutoff=cutoff, maxdim=maxdim,
                                         right_orthogonal=right_orthogonal)
    if SUM_DENSITYMATRIX_KERNEL == "itensor":
        return _sum_densitymatrix_itensor(chains, cutoff=cutoff, maxdim=maxdim)
    raise ValueError("_sum_densitymatrix: unknown kernel %r (have: arrays, itensor)"
                     % (SUM_DENSITYMATRIX_KERNEL,))


def _sum_densitymatrix_arrays(chains, cutoff=0.0, maxdim=None, right_orthogonal=None):
    """The density-matrix sum of _sum_densitymatrix_itensor, the same
    environments, density matrices and carries, on plain arrays in the
    layout x[a,s,b] (left link, site, right link, a link of dimension 1 at
    the two ends). The reference builds every contraction as an ITensor,
    and at the bond dimensions of a KPM recursion (chi of 64 or less) the
    index bookkeeping of those small contractions cost more than the
    contractions themselves.

    Two shortcuts, both exact up to rounding. The environment F_ba is the
    adjoint of F_ab, so only a <= b is contracted. And an input whose
    tensors on sites 2..n are right-orthogonal, as the output of
    _apply_densitymatrix (center 1) is, has F_aa equal to the identity
    on every bond the sweep reads, so it is not built: `right_orthogonal`
    is a sequence of one flag per input saying so. The caller vouches for
    it; None (the default) assumes nothing.

    One site index per tensor is read; anything else goes to the
    reference. Only arrays of backend.xp(), no write in place, and the
    spectrum of rho is the only thing that goes to the host."""
    chains = list(chains)
    nchain = len(chains)
    n = chains[0].length()
    for c in chains[1:]:
        if c.length() != n:
            raise ValueError("_sum_densitymatrix: mismatched chain length {} vs {}"
                             .format(n, c.length()))
    for c in chains:
        if any(_link_at(c, k, k + 1) is None for k in range(1, n)):
            raise ValueError("_sum_densitymatrix: every interior bond of every "
                             "input needs a link")
    if right_orthogonal is None:
        right_orthogonal = [False] * nchain
    right_orthogonal = [bool(f) for f in right_orthogonal]
    if len(right_orthogonal) != nchain:
        raise ValueError("_sum_densitymatrix: one right_orthogonal flag per input")
    phys = []
    for j in range(n):
        p = [ind for ind in chains[0].A(j + 1).inds if ind.hastags("Site")]
        for c in chains[1:]:
            if set(ind for ind in c.A(j + 1).inds if ind.hastags("Site")) != set(p):
                raise ValueError("_sum_densitymatrix: different site indices at "
                                 "site {}".format(j + 1))
        phys.append(p)
    if n == 1 or any(len(p) != 1 for p in phys):
        return _sum_densitymatrix_itensor(chains, cutoff=cutoff, maxdim=maxdim)
    phys = [p[0] for p in phys]
    xp = bk.xp()

    X = []  # X[a][j]: input a at site j, layout (left, s, right)
    for c in chains:
        links = [_link_at(c, k, k + 1) for k in range(1, n)]
        row = []
        for j in range(n):
            left = [links[j - 1]] if j > 0 else []
            right = [links[j]] if j < n - 1 else []
            dl = links[j - 1].dim if j > 0 else 1
            dr = links[j].dim if j < n - 1 else 1
            row.append(c.A(j + 1).transpose_to(left + [phys[j]] + right)
                       .reshape(dl, phys[j].dim, dr))
        X.append(row)

    # F[j][(a, b)], a <= b: sites j..n-1 of <psi_b|psi_a>, (link of a, link
    # of b) on the left of site j; None where it is the identity.
    def env_pair(a, b, j, Fr):
        Xa, Xb = X[a][j], X[b][j]
        da, d, ra = Xa.shape
        db, _, rb = Xb.shape
        t = Xa.reshape(da * d, ra) if Fr is None else Xa.reshape(da * d, ra) @ Fr
        return t.reshape(da, d * rb) @ xp.conj(Xb).reshape(db, d * rb).T

    F = [None] * n
    pairs = [(a, b) for a in range(nchain) for b in range(a, nchain)]
    F[n - 1] = {(a, b): (None if (a == b and right_orthogonal[a])
                         else env_pair(a, b, n - 1, None)) for (a, b) in pairs}
    for j in range(n - 2, 0, -1):
        F[j] = {(a, b): (None if (a == b and right_orthogonal[a])
                         else env_pair(a, b, j, F[j + 1][(a, b)])) for (a, b) in pairs}

    def env_at(j, a, b):
        """F_ab, None for the identity, read off F_ba = F_ab^dag for a > b."""
        if a <= b:
            return F[j][(a, b)]
        f = F[j][(b, a)]
        return None if f is None else xp.conj(f).T

    tensors = [None] * n
    L = [X[a][0] for a in range(nchain)]  # carries, (kept left, s, link of a)
    left = None
    for j in range(n - 1):
        m, d = L[0].shape[0], L[0].shape[1]
        D = m * d
        Lm = [La.reshape(D, La.shape[2]) for La in L]
        rho = None
        for b in range(nchain):
            Tb = None
            for a in range(nchain):
                f = env_at(j + 1, a, b)
                t = Lm[a] if f is None else Lm[a] @ f
                Tb = t if Tb is None else Tb + t
            r = Tb @ xp.conj(Lm[b]).T
            rho = r if rho is None else rho + r
        mat = 0.5 * (rho + rho.conj().T)
        cap = 0
        for a in range(nchain):
            cap += X[a][j].shape[2]
        if maxdim:
            cap = min(cap, int(maxdim))
        U, keep = _pad_kept(*eigh_truncate(mat, cutoff, cap))
        bnew = Index(keep, tags="Link,l={}".format(j + 1))
        if left is None:
            tensors[j] = ITensor((phys[j], bnew), U.reshape(d, keep))
        else:
            tensors[j] = ITensor((left, phys[j], bnew), U.reshape(m, d, keep))
        Ud = xp.conj(U).T
        L = []
        for a in range(nchain):
            Xn = X[a][j + 1]
            L.append(((Ud @ Lm[a]) @ Xn.reshape(Xn.shape[0], -1))
                     .reshape(keep, Xn.shape[1], Xn.shape[2]))
        left = bnew
    last = L[0]
    for t in L[1:]:
        last = last + t
    tensors[n - 1] = ITensor((left, phys[n - 1]), last.reshape(last.shape[0], last.shape[1]))
    out = MPS(tensors)
    out.center = n
    return out


def _sum_densitymatrix_itensor(chains, cutoff=0.0, maxdim=None):
    """The sum of K MPS on the same site indices by the density-matrix
    algorithm, after ITensorMPS.jl's +(psi...; alg="densitymatrix")
    (abstractmps.jl, MIT). The sum is never formed at bond dimension
    sum_a chi_a: the basis kept at every bond comes from a reduced density
    matrix, and every input is projected on it.

    First the exact right environments F_ab of <psi_b|psi_a> over sites
    j+1..n, for every pair (a, b). Then a sweep from the left end: at site
    j each input has a carry L_a, its sites 1..j projected on the basis
    kept on the left of j, with legs (left bond, s_j, its own link). The
    reduced density matrix of the projected sum on (left bond, s_j) is

        rho = sum_ab L_a F_ab L_b^dag,

    and its leading eigenvectors, kept by svd.eigh_truncate's usual
    cutoff/maxdim rule (the eigenvalues are the squared singular values,
    so the rule is the same as the SVD's), become the new left-orthogonal
    site tensor U. Each carry moves one site right, U^dag L_a psi_a[j+1],
    and the last site is the sum of the carries. The result has center n
    and the norm of the projected sum, not normalized, as the exact route.

    Two choices depart from ITensorMPS.jl, and both make this the same
    truncation as the exact route of sum_many. First, ITensorMPS.jl
    diagonalizes sum_a rho_a, the density matrices of the inputs one by
    one, with no cross terms <psi_b|psi_a>. That is exact without
    truncation, but under truncation it keeps the basis of the mixture of
    the inputs and not the Schmidt basis of their sum, and the two are far
    apart when the inputs cancel. Here the cross terms are kept, so the
    eigenvectors are the left Schmidt vectors of the sum, projected on the
    left. Second, ITensorMPS.jl sweeps from the right end. Here the sweep
    goes from the left, in the order in which the exact route truncates its
    bonds (a lossless position(1), then a truncating position(n)), since a
    sweep in the other order projects on other bases and keeps a different
    state, so the two routes would not agree to roundoff under
    truncation. So the two methods give the same state, up to
    roundoff and to the choice inside a degenerate multiplet at a cut.

    The kept dimension at a bond is capped by the sum of the input link
    dimensions there, the largest rank the sum can have. Inside that cap
    cutoff=0 also keeps null directions of rho whose eigenvalue came out
    as positive roundoff, so the bonds can come out larger than the exact
    route's; the state is the same, and a cutoff of about 1e-14 or more
    removes them.

    Precision floor: rho carries a roundoff of about eps times the squared
    norms of the inputs, eps sum_ab ||psi_a|| ||psi_b||, so singular values
    below about 1e-8 of the largest input norm are not resolved. This is
    not of the scale of the sum itself when the inputs nearly cancel. It
    is the same limit as in _apply_densitymatrix.

    Cost: a site costs about O(K^2 d chi^3) for the environments and the
    carries, plus one eigh of size d chi_out, against SVDs of the direct
    sum at bond dimension K chi, about O(d K^3 chi^3), for the exact
    route. The price is memory, K^2 (n-1) environments of chi^2 entries.

    The inputs are not modified and need no canonical form, since the
    environments are exact in any gauge. Every step is an ITensor
    contraction or an eigh, so this runs on the JAX backend as it is; only
    the spectrum of rho, O(chi), comes to the host. set_pad_bonds pads
    every bond with zero columns (_pad_kept)."""
    chains = list(chains)
    nchain = len(chains)
    n = chains[0].length()
    for c in chains[1:]:
        if c.length() != n:
            raise ValueError("_sum_densitymatrix: mismatched chain length {} vs {}"
                             .format(n, c.length()))
    for c in chains:
        if any(_link_at(c, k, k + 1) is None for k in range(1, n)):
            raise ValueError("_sum_densitymatrix: every interior bond of every "
                             "input needs a link")
    # Fresh links for every input. Two inputs often share their links (a
    # state and a scaled copy of it), and a link shared between two inputs
    # would be contracted as if it were a physical leg.
    xs = [_fresh_link_copy(c) for c in chains]
    phys = []
    for j in range(n):
        p = tuple(ind for ind in xs[0][j].inds if ind.hastags("Site"))
        for x in xs[1:]:
            if set(ind for ind in x[j].inds if ind.hastags("Site")) != set(p):
                raise ValueError("_sum_densitymatrix: different site indices at "
                                 "site {}".format(j + 1))
        phys.append(p)
    if n == 1:
        T = xs[0][0]
        for x in xs[1:]:
            T = T + x[0]
        out = MPS([T])
        out.center = 1
        return out

    # 0-based: xl[a][j] is the link of input a between sites j and j+1.
    xl = [[commonIndex(x[j], x[j + 1]) for j in range(n - 1)] for x in xs]
    # The bra layer: every link replaced by a fresh copy, the site legs
    # kept, so that bra and ket contract through the site legs only.
    bra = {}
    for row in xl:
        for l in row:
            bra[l] = l.sim()
    xc = [[_t_dag(_relabel(T, bra)) for T in x] for x in xs]

    # F[j][a][b]: sites j..n-1 of <psi_b|psi_a>, legs (xl[a][j-1], bra of xl[b][j-1]).
    F = [None] * n
    F[n - 1] = [[xs[a][n - 1] * xc[b][n - 1] for b in range(nchain)]
                for a in range(nchain)]
    for j in range(n - 2, 0, -1):
        F[j] = [[(xs[a][j] * F[j + 1][a][b]) * xc[b][j] for b in range(nchain)]
                for a in range(nchain)]

    tensors = [None] * n
    L = [x[0] for x in xs]  # carries, legs (left bond, s_j, xl[a][j])
    left = None             # kept bond on the left of site j
    for j in range(n - 1):
        rows = ([left] if left is not None else []) + list(phys[j])
        cols = [ind.sim() for ind in rows]
        rho = None
        for b in range(nchain):
            # T_b = sum_a L_a F_ab, legs (rows, bra of xl[b][j]).
            Tb = None
            for a in range(nchain):
                t = L[a] * F[j + 1][a][b]
                Tb = t if Tb is None else Tb + t
            # The bra carry: L_b conjugated, rows renamed to cols and its
            # link to the bra copy that F carries.
            ren = dict(zip(rows, cols))
            ren[xl[b][j]] = bra[xl[b][j]]
            r = Tb * _t_dag(_relabel(L[b], ren))  # (rows, cols)
            rho = r if rho is None else rho + r
        dims = tuple(ind.dim for ind in rows)
        D = int(np.prod(dims))
        mat = rho.transpose_to(rows + cols).reshape(D, D)
        mat = 0.5 * (mat + mat.conj().T)
        cap = 0
        for a in range(nchain):
            cap += xl[a][j].dim
        if maxdim:
            cap = min(cap, int(maxdim))
        U, keep = _pad_kept(*eigh_truncate(mat, cutoff, cap))
        # rho = Phi Phi^dag with Phi the projected sum as a (rows, rest)
        # matrix, so the sum is approximated by U U^dag Phi: the site
        # tensor is U as it is, on (rows, new bond), and each carry takes
        # U^dag from the left.
        bnew = Index(keep, tags="Link,l={}".format(j + 1))
        A = ITensor(tuple(rows) + (bnew,), U.reshape(dims + (keep,)))
        tensors[j] = A
        Ad = _t_dag(A)
        L = [(Ad * L[a]) * xs[a][j + 1] for a in range(nchain)]
        left = bnew
    last = L[0]
    for t in L[1:]:
        last = last + t
    tensors[n - 1] = last
    out = MPS(tensors)
    out.center = n
    return out


def _norm_on_first_site(chain):
    """chain itself when it claims center 1, otherwise a copy moved to
    center 1 by a lossless sweep from site n (from the claimed center, or
    from n when no center is known). Sites 2..n of the result are
    right-orthogonal, and the norm and any scalar factor sit on site 1."""
    if chain.center == 1:
        return chain
    out = chain.copy()
    if out.center is None:
        out.center = out.length()
    return out.position(1)


def sum_many(chains, cutoff=0.0, maxdim=None, method=None):
    """N-way direct sum of MPS (or MPO) chains: the same exact block-
    diagonal concatenation sum() does for two operands, generalized to K
    via one K-way placement per site instead of K-1 pairwise merges each
    paying their own truncating SVD sweep.

    This was written for mpobuilder.py's to_mpo(), which no longer uses
    it: building a T-term Hamiltonian by folding in one term at a time via
    T-1 calls to sum() forces T-1 full left-to-right SVD sweeps, even
    though that per-step compression demonstrably doesn't reduce bond
    dimension at all until a final bidirectional pass runs -- confirmed
    directly, a 14-site nearest-neighbor Heisenberg chain (39 terms)
    landed at bond dimension exactly 39, i.e. zero compression, before
    that final pass brought it down to 5. Concatenating all T operands at
    once is exact array placement (no linear algebra), so only the
    caller's own final compression sweep(s) need to touch SVD at all,
    turning that builder's O(T) SVD sweeps into O(1).

    That fix capped the number of sweeps but not their *size*: the
    concatenated MPO still had bond dimension T going into them, which is
    what made MPO construction O(L^4) until mpobuilder.py stopped
    concatenating terms at all (it assembles the finite-state machine
    directly now -- see its module docstring). sum_many() remains in use
    for genuine K-way sums elsewhere, e.g. sector.py's in-sector start
    state and charge-penalty operator.

    `method` picks the algorithm: "exact" is the direct sum above, then
    the truncating sweep; "densitymatrix" is _sum_densitymatrix, the same
    truncation without forming the sum at full bond dimension. It exists
    for MPS only, so a sum of MPO takes the exact route whatever the
    method. None takes the module default SUM_METHOD, "densitymatrix" since 2026-11-15;
    any other name raises. A single chain comes back as a copy, not
    truncated, by either method."""
    if method is None:
        method = SUM_METHOD
    if method not in _SUM_METHODS:
        raise ValueError("sum_many: unknown method %r (have: exact, densitymatrix)"
                         % (method,))
    chains = list(chains)
    if not chains:
        raise ValueError("sum_many: no chains given")
    if len(chains) == 1:
        return chains[0].copy()
    if method == "densitymatrix" and all(isinstance(c, MPS) for c in chains):
        return _sum_densitymatrix(chains, cutoff=cutoff, maxdim=maxdim)
    n = chains[0].length()
    for c in chains[1:]:
        if c.length() != n:
            raise ValueError("sum_many: mismatched chain length {} vs {}".format(n, c.length()))
    if (cutoff or maxdim is not None) and all(isinstance(c, MPS) for c in chains):
        # The sweeps below start at site n and end at site 1. An operand
        # whose norm sits at site n (center n, as the exact sum and apply
        # return) carries it through the whole sweep, and at site 1 it meets
        # the norm of an operand whose center is 1. The SVD error is
        # absolute, eps times the norm of the whole site matrix, so the rows
        # of the second operand pick up eps ||A|| ||B|| where they should
        # pick up eps ||B||. When the two cancel, as in [b, a] with
        # [1/eps, -1/eps] and b = a + eps c, this lost up to 1.1e-4 of c at
        # eps = 1e-6 (8 sites), depending on the gauge of b. With every
        # operand's norm on site 1 the rows that the sweep carries are
        # orthonormal, and the error is about 2e-8.
        chains = [_norm_on_first_site(c) for c in chains]

    new_links = {}
    for k in range(1, n):
        total = 0
        for c in chains:
            total += _link_at(c, k, k + 1).dim
        new_links[k] = Index(total, tags="Link,l={}".format(k))

    tensors = []
    for i in range(1, n + 1):
        Ts = [c.A(i) for c in chains]
        phys = tuple(ind for ind in Ts[0].inds if ind.hastags("Site"))
        phys_set = set(phys)
        for T in Ts[1:]:
            if set(ind for ind in T.inds if ind.hastags("Site")) != phys_set:
                raise ValueError("sum_many: different index structure at site {}".format(i))

        links_l = [_link_at(c, i, i - 1) for c in chains]
        links_r = [_link_at(c, i, i + 1) for c in chains]

        new_left = new_links.get(i - 1)
        new_right = new_links.get(i)
        phys_shape = tuple(p.dim for p in phys)
        shape = (((new_left.dim,) if new_left else ())
                 + phys_shape
                 + ((new_right.dim,) if new_right else ()))
        combined = bk.zeros_for(shape, [T.array for T in Ts])

        left_off = 0
        right_off = 0
        for T, la, ra in zip(Ts, links_l, links_r):
            order = ([la] if la else []) + list(phys) + ([ra] if ra else [])
            arr = T.transpose_to(order)
            left_dim = la.dim if la else 0
            right_dim = ra.dim if ra else 0
            idx = []
            if new_left:
                idx.append(slice(left_off, left_off + left_dim))
            idx += [slice(None)] * len(phys)
            if new_right:
                idx.append(slice(right_off, right_off + right_dim))
            if not new_left and not new_right:
                # one site: no bond to place the operands along, so the sum
                # is the sum of the tensors (setblock would keep the last)
                combined = combined + arr
                continue
            # setblock, not `combined[...] = arr`: JAX arrays are immutable,
            # so this returns a new array rather than mutating in place.
            combined = bk.setblock(combined, tuple(idx), arr)
            left_off += left_dim
            right_off += right_dim

        inds = (([new_left] if new_left else []) + list(phys)
                + ([new_right] if new_right else []))
        tensors.append(ITensor(tuple(inds), combined))

    cls = type(chains[0])
    result = cls(tensors)
    result.center = n
    if cutoff or maxdim is not None:
        # The block-diagonal concatenation above is in no canonical form at
        # all, so a *truncating* left-to-right sweep straight off it would
        # weigh each cut's singular values by whatever norm the untouched
        # right part carries instead of by the state's true Schmidt values,
        # and discard the wrong components. Right-canonicalize losslessly
        # first (cutoff=0/maxdim=None, gauge only), then truncate on the way
        # back -- the standard MPS compression recipe, and the same fix
        # _apply_chain() needs for the same reason; see its comment for the
        # measured symptom. Skipped entirely when nothing can be discarded
        # (cutoff=0 and no maxdim), where the single sweep is already an
        # exact canonicalization.
        result.position(1)
    result.position(n, cutoff=cutoff, maxdim=maxdim)
    return result


def sum_many_real(chains, **kwargs):
    """sum_many of MPS, run in float64 when every chain is real up to one
    common phase (_real_form), where the SVDs of the exact route take a
    third of the time. The result has complex arrays, as everywhere."""
    if bk.is_device():
        return sum_many(chains, **kwargs)
    real, top = [], None
    for c in chains:
        form = _real_form([c.A(i).array for i in range(1, c.length() + 1)])
        if form is None:
            return sum_many(chains, **kwargs)
        top = form[0] if top is None else top
        sign = form[0] * np.conj(top)
        if abs(np.imag(sign)) > REAL_TOL:
            return sum_many(chains, **kwargs)
        real.append((np.real(sign), form[1]))
    with bk.real_arithmetic():
        out = []
        for c, (sign, arrs) in zip(chains, real):
            r = c.copy()
            for i, a in enumerate(arrs, start=1):
                r.set_A(i, ITensor(c.A(i).inds, a * sign if i == 1 else a))
            r.center = c.center
            out.append(r)
        res = sum_many(out, **kwargs)
    return complex_copy_inplace(res) * complex(top)


def sum(A, B, cutoff=0.0, maxdim=None, method=None):
    """Direct sum of two MPS (or two MPO): the exact, standard MPS/MPO
    addition construction (concatenation at the boundaries, block-diagonal
    in the link spaces at interior sites), followed by one truncating
    left-to-right SVD sweep down to cutoff/maxdim. A thin 2-operand
    wrapper around sum_many(), which says what `method` does; None takes
    the module default SUM_METHOD."""
    return sum_many([A, B], cutoff=cutoff, maxdim=maxdim, method=method)


def _apply_chain(K, X, out_cls, cutoff=0.0, maxdim=None):
    """Shared implementation of applyMPO (X=MPS, out_cls=MPS) and nmultMPO
    (X=MPO, out_cls=MPO): a single left-to-right sweep that contracts K
    against X one site at a time (whatever physical legs match,
    auto-contract per ITensor.__mul__) and splits each cut before moving
    on, carrying the remainder -- `leftover`, with legs (new bond, K's own
    right link, X's own right link) -- forward into the next site's
    contraction. That sweep is *exact* -- it truncates nothing, and uses a
    QR rather than an SVD since no singular values are wanted -- and the
    caller's cutoff/maxdim are then enforced by one truncating
    right-to-left sweep over the finished chain.

    Truncating inside the sweep instead -- the "zip-up" of Stoudenmire &
    White, New J. Phys. 12, 055026 (2010), §3.2, which is what this
    function used to do -- is *not* equivalent, and the difference is not
    a tolerance. At cut i the left side of the SVD is orthonormal (it is
    the previous U), but the right side is the not-yet-contracted product
    of K's and X's remaining tensors, and that product is NOT
    right-orthogonal even when K and X separately are: MPO/MPS
    right-canonicity gives sum_{s,s',aR} K K* = delta_{aL aL'}, whereas
    the product needs the finer sum_{s',aR} K K* = delta_{aL aL'}
    delta_{s s2}, which nothing supplies. So the singular values of
    `piece` are not the Schmidt values of the exact product, and dropping
    the smallest of them is not the 2-norm-optimal truncation. Measured
    (2026-09 audit, finding 13): applying an 8-site Heisenberg H to its
    own ground state, whose exact H|psi> has Schmidt rank [2,4,8,16,8,4,2]
    -- so maxdim=16 discards literally nothing, the 17th singular value
    being 0.0 at every bond -- the zip-up still lost 9.4e-05 in 2-norm,
    against 1.6e-14 at maxdim=32. Downstream that is a
    gs_energy_fluctuation() of 5.1e-05 on a state that is an eigenstate,
    i.e. a user watching that number to tune maxm is reading the
    application error, not the state's.

    The exact sweep costs more (its cut dimensions run up to
    dim(K-link)*dim(X-link) rather than maxdim), and that is the price of
    the truncation meaning what it says. Measured end to end on a KPM
    dynamical correlator (12 sites, maxm=kpmmaxm=30: 1.30s -> 1.82s; 16
    sites, maxm=kpmmaxm=60: 9.9s -> 13.5s), i.e. ~1.4x, of which the QR
    (rather than a second SVD) in the exact sweep buys back a factor of
    ~2. The final sweep is skipped entirely when there is nothing to
    enforce (cutoff=0 and no maxdim), where the exact sweep already *is*
    the whole answer -- note that in that case the result keeps QR-sized
    bonds rather than rank-revealed ones, an identical operator stored
    slightly more loosely. Two callers rely on that path: implicit.py's
    _residual, and chain.py's _energy_fluctuation, which reads the norm
    off the centre the skipped sweep leaves on the last site.

    This differs from the textbook-simplest approach (contract K.A(i)*X.A(i)
    at *every* site first, mechanically fusing each site's K-link and X-link
    into one combined dim(K-link)*dim(X-link) Link index, only *then*
    running one truncating sweep over the whole chain) only in when the
    left side of that fused index gets collapsed back down to
    cutoff/maxdim -- both reach the same fixed point (a left-to-right
    canonical sweep absorbs the compressed remainder of site i into site
    i+1 before site i+1 is ever finalized either way), but the
    every-site-first approach pays to build a (dim(K-link)*dim(X-link),
    phys, dim(K-link)*dim(X-link)) tensor at *every* site via a full
    tensordot, including sites whose left side is about to be collapsed
    from a full dim(K-link)*dim(X-link) back down to at most maxdim by the
    very next SVD -- confirmed directly, that discarded left-side
    tensordot work was ~15-20% of this function's total time on a
    representative KPM dynamical-correlator profile (8-site chain,
    maxm=kpmmaxm=30). Interleaving construction with truncation instead
    means every site's own contraction only ever touches an already-
    truncated (<=maxdim) left side, never a fused-but-about-to-be-
    discarded one.
    """
    # Right-canonicalize both inputs before the left-to-right sweep. This
    # keeps the sweep's cut dimensions honest (an SVD at cutoff=0 drops
    # only genuinely-zero singular values when the right side carries no
    # spurious norm of its own) and it is the canonicalization the
    # zip-up algorithm assumes (Stoudenmire & White, New J. Phys. 12,
    # 055026 (2010), §3.2). It was originally added because, without it,
    # applying a Heisenberg (H - E0 - omega) MPO to an MPS on a 10-site
    # chain -- bond dimension 32, far *below* maxdim 60, so maxdim never
    # even bound -- made <Hb|Hb> and <b|H^2 b> disagree by 0.86%
    # (0.0018381 vs 0.0018222) where the compiled ITensor backends agree
    # to 1e-15, and left cvm.py's conjugate gradient stalling at a
    # residual of ~7e-2 on itensor_version="python" (against ~9e-6 on
    # itensor_version 2 and 3) with a visibly wrong spectrum. The comment
    # here used to go further and claim that this made the per-cut
    # truncation *optimal* ("sum (K†K) (x) (X†X) = I (x) I"); it does not
    # -- see this function's docstring for why the product of two
    # right-canonical chains is not itself right-canonical, and for the
    # measurement that finally pinned it. That is why the sweep below no
    # longer truncates at all.
    #
    # Done in place rather than on copies: position() with the default
    # cutoff=0/maxdim=None is lossless and only changes the gauge, so the
    # represented state/operator is unchanged, and mutating in place means a
    # reused operator (cvm.py applies the same Hshift hundreds of times) pays
    # for it once -- every later call finds center==1 and both while loops in
    # position() are no-ops.
    for chain in (K, X):
        if chain.center is None:
            chain.center = chain.length()
        if chain.center != 1:
            chain.position(1)

    n = K.length()
    tensors = []
    leftover = None  # (bond, K's right link, X's right link) from the previous site, or None at site 1
    for i in range(1, n + 1):
        Kt, Xt = K.A(i), X.A(i)
        if leftover is not None:
            piece = leftover * Kt
            piece = piece * Xt
        else:
            piece = Kt * Xt
        kR, xR = _link_at(K, i, i + 1), _link_at(X, i, i + 1)
        if kR is None and xR is None:  # last site: nothing left to split off
            tensors.append(piece)
            break
        right_links = set(l for l in (kR, xR) if l is not None)
        left_inds = [ind for ind in piece.inds if ind not in right_links]
        # Exact split: cutoff/maxdim are deliberately NOT applied here,
        # they are enforced by the right-to-left sweep below instead (see
        # this function's docstring). QR rather than an untruncated SVD
        # since nothing here looks at the singular values -- same split,
        # about half the FLOPs, see svd.py's qr_split().
        Q, C, _bond = qr_split(piece, left_inds, orthonormal="left")
        tensors.append(Q)
        leftover = C

    result = out_cls(tensors)
    result.center = n
    if maxdim is not None or cutoff > 0.0:
        # Sites 1..n-1 are the U's of the sweep above, i.e. left-orthogonal,
        # so at every cut of this right-to-left sweep the left environment
        # is an isometry and the right one is already right-orthogonal from
        # the part of the sweep that has run -- which is exactly the gauge
        # in which discarding the smallest singular values IS the optimal
        # 2-norm truncation. Same recipe (and same reason) as sum_many()'s
        # own position(1)-then-position(n) above.
        result.position(1, cutoff=cutoff, maxdim=maxdim)
    return result


def _relabel(T, mapping):
    """T with every index that is a key of `mapping` replaced by its
    value, same data. Index equality includes the prime level, so a map
    keyed on an unprimed leg leaves its primed partner alone."""
    return ITensor(tuple(mapping.get(ind, ind) for ind in T.inds), T.array)


# Which implementation _apply_densitymatrix runs, read at call time:
# "arrays" (_apply_densitymatrix_arrays, the default since 2026-12-06) or
# "itensor" (_apply_densitymatrix_itensor, the reference it is tested
# against). Both form the same truncation of the same product.
DENSITYMATRIX_KERNEL = "arrays"


def _apply_densitymatrix(K, x, cutoff=0.0, maxdim=None):
    """K (MPO) applied to x (MPS) by the density-matrix algorithm; see
    _apply_densitymatrix_itensor for the algorithm and its limits, and
    _apply_densitymatrix_arrays for the kernel that runs by default."""
    if DENSITYMATRIX_KERNEL == "arrays":
        return _apply_densitymatrix_arrays(K, x, cutoff=cutoff, maxdim=maxdim)
    if DENSITYMATRIX_KERNEL == "itensor":
        return _apply_densitymatrix_itensor(K, x, cutoff=cutoff, maxdim=maxdim)
    raise ValueError("_apply_densitymatrix: unknown kernel %r (have: arrays, itensor)"
                     % (DENSITYMATRIX_KERNEL,))


def _apply_densitymatrix_legs(K, x):
    """The site tensors and the legs of K and x that both density-matrix
    kernels read: (Ks, xs, kl, xl, s_in, s_out), 0-based lists, with K's
    links made fresh when K and x share one."""
    n = K.length()
    Ks = [K.A(i) for i in range(1, n + 1)]
    xs = [x.A(i) for i in range(1, n + 1)]
    kl = [commonIndex(Ks[j], Ks[j + 1]) for j in range(n - 1)]
    xl = [commonIndex(xs[j], xs[j + 1]) for j in range(n - 1)]
    if any(l is None for l in kl + xl):
        raise ValueError("_apply_densitymatrix: every interior bond of K and "
                         "x needs a link")
    if set(kl) & set(xl):
        # A link shared by K and x would be contracted by K*x as if it
        # were a physical leg. Chains built separately never share one.
        Ks = _fresh_link_copy(K)
        kl = [commonIndex(Ks[j], Ks[j + 1]) for j in range(n - 1)]
    s_in = [commonIndex(Ks[j], xs[j], "Site") for j in range(n)]
    if any(s is None for s in s_in):
        raise ValueError("_apply_densitymatrix: K and x share no site index "
                         "at some site")
    s_out = [next(ind for ind in Ks[j].inds
                  if ind.hastags("Site") and ind != s_in[j])
             for j in range(n)]
    return Ks, xs, kl, xl, s_in, s_out


def _apply_densitymatrix_arrays(K, x, cutoff=0.0, maxdim=None):
    """The density-matrix apply of _apply_densitymatrix_itensor, the same
    environments, density matrices and carries, written on plain arrays
    in a fixed layout so that no large intermediate is ever transposed.

    Every site tensor is taken once into the layout x[a,s,b] (left link,
    site, right link) and K[k,o,s,r] (left link, out leg, in leg, right
    link), with a link of dimension 1 at the two ends, so the first and
    the last site are not special. The left environment of
    <x|K^dag K|x> is E[a,k,k',a'] (ket links, then bra links), and one
    site moves it by three matrix products:

        T1[b,(s k k'),a'] = x^T E                 d w^2 chi^3
        T2[b,(r r' s'),a'] = Q^T T1, batched over b   d^2 w^4 chi^2
        E'[(b r r'),b'] = T2 conj(x)              d w^2 chi^3

    with Q[(s k k'),(r r' s')] = sum_o K[k,o,s,r] conj(K[k',o,s',r']),
    built once per site from K alone. The reference contracts K and then
    K^dag into the environment one at a time, and each of those small
    contractions transposed the whole chi^2 w^2 d intermediate first: on
    a 30-site Heisenberg chain at kpmmaxm=64 that line was 29% of a KPM
    correlator, at 23 GF/s against about 45 for the large products.

    The backward sweep keeps the carry as R[a,k,o,c] (left links, out
    leg, kept bond on the right), so the density matrix of site j is
    rho = R^T E conj(R) on ((o c),(o' c')), the same matrix in the same
    row order as the reference, and the carry moves left by
    R' = K (x (R conj(U))) with no transpose of a large tensor either.
    The result is the reference's state to rounding, except where a cut
    falls inside a degenerate multiplet of rho, where the two pick
    different members as any two roundings do. The site legs, the tags of
    the new links and the gauge (center 1) are the reference's.

    Everything is an array of backend.xp(): transposes and reshapes of
    small tensors, matmul and einsum, no write in place, and only the
    spectrum of rho goes to the host, so this runs on the JAX backend.
    The dtype follows the inputs, so a real K and a real x stay float64
    inside real_arithmetic()."""
    n = K.length()
    if x.length() != n:
        raise ValueError("_apply_densitymatrix: MPO has %d sites, MPS has %d"
                         % (n, x.length()))
    if n == 1:
        return _apply_densitymatrix_itensor(K, x, cutoff=cutoff, maxdim=maxdim)
    Ks, xs, kl, xl, s_in, s_out = _apply_densitymatrix_legs(K, x)
    xp = bk.xp()

    X, W = [], []
    for j in range(n):
        left_x = [xl[j - 1]] if j > 0 else []
        right_x = [xl[j]] if j < n - 1 else []
        a = xl[j - 1].dim if j > 0 else 1
        b = xl[j].dim if j < n - 1 else 1
        X.append(xs[j].transpose_to(left_x + [s_in[j]] + right_x)
                 .reshape(a, s_in[j].dim, b))
        left_k = [kl[j - 1]] if j > 0 else []
        right_k = [kl[j]] if j < n - 1 else []
        k = kl[j - 1].dim if j > 0 else 1
        r = kl[j].dim if j < n - 1 else 1
        W.append(Ks[j].transpose_to(left_k + [s_out[j], s_in[j]] + right_k)
                 .reshape(k, s_out[j].dim, s_in[j].dim, r))

    # E[j]: sites 0..j, layout (a, k, k', a') on the right links of site j.
    E = []
    env = xp.ones((1, 1, 1, 1), dtype=X[0].dtype)
    for j in range(n - 1):
        Xj, Wj = X[j], W[j]
        a, d, b = Xj.shape
        k, o, _, r = Wj.shape
        Wc = xp.conj(Wj)
        Q = xp.einsum("kosr,lotq->sklrqt", Wj, Wc).reshape(d * k * k, r * r * d)
        Xt = Xj.transpose(0, 2, 1).reshape(a, b * d)           # (a, (b s))
        T1 = (Xt.T @ env.reshape(a, k * k * a)).reshape(b, d * k * k, a)
        T2 = xp.matmul(Q.T, T1)                                 # (b, (r r' s'), a')
        Xc = xp.conj(Xj).transpose(1, 0, 2).reshape(d * a, b)  # ((s' a'), b')
        env = (T2.reshape(b * r * r, d * a) @ Xc).reshape(b, r, r, b)
        E.append(env)

    tensors = [None] * n
    P = xp.ones((1, 1, 1), dtype=X[0].dtype)  # (b, r, c): right carry
    b_ind = None                               # output bond on the right of site j
    for j in range(n - 1, 0, -1):
        Xj, Wj = X[j], W[j]
        a, d, b = Xj.shape
        k, o, _, r = Wj.shape
        c = P.shape[2]
        r1 = (Xj.reshape(a * d, b) @ P.reshape(b, r * c)).reshape(a, d * r, c)
        R = xp.matmul(Wj.reshape(k * o, d * r), r1)           # (a, (k o), c)
        R2 = R.reshape(a * k, o * c)
        Rc = xp.conj(R).reshape(a, k, o * c).transpose(1, 0, 2).reshape(k * a, o * c)
        envj = E[j - 1]
        M = envj.reshape(a * k, k * a) @ Rc                    # ((a k), (o' c'))
        mat = R2.T @ M                                         # ((o c), (o' c'))
        mat = 0.5 * (mat + mat.conj().T)
        cap = a * k
        if maxdim:
            cap = min(cap, int(maxdim))
        U, keep = _pad_kept(*eigh_truncate(mat, cutoff, cap))
        bnew = Index(keep, tags="Link,l={}".format(j))
        if b_ind is None:
            tensors[j] = ITensor((bnew, s_out[j]), U.T.reshape(keep, o))
        else:
            tensors[j] = ITensor((bnew, s_out[j], b_ind), U.T.reshape(keep, o, c))
        P = (R2 @ xp.conj(U)).reshape(a, k, keep)              # (b, r, c) of site j-1
        b_ind = bnew

    Xj, Wj = X[0], W[0]
    a, d, b = Xj.shape
    k, o, _, r = Wj.shape
    c = P.shape[2]
    r1 = (Xj.reshape(a * d, b) @ P.reshape(b, r * c)).reshape(a, d * r, c)
    R = xp.matmul(Wj.reshape(k * o, d * r), r1)               # (1, (1 o), c)
    tensors[0] = ITensor((s_out[0], b_ind), R.reshape(o, c))
    out = MPS(tensors)
    out.center = 1
    return out


def _apply_densitymatrix_itensor(K, x, cutoff=0.0, maxdim=None):
    """K (MPO) applied to x (MPS) by the density-matrix algorithm of
    Stoudenmire and White, New J. Phys. 12, 055026 (2010), the default of
    ITensorMPS.jl's apply(A, psi; alg="densitymatrix"), whose mpo.jl this
    follows. Same output convention as applyMPO: the physical legs of the
    result are K's primed out legs.

    First the exact left environments E_j of <x|K^dag K|x> over sites
    1..j. Then a sweep from the right end: at site j the carry R (the
    product on sites j..n, already projected on the basis kept to the
    right of j) and E_{j-1} give the reduced density matrix rho of the
    product on (s'_j, right bond). Its leading eigenvectors, kept by
    svd.eigh_truncate's usual cutoff/maxdim rule (the eigenvalues are the
    squared singular values, so the rule is the same), become the new
    right-orthogonal site tensor, and R moves one site left. Site 1 takes
    the remainder: the result has center 1 and the norm of the projected
    product, not normalized.

    These eigenvectors are the right Schmidt vectors of the same partially
    projected product that _apply_chain's truncating SVD sweep keeps at
    the same bond. So the two methods give the same state, up to roundoff
    and to the choice inside a degenerate multiplet at a cut; this is not
    the zip-up of _apply_chain's docstring. What changes is the cost: the
    product never exists at bond dimension chi_K*chi_x, and a site costs
    about O(d chi_x^3 chi_K^2) against O(d (chi_K chi_x)^3), a factor of
    about chi_K less. The price is memory, n-1 environments of
    chi_x^2 chi_K^2 entries, and precision: rho's eigenvalues carry a
    roundoff of about eps ||K||^2 ||x||^2, so singular values below about
    1e-8 of ||K|| ||x|| are not resolved, which is not of the product's
    own scale when K|x> is small by cancellation. On an 8-site Heisenberg
    ground state held exactly, the variance ||(H-<H>)psi||^2 comes out
    4.5e-13 here against 2.05e-12 by the exact route
    (docs/development.md, section 4.5).

    The kept dimension at a bond is also capped by dim(x link)*dim(K link)
    on its left, the largest rank the product can have there. Inside that
    cap cutoff=0 still keeps the null directions of rho whose eigenvalue
    came out as positive roundoff, so near site 1, where the cap can exceed
    the Hilbert-space bound, the bonds can come out larger than the exact
    route's; the state is the same, and a cutoff of about 1e-14 or more
    removes them. K and x are not
    modified and need no canonical form, since the environments are exact
    in any gauge. Every step is an ITensor contraction or an eigh, so this
    runs on the JAX backend as it is; only rho's spectrum, O(chi), comes to
    the host. set_pad_bonds pads every bond with zero columns
    (_pad_kept), so under jit the shapes stay fixed."""
    n = K.length()
    if x.length() != n:
        raise ValueError("_apply_densitymatrix: MPO has %d sites, MPS has %d"
                         % (n, x.length()))
    Ks = [K.A(i) for i in range(1, n + 1)]
    xs = [x.A(i) for i in range(1, n + 1)]
    if n == 1:
        out = MPS([Ks[0] * xs[0]])
        out.center = 1
        return out

    # 0-based lists: kl[j], xl[j] are the links between sites j and j+1.
    kl = [commonIndex(Ks[j], Ks[j + 1]) for j in range(n - 1)]
    xl = [commonIndex(xs[j], xs[j + 1]) for j in range(n - 1)]
    if any(l is None for l in kl + xl):
        raise ValueError("_apply_densitymatrix: every interior bond of K and "
                         "x needs a link")
    if set(kl) & set(xl):
        # A link shared by K and x would be contracted by K*x as if it
        # were a physical leg. Chains built separately never share one.
        Ks = _fresh_link_copy(K)
        kl = [commonIndex(Ks[j], Ks[j + 1]) for j in range(n - 1)]
    s_in = [commonIndex(Ks[j], xs[j], "Site") for j in range(n)]
    if any(s is None for s in s_in):
        raise ValueError("_apply_densitymatrix: K and x share no site index "
                         "at some site")
    s_out = [next(ind for ind in Ks[j].inds
                  if ind.hastags("Site") and ind != s_in[j])
             for j in range(n)]

    # The bra layer of <x|K^dag K|x>: every link and every in-leg replaced
    # by a fresh copy. K's out leg s'_j is not in the map (it differs from
    # s_in[j] by its prime level), so the bra K still contracts with the
    # ket K through it.
    bra = {ind: ind.sim() for ind in kl + xl + s_in}

    # E[j]: sites 0..j, indices (xl[j], kl[j], bra kl[j], bra xl[j]).
    E = []
    env = None
    for j in range(n - 1):
        Kc = _t_dag(_relabel(Ks[j], bra))
        xc = _t_dag(_relabel(xs[j], bra))
        env = xs[j] if env is None else env * xs[j]
        env = ((env * Ks[j]) * Kc) * xc
        E.append(env)

    tensors = [None] * n
    R = xs[n - 1] * Ks[n - 1]  # (xl[n-2], s'_{n-1}, kl[n-2])
    b = None                   # output bond on the right of site j
    for j in range(n - 1, 0, -1):
        # R: (xl[j-1], kl[j-1], s'_j, b). Its bra copy Rc is R conjugated
        # with every index renamed, rather than a second contraction chain.
        rows = [s_out[j]] + ([b] if b is not None else [])
        cols = [ind.sim() for ind in rows]
        ren = {xl[j - 1]: bra[xl[j - 1]], kl[j - 1]: bra[kl[j - 1]]}
        ren.update(zip(rows, cols))
        Rc = _t_dag(_relabel(R, ren))
        rho = (E[j - 1] * R) * Rc  # (rows, cols)
        dims = tuple(ind.dim for ind in rows)
        D = int(np.prod(dims))
        mat = rho.transpose_to(rows + cols).reshape(D, D)
        mat = 0.5 * (mat + mat.conj().T)
        cap = xl[j - 1].dim * kl[j - 1].dim
        if maxdim:
            cap = min(cap, int(maxdim))
        U, keep = _pad_kept(*eigh_truncate(mat, cutoff, cap))
        # rho = Phi Phi^dag with Phi = R as a (rows, rest) matrix, so the
        # product is approximated by U U^dag Phi: the site tensor is U as
        # it is, on (new left bond, s'_j, b), and the carry is U^dag Phi.
        bnew = Index(keep, tags="Link,l={}".format(j))
        arr = U.reshape(dims + (keep,)).transpose((len(dims),) + tuple(range(len(dims))))
        B = ITensor((bnew,) + tuple(rows), arr)
        tensors[j] = B
        R = ((R * _t_dag(B)) * xs[j - 1]) * Ks[j - 1]  # (bnew, xl[j-2], kl[j-2], s'_{j-1})
        b = bnew
    tensors[0] = R
    out = MPS(tensors)
    out.center = 1
    return out


# Which algorithm applyMPO uses when the caller names none, read at call
# time: "exact" (_apply_chain) or "densitymatrix" (_apply_densitymatrix).
APPLY_METHOD = "densitymatrix"  # the author's pick of 2026-11-15


def applyMPO(K, x, x0=None, cutoff=0.0, maxdim=None, method=None, rng=None):
    """K (MPO) applied to x (MPS). The physical leg of the result is left
    *primed* (matching K's own "out" leg) -- callers noPrime() it back to a
    plain ket afterward, exactly like every apply_mpo() call site in
    mpscpp3/chain_session.h does.

    `method` picks the algorithm: "exact" is _apply_chain, the product
    formed exactly and then truncated by one SVD sweep; "densitymatrix"
    is _apply_densitymatrix, the same truncation at a cost lower by about
    the MPO bond dimension; "sketch" is sketched_sum of the one term, at a
    cost linear in it, as accurate as "exact" where nothing is cut and
    about 1.2 times further from the optimum where maxdim cuts. None takes the module default APPLY_METHOD,
    "densitymatrix" since 2026-11-15; any other name raises. `rng` is the
    generator of the sketch (sketched_sum); the other methods draw nothing.

    `x0` (an initial guess, used by real ITensor to seed an iterative
    variational "Fit" solve) is accepted for call-signature compatibility
    with chain_session.h's two applyMPO() overloads but is otherwise
    unused: both methods form the truncation of the exact product, in the
    basis that makes it optimal, so the result is bounded by cutoff/maxdim
    independently of x0 and ignoring it is correctness-preserving."""
    if method is None:
        method = APPLY_METHOD
    if method == "exact":
        return _apply_chain(K, x, MPS, cutoff=cutoff, maxdim=maxdim)
    if method == "densitymatrix":
        return _apply_densitymatrix(K, x, cutoff=cutoff, maxdim=maxdim)
    if method == "sketch":
        out = sketched_sum([(1.0, K, x)], cutoff=cutoff, maxdim=maxdim,
                           rng=rng)
        return out.prime("Site")    # the out legs of K
    raise ValueError("applyMPO: unknown method %r (have: exact, densitymatrix, "
                     "sketch)"
                     % (method,))


# How the sums with MPO-MPS products of KPM, NH-KPM and BiCGSTAB are
# truncated (Chain.set_compress_method)
COMPRESS_METHODS = ("auto", "deterministic", "sketch")
# From where one apply (the bond dimension of the MPO), one sum (the number
# of states) and one MPO product (the product of the two bond dimensions)
# take the sketch. The cost of the density matrices grows as the square of
# these numbers and the one of the sketch as the first power. 30 sites at
# bond dimension 128, one core (2026-12-17): an apply took 1.19 against
# 0.91 s at an MPO bond of 3, 2.6 against 1.2 at 5 and 14.2 against 2.3 at
# 11; a sum of 2, 3 and 4 states 0.70, 1.02 and 1.44 s against 0.74, 0.90
# and 1.05. On v3 the sum of 2 is faster too (chain_session.h).
SKETCH_APPLY_BOND = 3
SKETCH_SUM_STATES = 3
SKETCH_SUM_STATES_SECTOR = 4    # with the projection on the sector
SKETCH_PRODUCT_BOND = 100


def sketchable(terms):
    """Whether sketched_sum takes these terms: two sites or more, one site
    leg per MPS tensor and a link on every bond"""
    for _, K, x in terms:
        n = x.length()
        if n < 2 or not isinstance(x, MPS):
            return False
        for c in (x,) if K is None else (x, K):
            if any(_link_at(c, j, j + 1) is None for j in range(1, n)):
                return False
        if any(builtins.sum(i.hastags("Site") for i in x.A(j).inds) != 1
               for j in range(1, n + 1)):
            return False
    return True


def _mpo_arrays(K, x):
    """K in the layout w[k,o,s,r], s the leg shared with x"""
    Ks, _, kl, _, s_in, s_out = _apply_densitymatrix_legs(K, x)
    n, out = len(Ks), []
    for j in range(n):
        legs = (([kl[j - 1]] if j > 0 else []) + [s_out[j], s_in[j]]
                + ([kl[j]] if j < n - 1 else []))
        t = Ks[j].transpose_to(legs)
        out.append((t if bk.is_device() else np.ascontiguousarray(t))
                   .reshape(kl[j - 1].dim if j > 0 else 1, s_out[j].dim,
                            s_in[j].dim, kl[j].dim if j < n - 1 else 1))
    return out


def _mpo_arrays_cached(K, x):
    """_mpo_arrays(K, x), kept on K with its tensors and the site indices
    of x, so that a recursion of sums with one MPO converts it once (on a
    device each conversion is two dispatches per site)"""
    n = K.length()
    tensors = [K.A(i) for i in range(1, n + 1)]
    sites = [next(i for i in x.A(j).inds if i.hastags("Site"))
             for j in range(1, n + 1)]
    cache = getattr(K, "_sketch_w_cache", None)
    if (cache is not None and len(cache[0]) == n
            and all(a is b for a, b in zip(cache[0], tensors))
            and cache[1] == sites):
        return cache[2]
    out = _WArrays(_mpo_arrays(K, x))
    try:
        K._sketch_w_cache = (tensors, sites, out)
    except AttributeError:
        pass
    return out


def mpo_bond(K):
    """The largest bond dimension of an MPO"""
    return max(_bond_dims(K).values(), default=1)


def _mpo_layout(K):
    """(w, sites): the site arrays w[k,o,s,r] of an MPO with the legs
    (s, s') on each site, and the legs s; None when a site has others"""
    n, out, sites = K.length(), [], []
    for j in range(1, n + 1):
        t = K.A(j)
        legs = [i for i in t.inds if i.hastags("Site")]
        s = [i for i in legs if i.plev == 0]
        if len(legs) != 2 or len(s) != 1 or s[0].prime() not in legs:
            return None
        left = [_link_at(K, j - 1, j)] if j > 1 else []
        right = [_link_at(K, j, j + 1)] if j < n else []
        if None in left + right:
            return None
        a = t.transpose_to(left + [s[0].prime(), s[0]] + right)
        a = a if bk.is_device() else np.ascontiguousarray(a)
        out.append(a.reshape(left[0].dim if left else 1, s[0].dim, s[0].dim,
                             right[0].dim if right else 1))
        sites.append(s[0])
    return out, sites


def sketched_product(A, B, cutoff=0.0, maxdim=None, rng=None):
    """The MPO of A B, B acting first, by the sketch of sketch.py, at the
    cutoff and bond dimension of nmultMPO; None when A or B is not an MPO
    with one pair of legs (s, s') per site, the same for both. rng: a numpy
    Generator; None draws the same states in every call, as sketched_sum."""
    from . import sketch
    n = A.length()
    a, b = _mpo_layout(A), _mpo_layout(B)
    if n < 2 or a is None or b is None or a[1] != b[1]:
        return None
    rng = np.random.default_rng(0) if rng is None else rng
    real = [None if bk.is_device() else _real_mpo_form(c[0]) for c in (a, b)]
    phase, arrs = 1.0, (a[0], b[0])
    if None not in real:
        phase, arrs = real[0][0] * real[1][0], (real[0][1], real[1][1])
    out = sketch.compress_product(arrs[0], arrs[1], maxdim, cutoff, rng,
                                  xp=bk.xp())
    if phase != 1.0:
        out[n - 1] = out[n - 1] * phase
    links = [Index(out[j].shape[3], tags="Link,l={}".format(j + 1))
             for j in range(n - 1)]
    tensors = []
    for j, s in enumerate(a[1]):
        legs = (([links[j - 1]] if j > 0 else []) + [s.prime(), s]
                + ([links[j]] if j < n - 1 else []))
        tensors.append(ITensor(tuple(legs), bk.asarray(
            out[j].reshape([i.dim for i in legs]))))
    res = MPO(tensors)
    res.center = n
    return res


def _sketch_arrays(terms):
    """The terms of a sketched sum as site arrays, each state and MPO
    converted once, and the first guess of the bond dimension"""
    arrays, done = [], {}
    for c, K, x in terms:
        if id(x) not in done:
            done[id(x)] = [t if bk.is_device() else np.ascontiguousarray(t)
                           for t in _mps_arrays_lpr_device(x)]
        if K is not None and id(K) not in done:
            done[id(K)] = _mpo_arrays_cached(K, x)
        arrays.append((c, None if K is None else done[id(K)], done[id(x)]))
    guess = max(t.shape[2] for _, _, X in arrays for t in X)
    return arrays, int(np.ceil(1.2 * guess))


# The imaginary part read as rounding, relative to the largest entry
REAL_TOL = 1e-15


def _real_form(arrays):
    """(f, R) with arrays = f R, f a number of modulus one and R real
    (float64) site arrays, when every array is real up to a phase of its
    own; None otherwise. The solves return a real state in complex arrays,
    and a real sum takes a third of the time of a complex one."""
    out, phase = [], 1.0
    for t in arrays:
        if np.iscomplexobj(t):
            if np.any(t.imag):
                z = t.flat[int(np.argmax(np.abs(t)))]
                f = z / abs(z)
                r = t * np.conj(f)
                if np.max(np.abs(r.imag)) > REAL_TOL * abs(z):
                    return None
                phase, t = phase * f, r
            t = np.ascontiguousarray(t.real)
        out.append(t)
    return phase, out


def _real_mpo_form(arrays):
    """(f, R) of the MPO arrays w[k,o,s,r] as in _real_form, in a real gauge
    (task.real_mpo), since the arrays of a real operator hold the S_y S_y
    channels with imaginary entries. The answer is kept on
    the list of arrays (_WArrays)."""
    from .task import real_mpo
    got = getattr(arrays, "real", False)
    if got is False:
        got = real_mpo(arrays, tol=1e-13, cut=False, phased=True)
        if isinstance(arrays, _WArrays):
            arrays.real = got
    return got


class _WArrays(list):
    """The site arrays of an MPO, with their real form once it was asked
    for"""
    real = False


def _real_terms(arrays):
    """The terms (c, W, X) of _sketch_arrays in real arithmetic, and the
    phase that multiplies their sum; None when an MPO, a state or the ratio
    of two coefficients is complex"""
    done, out = {}, []
    for c, W, X in arrays:
        for a in (X,) if W is None else (X, W):
            if id(a) not in done:
                done[id(a)] = (_real_form if a is X else _real_mpo_form)(a)
                if done[id(a)] is None:
                    return None
        fx, X = done[id(X)]
        fw, W = (1.0, None) if W is None else done[id(W)]
        out.append((c * fx * fw, W, X))
    top = max((c for c, _, _ in out), key=abs)
    if top == 0:
        return out, 1.0
    phase = 1.0 if np.imag(top) == 0 else top / abs(top)
    cs = [c * np.conj(phase) for c, _, _ in out]
    if max(abs(np.imag(c)) for c in cs) > REAL_TOL * abs(top):
        return None
    return [(float(np.real(c)), W, X)
            for c, (_, W, X) in zip(cs, out)], phase


def sketched_sum(terms, cutoff=0.0, maxdim=None, rng=None):
    """sum_i c_i K_i|x_i> by a random sketch (sketch.py), in one
    truncation. terms: a list of (c, K, x), K an MPO or None for the
    identity. The physical legs of the result are those of x, unprimed, and
    its center is the last site. rng: a numpy Generator; None draws the
    same states in every call, so that the result is reproducible. A
    recursion of separate calls passes one generator over all of them
    (Chain.begin_sketch_stream): with None every step reuses one draw, and
    where maxdim cuts the error of the sketch is then correlated from step
    to step.

    It runs on the array backend in use."""
    from . import sketch
    rng = np.random.default_rng(0) if rng is None else rng
    arrays, guess = _sketch_arrays(terms)
    real = None if bk.is_device() else _real_terms(arrays)
    arrays, phase = (arrays, 1.0) if real is None else real
    out = sketch.compress_sum(arrays, maxdim, cutoff, rng, guess=guess,
                              xp=bk.xp())
    x = terms[0][2]
    n = x.length()
    if phase != 1.0:
        out[n - 1] = out[n - 1] * phase
    sites = [next(i for i in x.A(j).inds if i.hastags("Site"))
             for j in range(1, n + 1)]
    links = [Index(out[j].shape[2], tags="Link,l={}".format(j + 1))
             for j in range(n - 1)]
    tensors = []
    for j in range(n):
        legs = (([links[j - 1]] if j > 0 else []) + [sites[j]]
                + ([links[j]] if j < n - 1 else []))
        tensors.append(ITensor(tuple(legs), bk.asarray(
            out[j].reshape([i.dim for i in legs]))))
    res = MPS(tensors)
    res.center = n
    if bk.is_device():
        # Sites 1..n-1 of the sum are left-orthogonal, so <res|res> is the
        # weight of the last site; kept with the tensors for <x|x> of
        # overlap_matrix, which then needs no sweep (nhfilter.py reads the
        # norm of every Chebyshev vector)
        from .sketch import _call
        res._device_norm2 = (list(tensors), _call(_norm2)(out[n - 1]))
    return res


def _norm2(a):
    import jax.numpy as xp
    return xp.sum(xp.real(a * xp.conj(a)))


def _known_norm2(psi):
    """<psi|psi> of a sum on a device, from its last site, when its
    tensors are those the sum returned; None otherwise"""
    hint = getattr(psi, "_device_norm2", None)
    if hint is None or len(hint[0]) != psi.length():
        return None
    if any(a is not psi.A(i + 1) for i, a in enumerate(hint[0])):
        return None
    return hint[1]


def overlap_arrays(psi, conj=False):
    """The site arrays of psi for overlap_matrix, (chi_left, d, chi_right)
    on the array backend in use, conjugated for a bra"""
    xp = bk.xp()
    out = [t if bk.is_device() else np.ascontiguousarray(t)
           for t in _mps_arrays_lpr_device(psi)]
    return [xp.conj(t) for t in out] if conj else out


def overlap_mpo_arrays(K, x):
    """The site arrays of the MPO K for overlap_matrix: w[k,o,s,r] (s the
    leg shared with the ket x) as the matrix (k s, o r), with its shape"""
    out = _MPOArrays()
    for w in _mpo_arrays(K, x):
        k, o, s, r = w.shape
        out.append((w.transpose(0, 2, 1, 3).reshape(k * s, o * r),
                    (k, o, s, r)))
    return out


class _MPOArrays(list):
    """The list of overlap_mpo_arrays, which on a device also keeps its
    sites padded and stacked for the scan of _overlap_matrix_device"""
    uniform = None


def _overlap_pair(xp, B, X, W, dtype):
    """<b|x> or <b|K|x> from the conjugated bra arrays B, the ket arrays X
    and the MPO arrays W (None for the identity): one left environment,
    two or three matrix products per site"""
    if W is None:
        E = xp.ones((1, 1), dtype)
        for b, x in zip(B, X):
            bl, d, br = b.shape
            xl, _, xr = x.shape
            t = (E @ x.reshape(xl, d * xr)).reshape(bl * d, xr)
            E = b.reshape(bl * d, br).T @ t
        return E.reshape(())
    E = xp.ones((1, 1, 1), dtype)
    for b, (w, (k, o, s, r)), x in zip(B, W, X):
        bl, br = b.shape[0], b.shape[2]
        xl, xr = x.shape[0], x.shape[2]
        t = E.reshape(bl * k, xl) @ x.reshape(xl, s * xr)
        t = t.reshape(bl, k, s, xr).transpose(0, 3, 1, 2)
        t = t.reshape(bl * xr, k * s) @ w
        t = t.reshape(bl, xr, o, r).transpose(1, 3, 0, 2)
        t = t.reshape(xr * r, bl * o) @ b.reshape(bl * o, br)
        E = t.reshape(xr, r, br).transpose(2, 1, 0)
    return E.reshape(())


def _overlap_pair_square(xp, B, X, W, Wc, dtype):
    """<b|K^dagger K|x> = <K b|K x> from the conjugated bra arrays B, the
    ket arrays X, the MPO arrays W of overlap_mpo_arrays and Wc, the
    conjugated MPO as the matrix (k o, s r): two MPO layers in one left
    environment [bra, bra-side MPO, ket-side MPO, ket], no MPO of K^dagger K
    formed"""
    E = xp.ones((1, 1, 1, 1), dtype)
    for b, (w, (k, o, s, r)), wc, x in zip(B, W, Wc, X):
        bl, br = b.shape[0], b.shape[2]
        xl, xr = x.shape[0], x.shape[2]
        kb, kx = E.shape[1], E.shape[2]
        t = E.reshape(bl * kb * kx, xl) @ x.reshape(xl, s * xr)
        t = t.reshape(bl, kb, kx, s, xr).transpose(0, 1, 4, 2, 3)
        t = t.reshape(bl * kb * xr, kx * s) @ w
        t = t.reshape(bl, kb, xr, o, r).transpose(0, 2, 4, 1, 3)
        t = t.reshape(bl * xr * r, kb * o) @ wc
        t = t.reshape(bl, xr, r, s, r).transpose(1, 2, 4, 0, 3)
        t = t.reshape(xr * r * r, bl * s) @ b.reshape(bl * s, br)
        E = t.reshape(xr, r, r, br).transpose(3, 2, 1, 0)
    return E.reshape(())


def overlap_matrix(bras, kets, K=None, square=False):
    """The matrix <b_i|k_j>, or <b_i|K|k_j> with K an MPO, of every bra and
    ket on one site set, as a host array. bras: MPS, or their arrays from
    overlap_arrays(conj=True); kets: MPS, or overlap_arrays(); K: an MPO,
    or overlap_mpo_arrays(). Each pair is contracted on the site arrays,
    two or three matrix products per site, the same contraction as inner()
    without an ITensor per site, which cost 5 to 10 times the arithmetic at
    bond dimension 32 (the Rayleigh-Ritz of nhfilter.py). It runs on the
    array backend in use; only the matrix comes back to the host.

    square=True gives <b_i|K^dagger K|k_j> = <K b_i|K k_j> with the two
    MPO layers in one environment: the squared norms ||K y - t y||^2 of
    every combination y of the kets follow from it, <y|K|y> and <y|y>
    with nothing truncated (nhfilter.py's Ritz residuals).

    On a device every pair runs in one kernel per site
    (_overlap_matrix_device)."""
    if bk.is_device():
        return _overlap_matrix_device(bras, kets, K, square)
    xp = bk.xp()
    B = [b if isinstance(b, list) else overlap_arrays(b, conj=True)
         for b in bras]
    X = [x if isinstance(x, list) else overlap_arrays(x) for x in kets]
    W = K
    if K is not None and not isinstance(K, list):
        W = overlap_mpo_arrays(K, kets[0])
    if not B or not X:
        return np.zeros((len(B), len(X)), dtype=complex)
    dtype = np.result_type(B[0][0].dtype, X[0][0].dtype,
                           *([] if W is None else [W[0][0].dtype]))
    if square and bras is kets:
        # Hermitian: the upper triangle, the rest by conjugation
        Wc = [xp.conj(w.reshape(k, s, o, r).transpose(0, 2, 1, 3))
              .reshape(k * o, s * r) for w, (k, o, s, r) in W]
        m = len(X)
        pairs = [(i, j) for i in range(m) for j in range(i, m)]
        vals = [_overlap_pair_square(xp, B[i], X[j], W, Wc, dtype)
                for i, j in pairs]
        up = bk.to_host(xp.stack(vals))
        out = np.zeros((m, m), dtype=complex)
        for (i, j), v in zip(pairs, up):
            out[i, j] = v
            out[j, i] = np.conj(v)
        return out
    if square:
        Wc = [xp.conj(w.reshape(k, s, o, r).transpose(0, 2, 1, 3))
              .reshape(k * o, s * r) for w, (k, o, s, r) in W]
        vals = [_overlap_pair_square(xp, b, x, W, Wc, dtype)
                for b in B for x in X]
    else:
        vals = [_overlap_pair(xp, b, x, W, dtype) for b in B for x in X]
    out = bk.to_host(xp.stack(vals)).reshape(len(B), len(X))
    return out.astype(complex)


def _stacked(xp, arrays, conj):
    """The site arrays of one site of several states, padded with zeros to
    the largest bonds and stacked, conjugated for bras"""
    L = max(a.shape[0] for a in arrays)
    R = max(a.shape[2] for a in arrays)
    st = xp.stack([a if (a.shape[0], a.shape[2]) == (L, R)
                   else xp.pad(a, ((0, L - a.shape[0]), (0, 0),
                                   (0, R - a.shape[2]))) for a in arrays])
    return xp.conj(st) if conj else st


def _pairs_site(E, bras, kets, conj):
    """One site of <b_i|k_j> for every pair: E[i,j,b,a] -> E[i,j,d,c]"""
    import jax.numpy as xp
    B, X = _stacked(xp, bras, conj), _stacked(xp, kets, False)
    t = xp.einsum("ijba,jasc->ijbsc", E, X)
    return xp.einsum("ibsd,ijbsc->ijdc", B, t)


def _pairs_site_mpo(E, bras, w, kets, conj, shape):
    """One site of <b_i|K|k_j>: E[i,j,b,k,a], w as overlap_mpo_arrays"""
    import jax.numpy as xp
    k, o, s, r = shape
    W = w.reshape(k, s, o, r).transpose(0, 2, 1, 3)
    B, X = _stacked(xp, bras, conj), _stacked(xp, kets, False)
    t = xp.einsum("ijbka,jasc->ijbksc", E, X)
    t = xp.einsum("ijbksc,kosr->ijborc", t, W)
    return xp.einsum("ibod,ijborc->ijdrc", B, t)


def _pairs_site_square(E, bras, w, kets, conj, shape):
    """One site of <K b_i|K k_j>: E[i,j,b,p,q,a], p the MPO on the bra"""
    import jax.numpy as xp
    k, o, s, r = shape
    W = w.reshape(k, s, o, r).transpose(0, 2, 1, 3)
    B, X = _stacked(xp, bras, conj), _stacked(xp, kets, False)
    t = xp.einsum("ijbpqa,jasc->ijbpqsc", E, X)
    t = xp.einsum("ijbpqsc,qosr->ijbporc", t, W)
    t = xp.einsum("ijbporc,pote->ijbterc", t, xp.conj(W))
    return xp.einsum("ibtd,ijbterc->ijderc", B, t)


def _overlap_matrix_device(bras, kets, K, square):
    """overlap_matrix on a device: one kernel per site carries the left
    environments of every pair at once (each pair padded to the largest
    bonds of its site, which is exact), and only the matrix comes back.
    Against one kernel per pair and site, the dispatches drop by the
    number of pairs (21 to 36 in a Rayleigh-Ritz of nhfilter.py)."""
    import jax
    from .sketch import _call, count_bucket, zero_state
    if (K is None and len(bras) == 1 and len(kets) == 1
            and bras[0] is kets[0] and not isinstance(bras[0], list)):
        known = _known_norm2(bras[0])
        if known is not None:
            return np.array([[complex(np.asarray(known))]])
    if all(not isinstance(b, list) for b in bras):
        B, conj = [_mps_arrays_lpr_device(b) for b in bras], True
    else:
        B = [b if isinstance(b, list) else overlap_arrays(b, conj=True)
             for b in bras]
        conj = False
    X = [x if isinstance(x, list) else _mps_arrays_lpr_device(x)
         for x in kets]
    if not B or not X:
        return np.zeros((len(B), len(X)), dtype=complex)
    W = K
    if K is not None and not isinstance(K, list):
        W = overlap_mpo_arrays(K, kets[0])
    dtype = np.result_type(B[0][0].dtype, X[0][0].dtype,
                           *([] if W is None else [W[0][0].dtype]))
    nb, nk, n = len(B), len(X), len(X[0])
    if (OVERLAP_SCAN and conj and all(not isinstance(x, list) for x in kets)
            and len({x.shape[1] for x in X[0]}) == 1):
        out = _overlap_scan(bras, B, kets, X, W, square, dtype)
        if square and bras is kets:
            out = np.triu(out) + np.triu(out, 1).conj().T
        return out
    # zero states up to a few counts, so that the kernels compile for few
    zeros = [zero_state(x.shape[1], dtype) for x in X[0]]
    B = B + [zeros] * (count_bucket(nb) - nb)
    X = X + [zeros] * (count_bucket(nk) - nk)
    if W is None:
        E = jax.device_put(np.ones((len(B), len(X), 1, 1), dtype))
        site = _call(_pairs_site, (3,))
        for j in range(n):
            E = site(E, tuple(b[j] for b in B), tuple(x[j] for x in X), conj)
    else:
        legs = 3 if square else 2
        E = jax.device_put(np.ones((len(B), len(X)) + (1,) * (legs + 1),
                                   dtype))
        site = _call(_pairs_site_square if square else _pairs_site_mpo,
                     (4, 5))
        for j in range(n):
            w, shape = W[j]
            E = site(E, tuple(b[j] for b in B), w, tuple(x[j] for x in X),
                     conj, tuple(int(v) for v in shape))
    out = np.asarray(bk.to_host(E)).reshape(len(B), len(X))[:nb, :nk]
    out = out.astype(complex)
    if square and bras is kets:
        # Hermitian: the upper triangle, the rest by conjugation, as on the
        # host
        out = np.triu(out) + np.triu(out, 1).conj().T
    return out


# On a chain of one site dimension the pairs run in one kernel per matrix:
# every state padded once to one bond dimension D and stacked over the
# sites (kept on the MPS), and a lax.scan over the sites. The kernel then
# compiles per count of states and D only, where the kernel per site
# compiled per shape of every site near the ends (700 of 3074 programs of
# a cold solve at 30 sites, maxm 64), and one call replaces one per site.
# The ends do the arithmetic of the bulk, which costs little beyond a few
# sites.
OVERLAP_SCAN = True


def _uniform_stack(psi, arrays, D):
    """The site arrays of psi padded with zeros to (D, d, D) and stacked,
    (n, D, d, D), kept on psi with its tensors"""
    import jax.numpy as xp
    n = len(arrays)
    tensors = [psi.A(i) for i in range(1, n + 1)]
    cache = getattr(psi, "_uniform_cache", None)
    if (cache is not None and cache[1] == D and len(cache[0]) == n
            and all(a is b for a, b in zip(cache[0], tensors))):
        return cache[2]
    st = xp.stack([a if a.shape == (D, a.shape[1], D) else
                   xp.pad(a, ((0, D - a.shape[0]), (0, 0),
                              (0, D - a.shape[2]))) for a in arrays])
    try:
        psi._uniform_cache = (tensors, D, st)
    except AttributeError:
        pass
    return st


def _uniform_mpo(W):
    """The MPO arrays of overlap_mpo_arrays as w[k,o,s,r] padded to one
    bond dimension and stacked, (n, K, o, s, K), kept on the list"""
    import jax.numpy as xp
    if getattr(W, "uniform", None) is not None:
        return W.uniform
    K = max(max(sh[0], sh[3]) for _, sh in W)
    st = xp.stack([
        xp.pad(m.reshape(k, s, o, r).transpose(0, 2, 1, 3),
               ((0, K - k), (0, 0), (0, 0), (0, K - r)))
        for m, (k, o, s, r) in W])
    if isinstance(W, _MPOArrays):
        W.uniform = st
    return st


def _scan_pairs(B, X, conj):
    """<b_i|k_j> by a scan over the sites of the stacks B, X (n, D, d, D)"""
    import jax
    import jax.numpy as xp
    B, X = xp.stack(B, axis=1), xp.stack(X, axis=1)
    B = xp.conj(B) if conj else B
    dt = xp.result_type(B.dtype, X.dtype)
    E = xp.zeros((B.shape[1], X.shape[1], B.shape[2], X.shape[2]), dt)
    E = E.at[:, :, 0, 0].set(1)

    def site(E, bx):
        b, x = bx
        t = xp.einsum("ijba,jasc->ijbsc", E, x)
        return xp.einsum("ibsd,ijbsc->ijdc", b, t), None
    return jax.lax.scan(site, E, (B, X))[0][:, :, 0, 0]


def _scan_pairs_mpo(B, W, X, conj):
    """<b_i|K|k_j> by a scan, W stacked by _uniform_mpo"""
    import jax
    import jax.numpy as xp
    B, X = xp.stack(B, axis=1), xp.stack(X, axis=1)
    B = xp.conj(B) if conj else B
    dt = xp.result_type(B.dtype, X.dtype, W.dtype)
    E = xp.zeros((B.shape[1], X.shape[1], B.shape[2], W.shape[1],
                  X.shape[2]), dt).at[:, :, 0, 0, 0].set(1)

    def site(E, bwx):
        b, w, x = bwx
        t = xp.einsum("ijbka,jasc->ijbksc", E, x)
        t = xp.einsum("ijbksc,kosr->ijborc", t, w)
        return xp.einsum("ibod,ijborc->ijdrc", b, t), None
    return jax.lax.scan(site, E, (B, W, X))[0][:, :, 0, 0, 0]


def _scan_pairs_square(B, W, X, conj):
    """<K b_i|K k_j> by a scan, W stacked by _uniform_mpo"""
    import jax
    import jax.numpy as xp
    B, X = xp.stack(B, axis=1), xp.stack(X, axis=1)
    B = xp.conj(B) if conj else B
    dt = xp.result_type(B.dtype, X.dtype, W.dtype)
    K = W.shape[1]
    E = xp.zeros((B.shape[1], X.shape[1], B.shape[2], K, K, X.shape[2]),
                 dt).at[:, :, 0, 0, 0, 0].set(1)

    def site(E, bwx):
        b, w, x = bwx
        t = xp.einsum("ijbpqa,jasc->ijbpqsc", E, x)
        t = xp.einsum("ijbpqsc,qosr->ijbporc", t, w)
        t = xp.einsum("ijbporc,pote->ijbterc", t, xp.conj(w))
        return xp.einsum("ibtd,ijbterc->ijderc", b, t), None
    return jax.lax.scan(site, E, (B, W, X))[0][:, :, 0, 0, 0, 0]


def _overlap_scan(bras, B, kets, X, W, square, dtype):
    """_overlap_matrix_device by one scan kernel: see OVERLAP_SCAN"""
    import jax
    from .sketch import _bucket, _call, count_bucket
    nb, nk, n = len(B), len(X), len(X[0])
    D = _bucket(max(max(a.shape[0], a.shape[2]) for arrs in B + X
                    for a in arrs))
    d = X[0][0].shape[1]
    Bs = [_uniform_stack(p, a, D) for p, a in zip(bras, B)]
    Xs = [_uniform_stack(p, a, D) for p, a in zip(kets, X)]
    key = (n, D, d, np.dtype(dtype).str)
    zero = _UNIFORM_ZEROS.get(key)
    if zero is None:
        zero = _UNIFORM_ZEROS[key] = jax.device_put(
            np.zeros((n, D, d, D), dtype))
    Bs = tuple(Bs + [zero] * (count_bucket(nb) - nb))
    Xs = tuple(Xs + [zero] * (count_bucket(nk) - nk))
    if W is None:
        E = _call(_scan_pairs, (2,))(Bs, Xs, True)
    else:
        f = _scan_pairs_square if square else _scan_pairs_mpo
        E = _call(f, (3,))(Bs, _uniform_mpo(W), Xs, True)
    return np.asarray(bk.to_host(E))[:nb, :nk].astype(complex)


_UNIFORM_ZEROS = {}


def sketched_sum_norms(terms, coef_lists, cutoff=0.0, maxdim=None):
    """The norm of a sum by the sketch of sketched_sum for each list of
    coefficients in coef_lists (one per term; the coefficients of the
    terms are not read), with the states and the MPOs converted once and
    the first sweep of the sketch run once for all lists
    (sketch.compress_sum_norms). The sketch starts at its largest size,
    that of maxdim, where sketched_sum starts at the bond dimension of the
    terms and doubles: the residuals of CLIK-MPS, the one caller, need
    more than the Krylov states hold, and the smaller sizes were drawn
    and thrown away. A host array; it runs on the array backend in use."""
    from . import sketch
    arrays, _ = _sketch_arrays(terms)
    return sketch.compress_sum_norms(arrays, coef_lists, maxdim, cutoff,
                                     seed=0, guess=None, xp=bk.xp())


def nmultMPO(A, B, cutoff=0.0, maxdim=None):
    """MPO composition. Callers are responsible for the same priming
    convention real ITensor's nmultMPO requires (see chain_session.h's
    mult_mpo(): call as nmultMPO(A, prime(B)), then mapPrime(result,2,1))
    -- this function only performs the contraction+compression, not the
    priming juggling, matching how mo_terms.h/chain_session.h keep that
    logic at the call site rather than inside the primitive."""
    return _apply_chain(A, B, MPO, cutoff=cutoff, maxdim=maxdim)


def randomMPS(sites, m, rng=None, real=False):
    """A random MPS at (at most) bond dimension m, immediately
    canonicalized (bond dimension capped by the smaller Hilbert space on
    either side of each cut, matching how an MPS's bond dimension is
    physically meaningless beyond that) and normalized. Mirrors
    mpscpp3/chain_session.h's default_mps(). `rng`, a numpy Generator,
    draws the entries from a caller's own stream; None keeps the global
    np.random stream every existing caller uses. real=True draws real
    entries (the start of a real solve, Chain.gs_energy); the tensors are
    then real with exact zero imaginary parts, float64 inside
    backend.real_arithmetic()."""
    n = sites.length()
    dims = [sites.dim(i) for i in range(1, n + 1)]

    left_cum = 1
    left_bounds = []
    for d in dims[:-1]:
        left_cum = min(left_cum * d, m)
        left_bounds.append(left_cum)
    right_cum = 1
    bond_dims = list(left_bounds)
    for k in range(n - 2, -1, -1):
        right_cum = min(right_cum * dims[k + 1], m)
        bond_dims[k] = min(bond_dims[k], right_cum)

    links = [Index(d, tags="Link,l={}".format(k + 1)) for k, d in enumerate(bond_dims)]
    tensors = []
    for i in range(n):
        phys = sites.si(i + 1)
        inds = []
        if i > 0:
            inds.append(links[i - 1])
        inds.append(phys)
        if i < n - 1:
            inds.append(links[i])
        shape = tuple(ind.dim for ind in inds)
        if real:
            arr = (np.random.randn(*shape) if rng is None
                   else rng.standard_normal(shape))
        elif rng is None:
            arr = np.random.randn(*shape) + 1j * np.random.randn(*shape)
        else:
            arr = rng.standard_normal(shape) + 1j * rng.standard_normal(shape)
        tensors.append(ITensor(tuple(inds), arr))

    mps = MPS(tensors)
    mps.center = 1
    # Lossless left-to-right sweep: exact canonicalization. The center is
    # brought back to unit norm after every step, which leaves the state
    # unchanged up to a scalar; without it the norm grows by about
    # sqrt(d*m) per site and overflows the double range near 300 sites at
    # m=128 (docs/audit_2026_11_15_hole_hunt.md, finding 4).
    for b in range(1, n):
        mps._shift_right(b)
        mps.center = b + 1
        T = mps.A(b + 1)
        nrm = float(bk.to_host(bk.xp().linalg.norm(T.array)))
        mps.set_A(b + 1, T * (1.0 / nrm))
    mps.normalize()
    return mps


def real_copy(chain):
    """A copy of an MPS or MPO with real (float64 inside
    backend.real_arithmetic()) site arrays when every imaginary part is
    exactly zero, None otherwise. Exact zeros only: a state that is real
    up to rounding or up to a phase stays on the complex route."""
    xp = bk.xp()
    arrs = []
    for i in range(1, chain.length() + 1):
        a = chain.A(i).array
        if xp.iscomplexobj(a):
            if bool(xp.any(a.imag != 0)):
                return None
            a = a.real
        arrs.append(a)
    out = chain.copy()
    for i, a in enumerate(arrs, start=1):
        out.set_A(i, ITensor(chain.A(i).inds, a))
    return out


def complex_copy_inplace(chain):
    """Make every site array of an MPS or MPO complex128 again, in place
    (the rest of the engine expects complex arrays). Returns chain."""
    xp = bk.xp()
    for i in range(1, chain.length() + 1):
        T = chain.A(i)
        if not xp.iscomplexobj(T.array):
            chain.set_A(i, ITensor(T.inds, T.array.astype(complex)))
    return chain
