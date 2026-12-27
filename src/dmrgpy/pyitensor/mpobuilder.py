"""to_mpo(): turns an AutoMPO (Phase 3) into an actual MPO (Phase 4) --
mirrors mo_terms.h's build_mpo()/toMPO(ampo,{"MaxDim",...,"Exact",false}).

How the MPO is built, and why it changed
----------------------------------------
The operator is assembled directly as a **finite-state machine** over the
partial products of the terms (`_automaton_mpo` below), the same shape
ITensor's own `toMPO(...,{"Exact",true})` produces, and then handed one
bidirectional truncating sweep so the caller's `cutoff`/`maxdim` are still
honoured exactly as before.

This replaced the original construction, which is worth recording because
its failure mode was counter-intuitive. That version built one exact,
trivial (bond dimension 1) MPO per HTerm and combined all T of them with
`mpsalgebra.sum_many()` -- one exact, K-way block-diagonal concatenation
(pure array placement, no SVD) followed by the same bidirectional
compression pass. The *final* bond dimension it reached was right (39 -> 5
on a nearest-neighbour Heisenberg chain at N=14, the well-known constant),
and the compression pass genuinely was needed to get there: concatenation
alone left bond dimension equal to the term count, and a one-directional
sweep didn't fix it either, because it only ever compresses relative to
the bonds already finalized to its left and cannot see that the "still
need to place every remaining identity" tail is the same redundant
structure repeated at every term. Sweeping both directions lets SVD see
the *global* redundancy. All of that was confirmed directly and all of it
is still true.

**The cost was the intermediate, not the answer.** The concatenated MPO
carries bond dimension ~T = 3(L-1) for a nearest-neighbour chain *before*
compression, so the compression sweep ran O(L) truncating SVDs on matrices
of size O(L): O(L^4) overall. Measured on an S=1/2 Heisenberg chain
(`maxm=30`, `nsweeps=15`, threads pinned), one `gs_energy(mode="DMRG")`
took 1.08 s at L=20, 8.29 s at L=40 and 239 s at L=100 -- i.e. ~L^3.7
where fixed maxm and fixed nsweeps should give ~L -- and at L=100 `to_mpo`
was 95% of the whole "ground state calculation", 76% of it inside
`svd._svd_truncated`. The DMRG itself was ~13 s and scaled linearly, i.e.
correctly. See docs/pip_install_and_pyitensor_performance_plan.md for the
full profile.

The automaton reaches the same minimal bond dimension without ever
building the O(L)-dimensional intermediate. The machine itself is O(L):
one bond at a time, with the compression sweep now running at the
*final*, O(1), bond dimension. Be precise about the total, though -- it is
O(L^2), not O(L), because every term is spelled out over all L sites and
there are O(L) terms. `_resolve_terms` keeps that cheap: it builds each
distinct site matrix once and shares it between the terms, where
`HTerm.resolve()` built one fresh matrix per site and term (14.4 s of a
22.4 s build at L=100 with 1/r^2 couplings, 1.05 s now).

The machine
-----------
Each term, once `_resolve_terms` has spelled it out as one matrix per
site (Jordan-Wigner F-strings included), occupies sites `[first,last]` --
the first and last site where that matrix is not the identity. Across a
bond it is therefore in one of three situations, which are exactly the
machine's states:

* **I** -- not started yet (identity everywhere to the left);
* **F** -- finished (identity everywhere to the right);
* one **partial** state per *distinct* left-partial product among the
  terms straddling this bond.

Sharing partial states between terms is what compresses: two terms with
the same matrices on sites 1..k share their state at bond k and branch
afterwards, which is why the nearest-neighbour Heisenberg chain comes out
at 2 + 3 = 5 and not at its term count. It creates no spurious paths --
sharing a state *means* the prefixes are identical, so following one
term's prefix into another's suffix just reproduces that other term.

Two rules make the bookkeeping correct rather than merely plausible:

* a term's **coefficient goes on its transition into F**, never earlier,
  so terms differing only by a coefficient still share every partial
  state;
* transitions into F **accumulate** (`+=`) while structural transitions
  are **assigned**. Two syntactically identical terms trace the very same
  path, so their coefficients must sum -- but their shared structural
  transitions must not be written twice. (The two kinds never target the
  same matrix entry: F is a column no structural transition writes, and
  no term's transition ever leaves the F row.)
"""

import math
from bisect import bisect_left

import numpy as np

from . import backend as bk
from .autompo import AutoMPO, HTerm
from .sites.base import is_fermionic

from .index import Index
from ..multioperatortk.canonical import is_diagonal
from .mpscontainer import MPO, _link_at
from .mpsalgebra import sum_many as _mps_sum_many
from .svd import qr_split
from .tensor import ITensor


def _term_to_mpo(term, sites):
    """One HTerm as an exact bond-dimension-1 MPO. No longer on the
    production path (see this module's docstring) -- kept because
    `_sum_of_term_mpos` below, the construction this module used to use,
    is an independent reference implementation to check the automaton
    against (tests/test_mpo_automaton_builder.py)."""
    n = sites.length()
    mats = term.resolve(sites)  # standard-convention (dim,dim) matrices, index 0 = site 1
    tensors = []
    prev_link = None
    for i in range(1, n + 1):
        s = sites.si(i)
        stored = mats[i - 1].T  # std (out,in) -> this engine's (in,out) storage convention
        left_link = prev_link
        right_link = Index(1, tags="Link,l={}".format(i)) if i < n else None

        inds = ([left_link] if left_link else []) + [s, s.prime(1)] + ([right_link] if right_link else [])
        shape = [1] if left_link else []
        shape += [s.dim, s.dim]
        if right_link:
            shape += [1]
        arr = stored.reshape(tuple(shape))
        tensors.append(ITensor(tuple(inds), arr))
        prev_link = right_link

    tensors[0] = tensors[0] * term.coef
    mpo = MPO(tensors)
    mpo.center = 1
    return mpo


def _sum_of_term_mpos(ampo, cutoff=0.0, maxdim=None):
    """The pre-automaton construction, kept as a reference implementation:
    one bond-dimension-1 MPO per term, block-diagonally concatenated. Its
    intermediate bond dimension is the term count, which is what made it
    O(L^4); `_automaton_mpo` is the production path now."""
    term_mpos = [_term_to_mpo(term, ampo.sites) for term in ampo.terms]
    return _mps_sum_many(term_mpos, cutoff=cutoff, maxdim=maxdim)


def _zero_mpo(sites):
    """The zero operator, as a trivial bond-dimension-1 MPO with an
    all-zero matrix at every site -- the mathematically sensible reading
    of "a sum of zero terms", needed because dmrgpy's own backend-agnostic
    code (e.g. algebra/arnolditk.py's Arnoldi orthogonalize(), which
    multiplies an MPS by `coefficient*multioperator.identity()`) can
    legitimately produce an empty AutoMPO whenever that coefficient gets
    filtered to (numerically) zero -- confirmed directly: a 2-site
    Spinful_Fermionic_Chain's very first Arnoldi orthogonalization step
    hit exactly this, since there's nothing yet to project out."""
    n = sites.length()
    tensors = []
    prev_link = None
    for i in range(1, n + 1):
        s = sites.si(i)
        left_link = prev_link
        right_link = Index(1, tags="Link,l={}".format(i)) if i < n else None
        inds = ([left_link] if left_link else []) + [s, s.prime(1)] + ([right_link] if right_link else [])
        shape = tuple(ind.dim for ind in inds)
        tensors.append(ITensor(tuple(inds), bk.zeros(shape)))
        prev_link = right_link
    mpo = MPO(tensors)
    mpo.center = 1
    return mpo


def _is_identity(mat):
    """Exact (bitwise) test, not a tolerance: every untouched site's matrix
    comes straight from `matrix("Id")`/a non-fermionic site's trivial "F",
    both of which are literally np.eye. A matrix that is only *numerically*
    the identity is simply treated as part of the term's support, which
    costs at most one extra automaton state and is then removed by the
    compression sweep -- conservative, never wrong."""
    return np.array_equal(mat, np.eye(mat.shape[0]))


def _term_spans(resolved):
    """(first,last) site of each term's non-identity support, 1-based.

    A term that resolves to a multiple of the identity everywhere (a bare
    coefficient, which arnolditk.py's orthogonalization really does
    produce) has no support at all; it is reported as (1,1) so it enters
    the machine as a single I->F transition at site 1, contributing
    coef*Id to the whole chain, which is exactly what it means.

    Note this deliberately reads the *resolved* matrices rather than
    `term.ops`: a term with an odd number of fermionic factors carries its
    Jordan-Wigner string all the way to the right end of the chain, so its
    support genuinely runs past its last named operator."""
    spans = []
    for mats in resolved:
        nz = [i for i, m in enumerate(mats) if not _is_identity(m)]
        spans.append((nz[0] + 1, nz[-1] + 1) if nz else (1, 1))
    return spans


def _resolve_terms(terms, sites):
    """What `[term.resolve(sites) for term in terms]` followed by
    `_term_spans` returns, the same matrices and the same spans, without
    building one matrix per site for every term.

    A resolved site matrix depends only on the site type, the names the
    term places on that site, and whether a trailing F closes the string
    there, so each one is built once per call, with its identity flag
    (`_is_identity`), and shared between the terms. Only the support of a
    term is resolved; an untouched site takes the plain Id, or the F of the
    string while the carried parity is odd, both filled by slices, and a
    string run enters the span through the sorted list of sites whose F is
    not the identity. The matrices are the same products of the same
    factors, so the machine built from them is the same to the bit. They
    are shared, so a caller must not write into them; `_automaton_mpo`
    only reads them. Measured on a long-range Heisenberg chain at L = 100
    (14850 terms), this part of the build went from 14.4 s to 1.05 s."""
    n = sites.length()
    types = [sites.site_type(k) for k in range(1, n + 1)]
    cache = {}

    def site_matrix(site_type, names, need_F):
        key = (site_type, names, need_F)
        found = cache.get(key)
        if found is None:
            mats = [site_type.matrix(nm).T for nm in names]
            if need_F:
                mats.append(site_type.matrix("F").T)
            combined = mats[0]
            for m in mats[1:]:
                combined = combined @ m
            found = (combined, bool(_is_identity(combined)))
            cache[key] = found
        return found

    plain = [site_matrix(t, ("Id",), False)[0] for t in types]
    string = [site_matrix(t, ("F",), False) for t in types]
    string_mats = [s[0] for s in string]
    string_nonid = [k for k in range(n) if not string[k][1]]  # 0-based, sorted

    resolved, spans = [], []
    for term in terms:
        by_site = {}
        for name, site in term.ops:
            # The same refusal as HTerm.resolve: an out-of-range site would
            # otherwise silently become the identity.
            if not (1 <= site <= n):
                raise IndexError(
                    "operator %r placed on site %d, outside the chain's "
                    "sites 1..%d"%(name,site,n))
            by_site.setdefault(site, []).append(name)
        out = plain[:]
        carry = False  # fermion parity carried in from sites < current
        first = last = None  # 0-based ends of the non-identity support
        prev = 0  # first 0-based site not yet written
        for site in sorted(by_site):
            k = site - 1
            if carry and k > prev:
                out[prev:k] = string_mats[prev:k]
                lo = bisect_left(string_nonid, prev)
                hi = bisect_left(string_nonid, k)
                if lo < hi:
                    if first is None:
                        first = string_nonid[lo]
                    last = string_nonid[hi - 1]
            names = by_site[site]
            is_site_fermionic = sum(1 for nm in names if is_fermionic(nm)) % 2 == 1
            mat, mat_is_id = site_matrix(types[k], tuple(names),
                                         carry != is_site_fermionic)
            out[k] = mat
            if not mat_is_id:
                if first is None:
                    first = k
                last = k
            carry = (carry != is_site_fermionic)
            prev = k + 1
        if carry and prev < n:
            out[prev:n] = string_mats[prev:n]
            lo = bisect_left(string_nonid, prev)
            hi = len(string_nonid)
            if lo < hi:
                if first is None:
                    first = string_nonid[lo]
                last = string_nonid[hi - 1]
        resolved.append(out)
        spans.append((first + 1, last + 1) if first is not None else (1, 1))
    return resolved, spans


def _automaton_mpo(ampo):
    """Build the MPO directly as the finite-state machine described in this
    module's docstring. Exact: no truncation happens here at all (the
    caller's cutoff/maxdim are applied afterwards, by to_mpo's sweep)."""
    sites = ampo.sites
    n = sites.length()
    terms = ampo.terms
    resolved, spans = _resolve_terms(terms, sites)

    if n == 1:
        # No bonds to run a machine over: the MPO is the one-site sum.
        s = sites.si(1)
        arr = np.zeros((s.dim, s.dim), dtype=complex)
        for term, mats in zip(terms, resolved):
            arr += term.coef * mats[0].T
        mpo = MPO((ITensor((s, s.prime(1)), arr),))
        mpo.center = 1
        return mpo

    state = [0] * len(terms)  # each term's row index at the previous bond
    row_dim = 1               # bond 0 carries the I state alone
    tensors = []
    prev_link = None
    for k in range(1, n + 1):
        s = sites.si(k)
        d = s.dim
        eye = np.eye(d)
        last_site = (k == n)
        # Column layout at bond k: I at 0 and F at 1, partials from 2 on --
        # except at the right edge, where only F survives.
        col_F = 0 if last_site else 1
        partial_cols = {}
        writes = []  # (row, col, standard-convention matrix, accumulate?)
        if not last_site:
            writes.append((0, 0, eye, False))        # I -> I: nothing started yet
        if k >= 2:
            writes.append((1, col_F, eye, False))    # F -> F: everything already placed
        for t, term in enumerate(terms):
            first, last = spans[t]
            if k < first or k > last:
                continue  # this term sits in I (or in F) and rides the channels above
            row = 0 if k == first else state[t]
            mat = resolved[t][k - 1]
            if k == last:
                writes.append((row, col_F, term.coef * mat, True))
            else:
                # The state is "which partial product got us here", so
                # the key is the incoming state plus this site's matrix.
                # Normalized to a contiguous complex buffer first: raw
                # .tobytes() is stride- and dtype-sensitive, so two equal
                # matrices stored differently would silently fail to share
                # a state (harmless -- a bigger MPO the sweep then
                # compresses -- but silently losing the whole point).
                key = (row, np.ascontiguousarray(mat, dtype=complex).tobytes())
                col = partial_cols.get(key)
                if col is None:
                    col = 2 + len(partial_cols)
                    partial_cols[key] = col
                writes.append((row, col, mat, False))
                state[t] = col
        col_dim = 1 if last_site else 2 + len(partial_cols)

        W = np.zeros((row_dim, d, d, col_dim), dtype=complex)
        for row, col, mat, accumulate in writes:
            # std (out,in) -> this engine's (in,out) storage convention,
            # exactly as _term_to_mpo does it
            if accumulate:
                W[row, :, :, col] += mat.T
            else:
                W[row, :, :, col] = mat.T

        left_link = prev_link
        right_link = None if last_site else Index(col_dim, tags="Link,l={}".format(k))
        inds = ([left_link] if left_link is not None else []) + [s, s.prime(1)] \
            + ([right_link] if right_link is not None else [])
        shape = ([row_dim] if left_link is not None else []) + [d, d] \
            + ([col_dim] if right_link is not None else [])
        tensors.append(ITensor(tuple(inds), W.reshape(tuple(shape))))
        prev_link = right_link
        row_dim = col_dim

    mpo = MPO(tensors)
    # Not canonical yet, and position() does not need it to be: an SVD
    # split is exact regardless of the tensor's prior gauge, so the sweep
    # to_mpo runs next canonicalizes as it goes (see _shift_right's
    # docstring in mpscontainer.py). _term_to_mpo has always done the same.
    mpo.center = 1
    return mpo


def _unit_scale_up(cmax):
    """mo_terms.h's unit_scale_up(): the power of two that brings a largest
    |coefficient| below 1 into [1,2), and exactly 1.0 otherwise."""
    if not cmax > 0.0 or cmax >= 1.0:
        return 1.0
    _, e = math.frexp(cmax)  # cmax in [2^(e-1),2^e), and e <= 0
    return math.ldexp(1.0, min(1 - e, 1000))


MPO_CUTOFF_FLOOR = 1e-28  # (1e-14)^2, as mo_terms.h

# A multi-site term below this fraction of the largest coefficient lowers
# the cutoff by its own square, whatever else crosses its bonds (as
# mo_terms.h's WEAK_TERM_TAU).
WEAK_TERM_TAU = 1e-5
# The terms that move something also lower the cutoff when they are below this
# fraction of the largest term (_moving_ratio). Above it nothing changes.
MOVING_TAU = 0.1
# A site operator above this norm (1 for the identity) makes _large_site_ratio
# count the terms with their norms. S = 2 has 2.6 for Sz^2.
LARGE_NORM = 4.0

# The Jordan-Wigner string names product2jw writes. Each is diagonal with
# entries +-1 on its site, so they commute and each squares to the identity.
_JW_STRINGS = ("F", "Fup", "Fdn")


def _span_start(ops):
    """The first site of a term for _bond_cutoff_factor: its leftmost site
    whose factors are not Jordan-Wigner strings cancelling in pairs (every
    name a string, each an even number of times), as mo_terms.h's
    bond_span_start(). product2jw dresses every fermionic factor with its
    own string from site 0, so a parity-even term carries F_k F_k = 1 on
    every site left of its leftmost fermion; read from its first listed
    site, every hopping and every spin term of a native spinful chain
    crossed every bond to its left (2026-11-21 audit, finding 19). An odd
    number of strings on a site is a real string, so a parity-odd term
    still starts where its string starts."""
    by_site = {}
    for name, i in ops:
        by_site.setdefault(i, []).append(name)
    for i in sorted(by_site):
        names = by_site[i]
        if not all(nm in _JW_STRINGS and names.count(nm) % 2 == 0
                   for nm in names):
            return i
    return min(by_site)  # every site cancels: the plain first site


def _bond_cutoff_factor(ampo):
    """mo_terms.h's bond_cutoff_factor(): m^2, with the terms merged by
    operator string first (this AutoMPO keeps duplicates, and a cancelling
    pair counts as what is left). m is the smaller of two numbers, both
    relative to the largest coefficient: the strongest coefficient crossing
    the weakest bond, and the weakest multi-site coefficient below
    WEAK_TERM_TAU (and above the 1e-14 every term below which is skipped).
    The return sweep of to_mpo cuts each bond relative to its own
    operator-Schmidt weight, of which the identity and the finished-term
    channels are O(1), so a weak term lost its channels: a Wilson hopping
    one bond above v3's depth floor, a weak link, a small H next to an
    O(1) term (2026-09-25 audit). The first number covers a bond held by
    weak terms only; the second a weak term on a bond an O(1) term also
    crosses, a weak link in a ring, a small XY part on an Ising chain, a
    chain jumped by a strong coupling (2026-11-21 audit, finding 18). A
    term crosses the bonds from its _span_start to its last site. The
    cutoff is lowered by this factor, floored at MPO_CUTOFF_FLOOR; 1.0
    when every crossed bond holds a term of the largest size and no term
    lies in the window, which keeps the build exactly as before."""
    merged = {}
    for t in ampo.terms:
        key = tuple(t.ops)
        merged[key] = merged.get(key, 0.0) + t.coef
    cmax = max((abs(c) for c in merged.values()), default=0.0)
    if not cmax > 0.0:
        return 1.0
    bmax = {}
    weak = 1.0
    for ops, c in merged.items():
        c = abs(c)
        if c <= 1e-14*cmax or len(ops) < 2:
            continue
        lo = _span_start(ops)
        hi = max(i for _, i in ops)
        if hi <= lo:
            continue  # one site: it crosses no bond
        for b in range(lo, hi):
            bmax[b] = max(bmax.get(b, 0.0), c)
        if c < WEAK_TERM_TAU*cmax:
            weak = min(weak, c/cmax)
    m = min([weak] + [v/cmax for v in bmax.values()]
            + [_moving_ratio(ampo, merged), _large_site_ratio(ampo, merged)])
    return m*m


def _site_matrix(site_type, names):
    """The product of the site operators names, the last one acting first"""
    mat = site_type.matrix(names[0]).T
    for name in names[1:]:
        mat = mat @ site_type.matrix(name).T
    return mat


def term_moves(sites, ops, cache):
    """Whether a product of site operators ((name, site), ...) moves something.
    The operators of one site count together: Cdag C is a density, and a
    charge penalty written with it took part in the scale of the terms that
    move, so the levels under P = 1e6 were up to 2e-4 off with no warning.
    cache is a dict that the caller keeps for the terms of one operator."""
    if all(is_diagonal(name) for name, _ in ops):
        return False
    by_site = {}
    for name, i in ops:
        by_site.setdefault(i, []).append(name)
    for i, names in by_site.items():
        if all(is_diagonal(name) for name in names):
            continue
        if len(names) == 1:
            return True
        key = (sites.site_type(i), tuple(names))
        if key not in cache:
            mat = _site_matrix(*key)
            cache[key] = bool(np.any(mat - np.diag(np.diag(mat))))
        if cache[key]:
            return True
    return False


def _matrix_norm(mat):
    """The Frobenius norm, 1 for the identity"""
    return float(np.linalg.norm(mat)/np.sqrt(mat.shape[0]))


def _large_site_ratio(ampo, merged):
    """The rules of _bond_cutoff_factor with every term counted with the norms
    of its site operators, for a chain with a site of more than four levels or
    an operator of norm above LARGE_NORM, and 1 for any other. X^6 on 40 levels
    has the norm 1e6 and a ground state of energy 1: next to it a coupling
    0.05 Sz_i Sz_j was cut out of the operator, and its coefficient alone does
    not tell. The terms on one site are summed first, since a power of X is
    written as many products, and they count too: a transverse field next to
    X^6 was cut in the same way."""
    sites = ampo.sites
    dims = [sites.dim(i) for i in range(1, sites.length() + 1)]
    if max(dims) <= 2:
        return 1.0
    onsite, cross, bonds, constant, cache = {}, [], {}, 0.0, {}
    for ops, c in merged.items():
        by_site = {}
        for name, i in ops:
            if name != "Id":
                by_site.setdefault(i, []).append(name)
        if not by_site:
            constant += c
            continue
        w = abs(c)
        for i, names in by_site.items():
            key = (sites.site_type(i), tuple(names))
            if key not in cache:
                mat = _site_matrix(*key)
                cache[key] = (mat, _matrix_norm(mat))
            w = w*cache[key][1]
        lo, hi = _span_start(ops), max(by_site)
        if hi <= lo:
            mat = cache[sites.site_type(hi), tuple(by_site[hi])][0]
            onsite[hi] = onsite.get(hi, 0.0) + c*mat
        else:
            cross.append(w)
            for b in range(lo, hi):
                bonds[b] = max(bonds.get(b, 0.0), w)
    if max(dims) <= 4 and not any(x > LARGE_NORM for _, x in cache.values()):
        return 1.0
    top = max([abs(constant)] + cross + [_matrix_norm(x) for x in onsite.values()])
    # the trace of a term on one site is a constant, and stays in the operator
    fields = [_matrix_norm(x - np.trace(x)/len(x)*np.eye(len(x)))
              for x in onsite.values()]
    low = [x for x in cross + fields if 1e-14*top < x < WEAK_TERM_TAU*top]
    low += [x for x in bonds.values() if 1e-14*top < x < MOVING_TAU*top]
    return min(low)/top if low else 1.0


def _moving_ratio(ampo, merged):
    """The strongest term that moves something between sites, relative to the
    largest term of H, when it is below MOVING_TAU, else 1. The return sweep
    cuts relative to the norm of the operator, and a diagonal term that no
    level feels, a penalty P (Sz-m)^2 or a high power of a boson number, sets
    that norm: at P = 1e4 the couplings of order 1 were cut at 1e-3. On sites
    of more than four levels a term counts with the norms of its site
    operators, which reach 2e5 for N^4 on 30 levels. When no term that moves
    something is of the size of the largest one, the weakest term on one site
    counts too: a transverse field of order 1 on sites that a penalty of 1e6
    leaves out was cut, 0.58 off in the energy of eight spins."""
    sites = ampo.sites
    n = sites.length()
    norms = max(sites.dim(i) for i in range(1, n + 1)) > 4
    cache = {}

    def norm(site, names):
        key = (sites.site_type(site), names)
        if key not in cache:
            cache[key] = _matrix_norm(_site_matrix(*key))
        return cache[key]
    moving, onsite, top, most, kinds = 0.0, [], 0.0, 0.0, {}
    for ops, c in merged.items():
        w = abs(c)
        if norms:
            by_site = {}
            for name, i in ops:
                by_site.setdefault(i, []).append(name)
            for i, names in by_site.items():
                w = w*norm(i, tuple(names))
        top = max(top, w)
        moves = term_moves(sites, ops, kinds)
        if moves:
            most = max(most, w)
        if len(ops) > 1 and max(i for _, i in ops) > _span_start(ops):
            if moves:
                moving = max(moving, w)
        elif any(x[0] != "Id" for x in ops):
            onsite.append(w)
    if most < MOVING_TAU*top:  # the fields too, each on its own site
        moving = min([x for x in onsite + [moving] if x > 1e-14*top],
                     default=0.0)
    return moving/top if 1e-14*top < moving < MOVING_TAU*top else 1.0


def _left_canonicalize(mpo):
    """Move the center of an MPO that is in no gauge from site 1 to its last
    site, exactly. The bases are those of a QR: no singular value is used
    here, and nothing is truncated."""
    n = mpo.length()
    for i in range(1, n):
        T, nxt = mpo.A(i), mpo.A(i + 1)
        link = _link_at(mpo, i, i + 1)
        Q, R, _ = qr_split(T, [ind for ind in T.inds if ind != link],
                           orthonormal="left")
        mpo.set_A(i, Q)
        mpo.set_A(i + 1, R * nxt)
    mpo.center = n
    return mpo


def to_mpo(ampo, cutoff=0.0, maxdim=None):
    if not ampo.terms:
        return _zero_mpo(ampo.sites)
    # Built at unit scale and scaled back, as v2/v3's to_mpo_unit() does.
    # The machine's identity channel carries O(1) entries whatever the
    # coefficients, and the sweeps below leave roundoff of order 1e-16 in
    # them, which is an absolute error: a Heisenberg chain written at
    # s=1e-7 came out 1e-9 off relative to itself and at s=2^-40 2.5e-4 off
    # (with numpy on OpenBLAS; MKL happened to round those entries to exact
    # zero). A power of two makes both scalings exact, and at a largest
    # coefficient of 1 or more nothing changes, byte for byte.
    up = _unit_scale_up(max(abs(t.coef) for t in ampo.terms))
    if up != 1.0:
        scaled = AutoMPO(ampo.sites)
        for t in ampo.terms:
            u = HTerm(t.coef*up)
            u.ops = list(t.ops)
            scaled.terms.append(u)
        result = to_mpo(scaled, cutoff=cutoff, maxdim=maxdim)
        c = result.center or 1
        result.set_A(c, result.A(c)*(1.0/up))
        return result
    result = _automaton_mpo(ampo)
    if result.length() > 1:
        # The machine is exact but not canonical and not truncated: this is
        # where the caller's cutoff/maxdim actually get applied, and where
        # any redundancy the partial-prefix sharing cannot see (suffix
        # sharing, linearly dependent channels) is squeezed out. Cheap now
        # that the incoming bond dimension is O(1) rather than O(T).
        #
        # The first sweep is exact and only the return sweep truncates. A
        # truncating sweep over the machine as built weighs each channel
        # from the left, where the identity channel is a string of
        # identities whose weight dominates even though it is dead at the
        # right boundary, so a relative cutoff of 1e-14 was measured against
        # it: a lone eps*Sz (discarded fraction eps^2/4) became the zero MPO
        # for eps <= 2e-7, and a Heisenberg chain written in units of 3e-7
        # was built 89 to 95 per cent wrong (2026-09-24c audit, finding
        # 13). After an exact left-canonicalizing sweep the return sweep
        # sees true operator-Schmidt values, in which a dead channel has
        # zero weight; the final bond dimension is unchanged. The exact
        # sweep needs only a basis, so it takes a QR, which is cheaper than
        # an SVD on the wide bonds of a long-range operator.
        f = _bond_cutoff_factor(ampo)
        if f < 1.0 and cutoff > 0.0:
            cutoff = min(cutoff, max(cutoff*f, MPO_CUTOFF_FLOOR))
        _left_canonicalize(result)
        result.position(1, cutoff=cutoff, maxdim=maxdim)
    return result
