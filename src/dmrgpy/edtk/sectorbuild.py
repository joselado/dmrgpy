"""The matrix of a MultiOperator inside a conserved sector, built on the
sector's basis states directly.

A conserved sector of an ED chain is a set of product basis states (the
charges are diagonal), so the matrix of an operator in the sector is the
block A[sel][:,sel] of its full-space matrix. Here that block is built
without the full-space matrix: every term c*F1@...@Fk is applied to the
sector's basis vectors as index arithmetic on the stored single-site
operators. A product-basis single-site operator has at most d stored
entries per column, so a term costs O(sector dimension x d^k) and no
intermediate of the size of the full space is formed.

The charge check cannot be done term by term: Sx[i]*Sx[j] alone changes
Sz, and only its sum with Sy[i]*Sy[j] conserves it. The entries that leave
the sector are accumulated over all terms, summed, and refused only when
what remains is above the relative threshold of
EDchain.sector_nonconserving. Two directions are checked: A on the
sector's columns must not leave the sector (B|gs> of a correlator), and
A^dagger on them must not leave it either, which is A not reaching the
sector's rows from outside (the A of <A G B>).
"""
import weakref
import numpy as np
import scipy.sparse as sparse
from .. import multioperator

_IDENTITY = object() # an identity factor, skipped
_factor_cache = dict() # id(matrix) -> (weakref, factor)

# Entries are reduced into sparse matrices every this many, so that the
# leaks of a large operator, about half of every Sx.Sx term before they
# cancel against Sy.Sy, never sit in memory all at once.
CHUNK = 2000000


class _Factor():
    """The stored entries of a square sparse matrix by columns, to apply
    it. A csc matrix is read in place; any other format is copied once and
    the copy lives as long as the matrix. Spins, MBFermion and the mixed
    chain store their single-site operators by columns; the boson chain
    stores Adag and N by rows, so a sector run keeps one copy of each."""
    def __init__(self,F):
        C = F.tocsc()
        self.cols = (C.indptr,C.indices,C.data)
    def rows(self):
        """The entries by rows with conjugated values, to apply the
        adjoint. Built for one call and not kept: a copy per factor for
        the life of the chain is what the column storage avoids."""
        ip,ix,dt = self.cols
        n = len(ip)-1
        R = sparse.csc_matrix((dt,ix,ip),shape=(n,n)).tocsr()
        return (R.indptr,R.indices,np.conjugate(R.data))


def _is_identity(F,n):
    """Whether the sparse matrix F is the identity, by its stored entries"""
    if F.format=="dia":
        return len(F.offsets)==1 and F.offsets[0]==0 \
            and F.data.shape[1]>=n and np.all(F.data[0,:n]==1)
    if F.format not in ("csc","csr") or F.nnz!=n: return False
    return np.array_equal(np.diff(F.indptr),np.ones(n,dtype=F.indptr.dtype)) \
        and np.array_equal(F.indices,np.arange(n)) and np.all(F.data==1)


def _factor(F,n):
    """The _Factor of F, _IDENTITY for an identity, None for anything that
    is not a sparse n x n matrix. Kept per matrix object, since a chain's
    single-site operators come back in every term."""
    if not sparse.issparse(F) or F.shape!=(n,n): return None
    key = id(F)
    got = _factor_cache.get(key)
    if got is not None and got[0]() is F: return got[1]
    f = _IDENTITY if _is_identity(F,n) else _Factor(F)
    try:
        ref = weakref.ref(F,lambda r,k=key: _factor_cache.pop(k,None))
    except TypeError: return f # cannot be kept, still usable
    _factor_cache[key] = (ref,f)
    return f


def _terms(MO,obj,n):
    """(coefficient, factors without identities) per term of MO, or None
    when a factor is not a sparse n x n matrix"""
    out = []
    for iop in multioperator._filter_small(MO.op):
        fs = []
        for t in iop[1:]:
            f = _factor(obj.get_operator(t[0],t[1]),n)
            if f is None: return None
            if f is not _IDENTITY: fs.append(f)
        out.append((complex(iop[0]),fs))
    return out


def _step(cur,src,val,arrays):
    """Apply one factor, given by its compressed arrays (indptr, indices,
    data) along the direction applied, to the entries (current basis
    state, source position, value)"""
    ip,ix,dt = arrays
    a = ip[cur]
    cnt = ip[cur+1]-a
    tot = int(cnt.sum())
    # the concatenated ranges a[k]..a[k]+cnt[k]-1, without a Python loop
    off = np.repeat(a-(np.cumsum(cnt)-cnt),cnt)
    k = np.arange(tot,dtype=off.dtype)+off
    val = np.repeat(val,cnt)*dt[k]
    keep = val!=0 # explicit zeros (the end of a spin ladder) add nothing
    return ix[k][keep],np.repeat(src,cnt)[keep],val[keep]


class _Sum():
    """A sparse matrix accumulated from (row, column, value) triples, with
    duplicates summed every CHUNK entries"""
    def __init__(self,shape):
        self.shape = shape
        self.parts = []
        self.size = 0
        self.total = None
    def add(self,r,c,v):
        if len(v)==0: return
        self.parts.append((r,c,v))
        self.size += len(v)
        if self.size>CHUNK: self._reduce()
    def _reduce(self):
        if not self.parts: return
        r = np.concatenate([p[0] for p in self.parts])
        c = np.concatenate([p[1] for p in self.parts])
        v = np.concatenate([p[2] for p in self.parts])
        self.parts,self.size = [],0
        M = sparse.coo_matrix((v,(r,c)),shape=self.shape).tocsr()
        self.total = M if self.total is None else self.total + M
    def result(self):
        self._reduce()
        if self.total is None:
            return sparse.csr_matrix(self.shape,dtype=np.complex128)
        return self.total


def _apply_terms(terms,cols,pos,adjoint,inside):
    """Apply every term (its adjoint with adjoint=True) to the sector's
    basis vectors cols. Entries that stay in the sector go to `inside`
    (row = sector position reached, column = source), when it is given;
    the ones that leave it are returned as a matrix with row = source
    position and column = the full-space basis state reached, so that no
    array of the size of the full space is allocated for them. Also
    returns the largest entry of a single term, before any sum over
    terms: the size that the rounding of those sums is relative to."""
    nsec = len(cols)
    D = len(pos)
    leak = _Sum((nsec,D))
    amax = 0.0
    rows = dict() # id(factor) -> adjoint arrays, for this call only
    for c,fs in terms:
        src = np.arange(nsec)
        cur = cols
        val = np.full(nsec,np.conjugate(c) if adjoint else c,
                      dtype=np.complex128)
        # A = c F1...Fk acts with Fk first; A^dagger = c* Fk^+...F1^+
        # acts with F1^+ first, and the columns of F^+ are the
        # conjugated rows of F
        seq = fs if adjoint else fs[::-1]
        for f in seq:
            if adjoint:
                if id(f) not in rows: rows[id(f)] = f.rows()
                arrays = rows[id(f)]
            else: arrays = f.cols
            cur,src,val = _step(cur,src,val,arrays)
        if len(val): amax = max(amax,float(np.max(np.abs(val))))
        p = pos[cur]
        ok = p>=0
        if inside is not None: inside.add(p[ok],src[ok],val[ok])
        out = ~ok
        leak.add(src[out],cur[out],val[out])
    return leak.result(),amax


def sector_positions(obj):
    """Position in the sector of every full-space basis state, -1 outside;
    kept on obj until its sector changes"""
    pos = getattr(obj,"_sector_pos",None)
    if pos is None:
        mask = obj._sector_mask
        dt = np.int32 if mask.shape[0]<2**31 else np.int64
        pos = np.full(mask.shape[0],-1,dtype=dt)
        sel = np.flatnonzero(mask)
        pos[sel] = np.arange(len(sel),dtype=dt)
        obj._sector_pos = pos
    return pos


def _leaking_charges(obj,leaks,cols,tol):
    """Names of the charges that the summed leaks change, above the
    absolute tol"""
    out = set()
    for L in leaks:
        M = L.tocoo()
        keep = np.abs(M.data)>tol
        if not np.any(keep): continue
        a = cols[np.asarray(M.row)[keep]] # the sector state
        b = np.asarray(M.col)[keep] # the state outside it
        for k in sorted(obj._sector_charge):
            q = obj._sector_charge[k]
            if np.any(np.abs(q[a]-q[b])>1e-9): out.add(k)
    return sorted(out)


def sector_matrix(obj,MO,tol=1e-10):
    """(matrix of MO in obj's sector as csr complex128, names of the charges
    it does not conserve), or None when MO has a factor this builder
    cannot read; the caller then builds it on the full space"""
    pos = sector_positions(obj)
    D = pos.shape[0]
    terms = _terms(MO,obj,D)
    if terms is None: return None
    cols = np.flatnonzero(obj._sector_mask)
    nsec = len(cols)
    inside = _Sum((nsec,nsec))
    lcol,amax = _apply_terms(terms,cols,pos,False,inside)
    A = inside.result()
    # for a Hermitian MO the entries reaching the sector's rows from
    # outside are the conjugates of the ones leaving its columns, so the
    # second pass would find the same charges; the symbolic proof is
    # one-sided, and when it fails the pass is run
    try: hermitian = MO.is_hermitian()
    except Exception: hermitian = False
    if hermitian: leaks = (lcol,)
    else: leaks = (lcol,_apply_terms(terms,cols,pos,True,None)[0])
    # tol is relative to the largest entry of a single term, before the
    # sum over terms: the dust a cancellation leaves (the S+S+ pair of
    # Sx.Sx+Sy.Sy) is rounding of that size. The largest entry of the sum
    # was the wrong scale where the sector block is zero and the leaks
    # cancel: a large operator then met an absolute 1e-10 and was refused
    # for its dust. No floor of 1: a small operator that changes a charge
    # is refused like a large one.
    bad = _leaking_charges(obj,leaks,cols,tol*amax)
    A.sum_duplicates()
    return A,bad


def charge_diagonal(obj,MO,n):
    """The diagonal of a charge MO over the full basis, from the diagonals
    of its single-site factors, as complex; None when a factor is not
    diagonal (the caller then builds the matrix and says why it cannot
    define a sector)"""
    d = np.zeros(n,dtype=np.complex128)
    for iop in multioperator._filter_small(MO.op):
        v = None # None for the identity
        for t in iop[1:]:
            F = obj.get_operator(t[0],t[1])
            if not sparse.issparse(F) or F.shape!=(n,n): return None
            if _is_identity(F,n): continue
            g = np.asarray(F.diagonal())
            # every stored nonzero entry is on the diagonal exactly when
            # there are as many of them as nonzero diagonal entries; read
            # in the factor's own format, without a converted copy
            data = F.data if F.format!="dia" else F.data[F.offsets!=0]
            nz = np.count_nonzero(data)
            if F.format=="dia": nz += np.count_nonzero(g)
            if nz!=np.count_nonzero(g): return None # not diagonal
            v = g if v is None else v*g
        if v is None: d += complex(iop[0])
        else: d += complex(iop[0])*v
    return d
