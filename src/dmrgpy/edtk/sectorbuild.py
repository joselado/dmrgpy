"""A conserved sector of an ED chain, and the matrix of a MultiOperator in
it, built without any array of the size of the full Hilbert space.

The ED basis is a product basis: a basis state is a list of local
digits, one per site, and its index in the full space is
sum_s digit_s*stride_s (EDchain.digit_strides). Every single-site
operator of an ED class is a sum of tensor products of small matrices
on those digits (EDchain.local_operator); a fermion operator carries its
Jordan-Wigner string as diagonal matrices on the digits it runs over. A
product of such operators is again a tensor product, one d x d matrix
per digit, the product in operator order of the matrices each factor
puts there, so the strings of C^dag_i C_j cancel below min(i,j) by
themselves and no sign is read off a state by hand.

A conserved sector is the set of basis states whose charges take the
fixed values. A charge of the library (Sz, Nf, Nb) is a sum of
single-site diagonal terms, so the states of the sector are enumerated
site by site, keeping a partial state only when the charge left to place
can still be reached by the sites that remain. The work and the memory
are of the order of the sector dimension times the number of sites. The
sector is stored as the sorted full-space indices of its states, so the
position of a state is a binary search.

The matrix of an operator in the sector applies every term to the
sector's basis states by digit arithmetic. The charge check cannot be
done term by term: Sx[i]*Sx[j] alone changes Sz, and only its sum with
Sy[i]*Sy[j] conserves it. The entries that leave the sector are
accumulated over all terms, summed, and refused only when what remains
is above the relative threshold of EDchain.sector_nonconserving. Two
directions are checked: A on the sector's columns must not leave the
sector (B|gs> of a correlator), and A^dagger on them must not leave it
either, which is A not reaching the sector's rows from outside (the A of
<A G B>).

An operator with a factor that has no local description (an EDOperator,
a name only the full space knows) returns None here, and the caller
builds it on the full space and slices it.
"""
import math
import numpy as np
import scipy.sparse as sparse
from .. import multioperator

# Entries are reduced every this many, so that the leaks of a large
# operator, about half of every Sx.Sx term before they cancel against
# Sy.Sy, never sit in memory all at once.
CHUNK = 2000000

# Charges are compared on a grid of 2^-20, exact for the integer and
# half-integer charges of the library, and finer than the 1e-6 window
# the full-space route uses.
_QGRID = 2.0**20


class _Local():
    """A d x d matrix acting on one digit, stored by columns"""
    def __init__(self,M,stride,d,k):
        self.M = np.asarray(M,dtype=np.complex128)
        c,r = np.nonzero(self.M.T) # column by column
        self.stride = np.int64(stride)
        self.d = np.int64(d)
        self.cols = (np.searchsorted(c,np.arange(self.M.shape[1]+1)
                                     ).astype(np.int64),
                     r.astype(np.int64),self.M[r,c])
        self.nnz = len(r)
        self.k = k # the digit
        self._adj = None
        # the nonzero entries as (row, column, value) arrays
        self.entries = (self.cols[1],np.repeat(np.arange(d,dtype=np.int64),
                        np.diff(self.cols[0])),self.cols[2])
        self.diagonal = bool(np.all(self.entries[0]==self.entries[1]))
    def adjoint(self):
        if self._adj is None:
            self._adj = _Local(np.conjugate(self.M).T,self.stride,self.d,
                               self.k)
        return self._adj


def _is_eye(M):
    return M.shape[0]==M.shape[1] and np.array_equal(M,np.eye(M.shape[0]))


def _local_products(obj,name,i):
    """The local description of a single-site name, cached on obj: a list
    of products, each a list of (digit, d x d array); None when there is
    none"""
    cache = obj.__dict__.setdefault("_local_cache",dict())
    key = (name,i)
    if key not in cache:
        try: cache[key] = obj.local_operator(name,i)
        except (ValueError,KeyError,IndexError,TypeError): cache[key] = None
    return cache[key]


def _terms(MO,obj):
    """(coefficient, list of _Local) per tensor-product term of MO, the
    identity digits left out, or None when a factor has no local
    description"""
    if not hasattr(obj,"local_operator"): return None
    strides = obj.digit_strides()
    dims = obj.localdim
    # (digit, stride, dimension, bytes of the matrix) -> _Local, kept on obj
    made = obj.__dict__.setdefault("_local_made",dict())
    out = []
    for iop in multioperator._filter_small(MO.op):
        prods = [(complex(iop[0]),dict())]
        for t in iop[1:]:
            lo = _local_products(obj,t[0],t[1])
            if lo is None: return None
            new = []
            for c,dct in prods:
                for prod in lo:
                    d2 = dict(dct)
                    # the factors already in the product stand to the left
                    for (k,M) in prod: d2[k] = d2[k]@M if k in d2 else M
                    new.append((c,d2))
            prods = new
        for c,dct in prods:
            fs = []
            zero = False
            for k in sorted(dct):
                M = dct[k]
                if _is_eye(M): continue
                if not np.any(M): zero = True ; break
                key = (k,int(strides[k]),int(dims[k]),M.tobytes())
                if key not in made: made[key] = _Local(M,strides[k],dims[k],k)
                fs.append(made[key])
            if not zero: out.append((c,fs))
    return out


def first_without_local(obj,MO):
    """(name, site) of the first factor of MO with no local description"""
    for iop in multioperator._filter_small(MO.op):
        for t in iop[1:]:
            if _local_products(obj,t[0],t[1]) is None: return (t[0],t[1])
    return (None,None)


def _step(cur,src,val,f):
    """Apply the local matrix f to the entries (basis state, source
    position, value)"""
    ip,ix,dt = f.cols
    a = (cur//f.stride)%f.d # the digit f acts on
    base = cur - a*f.stride
    start = ip[a]
    cnt = ip[a+1]-start
    tot = int(cnt.sum())
    # the concatenated ranges start[k]..start[k]+cnt[k]-1, without a loop
    off = np.repeat(start-(np.cumsum(cnt)-cnt),cnt)
    k = np.arange(tot,dtype=np.int64)+off
    val = np.repeat(val,cnt)*dt[k]
    cur = np.repeat(base,cnt)+ix[k]*f.stride
    return cur,np.repeat(src,cnt),val


def positions(cols,cur):
    """Position in the sector (sorted full-space indices cols) of every
    state in cur, -1 outside"""
    p = np.searchsorted(cols,cur)
    p[p>=len(cols)] = 0
    return np.where(cols[p]==cur,p,-1)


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


class _Leaks():
    """(source position, full-space state reached, value) triples summed
    over equal pairs, with no array of the size of the full space"""
    def __init__(self):
        self.parts = []
        self.size = 0
    def add(self,s,t,v):
        if len(v)==0: return
        self.parts.append((s,t,v))
        self.size += len(v)
        if self.size>CHUNK: self._reduce()
    def _reduce(self):
        if not self.parts: return
        s = np.concatenate([p[0] for p in self.parts])
        t = np.concatenate([p[1] for p in self.parts])
        v = np.concatenate([p[2] for p in self.parts])
        o = np.lexsort((t,s))
        s,t,v = s[o],t[o],v[o]
        new = np.ones(len(s),dtype=bool)
        new[1:] = (s[1:]!=s[:-1]) | (t[1:]!=t[:-1])
        at = np.flatnonzero(new)
        v = np.add.reduceat(v,at)
        # the leaks that cancel exactly (the S+S+ pairs of Sx.Sx+Sy.Sy)
        # leave nothing to check, and kept they would be sorted again at
        # every later reduction
        nz = v!=0
        self.parts = [(s[at][nz],t[at][nz],v[nz])]
        self.size = int(np.count_nonzero(nz))
    def result(self):
        self._reduce()
        if not self.parts:
            z = np.zeros(0,dtype=np.int64)
            return z,z,np.zeros(0,dtype=np.complex128)
        return self.parts[0]


def _apply_terms(terms,cols,adjoint,inside):
    """Apply every term (its adjoint with adjoint=True) to the sector's
    basis states cols. Entries that stay in the sector go to `inside`
    (row = sector position reached, column = source), when it is given;
    the ones that leave it are returned as summed (source position,
    full-space state reached, value) triples. Also returns the largest
    entry of a single term, before any sum over terms: the size that the
    rounding of those sums is relative to."""
    nsec = len(cols)
    leak = _Leaks()
    amax = 0.0
    for c,fs in terms:
        src = np.arange(nsec,dtype=np.int64)
        cur = cols
        val = np.full(nsec,np.conjugate(c) if adjoint else c,
                      dtype=np.complex128)
        # the local matrices of a term sit on distinct digits and commute;
        # the adjoint of a tensor product is the product of the adjoints
        for f in fs:
            cur,src,val = _step(cur,src,val,f.adjoint() if adjoint else f)
            keep = val!=0 # explicit zeros (the end of a spin ladder)
            cur,src,val = cur[keep],src[keep],val[keep]
        if len(val): amax = max(amax,float(np.max(np.abs(val))))
        p = positions(cols,cur)
        ok = p>=0
        if inside is not None: inside.add(p[ok],src[ok],val[ok])
        out = ~ok
        leak.add(src[out],cur[out],val[out])
    return leak.result(),amax


def _leaking_charges(obj,leaks,cols,tol):
    """Names of the charges that the summed leaks change, above the
    absolute tol"""
    out = set()
    for (s,t,v) in leaks:
        keep = np.abs(v)>tol
        if not np.any(keep): continue
        a = cols[s[keep]] # the sector state
        b = t[keep] # the state outside it
        for k in sorted(obj._sector_charge):
            if np.any(np.abs(obj.sector_charge_of(k,a)
                             -obj.sector_charge_of(k,b))>1e-9): out.add(k)
    return sorted(out)


def sector_matrix(obj,MO,tol=1e-10):
    """(matrix of MO in obj's sector as csr complex128, names of the charges
    it does not conserve), or None when MO has a factor this builder
    cannot read; the caller then builds it on the full space"""
    terms = _terms(MO,obj)
    if terms is None: return None
    cols = obj._sector_cols
    nsec = len(cols)
    inside = _Sum((nsec,nsec))
    lcol,amax = _apply_terms(terms,cols,False,inside)
    A = inside.result()
    # for a Hermitian MO the entries reaching the sector's rows from
    # outside are the conjugates of the ones leaving its columns, so the
    # second pass would find the same charges; the symbolic proof is
    # one-sided, and when it fails the pass is run
    try: hermitian = MO.is_hermitian()
    except Exception: hermitian = False
    if hermitian: leaks = (lcol,)
    else: leaks = (lcol,_apply_terms(terms,cols,True,None)[0])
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


#########################################
# the matrix on the full space          #
#########################################

# A term whose digits span at most this many local states is one local
# matrix, summed with every other term on the same digits (the bond matrix
# of S.S). In a larger term the diagonal factors, a Jordan-Wigner string
# among them, are one number per basis state.
MAX_MERGED = 64


def _merge(parts,N):
    """The summed (row, column, value) entries of the terms of one group"""
    r,c,v = [np.concatenate([p[k] for p in parts]) for k in range(3)]
    u,inv = np.unique(r*N+c,return_inverse=True)
    val = np.zeros(len(u),dtype=np.complex128)
    np.add.at(val,inv.reshape(-1),v)
    nz = val!=0
    return u[nz]//N,u[nz]%N,val[nz]


def _placed(r,q,v,base,s):
    """The entries (r,q,v) moved to every state of base, times s there, as
    (rows, columns, values) arrays, looping over the shorter of the two
    lists: a product of Sx on every site has 2^n entries and one state"""
    if len(r)<=len(base):
        for (ri,qi,vi) in zip(r,q,v): yield base+ri,base+qi,vi*s
    else:
        for (bi,si) in zip(base,s): yield bi+r,bi+q,si*v


def _grouped(terms):
    """The (coefficient, list of _Local) terms collected by the digits they
    act on: {(core digits, string): [string factors, entries]}, the
    entries as (row offset, column offset, value) arrays. The string, the
    diagonal factors of a term that spans more than MAX_MERGED local
    states, stays apart."""
    groups = dict() # (core digits, string) -> [string factors, entries]
    for c,fs in terms:
        if math.prod(int(f.d) for f in fs)<=MAX_MERGED: core,string = fs,[]
        else:
            core = [f for f in fs if not f.diagonal]
            string = [f for f in fs if f.diagonal]
        key = (tuple(f.k for f in core),
               tuple((f.k,f.M.tobytes()) for f in string))
        r = np.zeros(1,dtype=np.int64) # offsets of the local states
        q = np.zeros(1,dtype=np.int64)
        v = np.array([c],dtype=np.complex128)
        for f in core:
            fr,fq,fv = f.entries
            r = (r[:,None]+f.stride*fr).ravel()
            q = (q[:,None]+f.stride*fq).ravel()
            v = (v[:,None]*fv).ravel()
        groups.setdefault(key,[string,[]])[1].append((r,q,v))
    return groups


def place_terms(obj,terms):
    """The full-space csr matrix of a list of (coefficient, list of
    _Local on distinct digits). The terms on the same digits, and with the
    same string, are first summed into the entries of one local matrix;
    each entry then lands on every state of the other digits at once by
    index arithmetic, with no product and no sum of full-space matrices
    per term."""
    strides = obj.digit_strides()
    dims = [int(d) for d in obj.localdim]
    N = obj.full_dimension()
    order = [int(k) for k in np.argsort(-strides,kind="stable")]
    groups = _grouped(terms)
    out = _Sum((N,N))
    diag = np.zeros(N,dtype=np.complex128)
    for (core,_),(string,parts) in groups.items():
        r,q,v = _merge(parts,N)
        if len(v)==0: continue
        # the states with the core digits at zero, and the string on them
        base = np.zeros(1,dtype=np.int64)
        s = np.ones(1,dtype=np.complex128)
        values = {f.k:np.diag(f.M) for f in string}
        for k in order:
            if k in core: continue
            base = (base[:,None]+strides[k]*np.arange(dims[k])).ravel()
            if k in values: s = (s[:,None]*values[k]).ravel()
            elif string: s = np.repeat(s,dims[k])
        if string:
            nz = s!=0
            base,s = base[nz],s[nz]
        s = np.broadcast_to(s,base.shape)
        d = r==q
        for (ri,_,w) in _placed(r[d],q[d],v[d],base,s): diag[ri] += w
        for part in _placed(r[~d],q[~d],v[~d],base,s): out.add(*part)
    at = np.flatnonzero(diag)
    out.add(at,at,diag[at])
    A = out.result()
    A.eliminate_zeros()
    return A


def full_terms(obj,MO):
    """The terms of the MultiOperator MO that place_terms and expectation
    take, under the cap of a full-space build, or None when MO has a factor
    with no local description"""
    obj.check_full_space()
    return _terms(MO,obj)


def expectation(obj,terms,v):
    """<v|A|v> on the full space for the operator A of place_terms, with no
    matrix formed, or None when a term changes the state of too many digits
    at once. For the terms on the same digits, v is an array X of the state
    of these digits times the state of the rest, and each entry (r,q) of
    their local matrix adds one row of X to A|v>. The terms are added up in
    A|v> and not in the average: Nup-Nup*Ndn cancels on a doubly occupied
    state there, as in the matrix, so that a weight of 1e-19 is resolved."""
    strides = obj.digit_strides()
    dims = [int(d) for d in obj.localdim]
    N = obj.full_dimension()
    order = [int(k) for k in np.argsort(-strides,kind="stable")]
    groups = _grouped(terms)
    for core,_ in groups:
        if math.prod(dims[k] for k in core)>MAX_MERGED: return None
    v = np.asarray(v).reshape(-1)
    Av = np.zeros(N,dtype=np.complex128)
    for (core,_),(string,parts) in groups.items():
        r,q,val = _merge(parts,N)
        if len(val)==0: continue
        shape,at,rest = [],[],1 # the digits between two core ones are one axis
        s = np.ones(1) # the string on the states of the rest
        values = {f.k:np.diag(f.M) for f in string}
        inner = [k for k in order if k in core]
        for k in order:
            if k in core:
                shape += [rest,dims[k]]
                at.append(len(shape)-1)
                rest = 1
                continue
            rest *= dims[k]
            if k in values: s = (s[:,None]*values[k]).ravel()
            elif string: s = np.repeat(s,dims[k])
        # views, with the core digits first
        X = np.moveaxis(v.reshape(shape+[rest]),at,range(len(at)))
        Y = np.moveaxis(Av.reshape(shape+[rest]),at,range(len(at)))
        if string: s = s.reshape(X.shape[len(at):])
        # the digits of a local state, from its offset in the full index
        # (no digit for a number times the identity)
        ir,iq = [np.array([(x//strides[k])%dims[k] for k in inner],
                 dtype=np.int64).reshape(len(inner),len(x)).T for x in (r,q)]
        for (a,b,c) in zip(ir.tolist(),iq.tolist(),val):
            Y[tuple(a)] += (c*s if string else c)*X[tuple(b)]
    return np.complex128(np.vdot(v,Av))


def full_matrix(obj,MO):
    """The full-space csr matrix of the MultiOperator MO, or None when MO
    has a factor with no local description"""
    terms = full_terms(obj,MO)
    return None if terms is None else place_terms(obj,terms)


#########################################
# the states of a sector, site by site  #
#########################################

def local_charge(obj,MO):
    """(constant, list of per-digit arrays of real charge values) of a
    charge that is a sum of single-site diagonal terms; None when it is
    not, or when a factor has no local description"""
    terms = _terms(MO,obj)
    if terms is None: return None
    const = 0.0
    tables = [np.zeros(d) for d in obj.localdim]
    for c,fs in terms:
        if len(fs)>1: return None # a product over several sites
        if abs(c.imag)>1e-12*max(abs(c),1.0): return None
        if len(fs)==0: const += c.real ; continue
        f = fs[0]
        if np.count_nonzero(f.M - np.diag(np.diag(f.M))): return None
        g = np.diag(f.M)
        if np.max(np.abs(g.imag),initial=0.)>1e-12: return None
        tables[f.k] = tables[f.k] + c.real*g.real
    return const,tables


def charge_values(table,strides,idx):
    """Charge of the full-space states idx from (constant, tables)"""
    const,tabs = table
    q = np.full(len(idx),const,dtype=float)
    for s,t in enumerate(tabs):
        if np.any(t): q += t[(idx//strides[s])%len(t)]
    return q


def _reduced_keys(tables,target):
    """Integer keys of the local values and of the target on a common
    grid, divided by their gcd; None for a target off that lattice"""
    keys = [np.rint(t*_QGRID).astype(np.int64) for t in tables]
    tk = int(np.rint(target*_QGRID))
    g = 0
    for k in keys:
        for x in k: g = math.gcd(g,int(abs(x)))
    if g==0: return keys,tk,1 # every local value is zero
    if tk%g!=0: return None
    return [k//g for k in keys],tk//g,g


def _lifts(table,q,n):
    """The values of an additive charge of local tables (constant, tables)
    that are q modulo n, over the range the sites reach"""
    const,tabs = table
    lo = const+sum(float(np.min(t)) for t in tabs)
    hi = const+sum(float(np.max(t)) for t in tabs)
    first = q+n*int(np.ceil((lo-q)/n-1e-9))
    return [first+n*j for j in range(int(np.floor((hi-first)/n+1e-9))+1)]


def sector_states(obj,qns,tables,maxdim=None,moduli=None):
    """Sorted full-space indices of the states whose charges equal qns,
    from the local tables of each charge; raises ValueError when the
    sector holds more than maxdim states, before they are listed. moduli
    is {name: n} for the charges that are fixed modulo n only: their
    sector is the union of those of the additive charge they are read
    from (the fermion parity from the particle number)."""
    moduli = moduli or dict()
    names = sorted(qns)
    strides = obj.digit_strides()
    dims = list(obj.localdim)
    ns = len(dims)
    lin = [np.zeros(d,dtype=np.int64) for d in dims] # code per digit
    targets = np.zeros(1,dtype=np.int64)
    mult = 1
    for k in names:
        const,tabs = tables[k]
        values = _lifts(tables[k],qns[k],moduli[k]) if k in moduli \
                else [float(qns[k])]
        reds = [_reduced_keys(tabs,x-const) for x in values]
        reds = [r for r in reds if r is not None]
        if not reds: return np.zeros(0,dtype=np.int64)
        keys = reds[0][0] # the keys do not depend on the target
        tks = np.array([r[1] for r in reds],dtype=np.int64)
        bound = sum(int(np.max(np.abs(x),initial=0)) for x in keys) \
                +int(np.max(np.abs(tks)))
        for s in range(ns): lin[s] = lin[s] + keys[s]*mult
        targets = (targets[:,None]+tks[None,:]*mult).ravel()
        mult *= 2*bound+1
        if mult>2**60: raise ValueError("the conserved quantities span "
                "too many values to enumerate the sector")
    # suffix sets: the partial codes the sites s..ns-1 reach, with the
    # number of ways each is reached
    suff = [None]*(ns+1)
    suff[ns] = (np.zeros(1,dtype=np.int64),np.ones(1,dtype=np.int64))
    for s in range(ns-1,-1,-1):
        v,c = suff[s+1]
        allv = (v[:,None]+lin[s][None,:]).ravel()
        allc = np.repeat(c,dims[s])
        u,inv = np.unique(allv,return_inverse=True)
        cnt = np.zeros(len(u),dtype=np.int64)
        np.add.at(cnt,inv.ravel(),allc)
        suff[s] = (u,cnt)
    u,cnt = suff[0]
    dim = 0
    for t in targets:
        j = np.searchsorted(u,t)
        if j<len(u) and u[j]==t: dim += int(cnt[j])
    if maxdim is not None and dim>maxdim:
        raise ValueError("the conserved sector %s has dimension %d, above "
                "the maximum allowed for ED (%d); use DMRG instead"
                % (dict(qns),dim,maxdim))
    if dim==0: return np.zeros(0,dtype=np.int64)
    out = [_states_of(target,suff,lin,strides,dims) for target in targets]
    return np.sort(np.concatenate(out))


def _states_of(target,suff,lin,strides,dims):
    """The full-space indices of the states of one packed charge"""
    # forward: keep a partial state when the rest can still be reached
    ns = len(dims)
    idx = np.zeros(1,dtype=np.int64)
    part = np.zeros(1,dtype=np.int64)
    for s in range(ns):
        reach = suff[s+1][0]
        ni,npart = [],[]
        for a in range(dims[s]):
            p = part+lin[s][a]
            r = target-p
            j = np.searchsorted(reach,r)
            j[j>=len(reach)] = 0
            ok = reach[j]==r
            ni.append(idx[ok]+a*strides[s])
            npart.append(p[ok])
        idx = np.concatenate(ni)
        part = np.concatenate(npart)
    return idx
