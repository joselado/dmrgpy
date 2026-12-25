"""Full diagonalization of an ED Hamiltonian block by block.

A Hamiltonian that conserves a charge diagonal in the product basis (Sz,
Nf, a parity) is block diagonal in that basis. The blocks are read off the
graph of H, its connected components, so nothing needs to be told which
charge is conserved: a field along x merges the Sz blocks, an anisotropy
E(Sx^2-Sy^2) leaves the two parity blocks of Sz.

The dense eigh costs the sum of d_b^3 instead of D^3, and an operator in
the eigenbasis is formed only between the pairs of blocks it connects,
with exact zeros elsewhere. Inside a level degenerate across two blocks
the eigenvectors are pure block states instead of an arbitrary mixture;
every consumer of the full spectrum sums over whole levels, so it does not
depend on that choice.
"""
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components


# A switch only, so that the dense route can be measured against this one.
use_blocks = True

# An entry of H at or below ROUND_TOL times its largest entry is rounding
# dust (the cancelled S+S+ pair of Sx.Sx+Sy.Sy, a sum of entries of that
# size) and does not join two blocks. The scale is the largest entry and
# not a norm of H: a weak coupling inside a degenerate level splits it,
# and the dense eigh resolves that split however large the rest of H is,
# so only what the entries themselves cannot resolve may be dropped.
ROUND_TOL = 4*np.finfo(float).eps


def find_blocks(h):
    """The index arrays of the connected components of the graph of h,
    each ascending, ordered by their smallest index; None when h is one
    block."""
    m = sparse.coo_matrix(h)
    if m.shape[0]<2: return None
    a = np.abs(m.data)
    keep = a>ROUND_TOL*(float(np.max(a)) if len(a) else 0.)
    n = m.shape[0]
    g = sparse.coo_matrix((np.ones(int(np.sum(keep))),
                           (m.row[keep],m.col[keep])),shape=(n,n))
    nc,labels = connected_components(g,directed=False)
    if nc==1: return None
    order = np.argsort(labels,kind="stable") # ascending inside a block
    counts = np.bincount(labels,minlength=nc)
    blocks = np.split(order,np.cumsum(counts)[:-1])
    blocks.sort(key=lambda b: b[0])
    return blocks


def _dense_blocks(h,blocks):
    """The submatrices h[idx,idx] of the index arrays blocks, a partition
    of the basis, one after the other as dense arrays"""
    if not sparse.issparse(h):
        for idx in blocks: yield np.asarray(h)[np.ix_(idx,idx)]
        return
    # one permutation of the whole matrix: a slice per block costs the
    # dimension each time, and an Ising chain has one block per state
    order = np.concatenate(blocks)
    pos = np.empty(len(order),dtype=np.int64)
    pos[order] = np.arange(len(order))
    m = h.tocsr()[order]
    ptr,col = m.indptr,pos[m.indices]
    i0 = 0
    for idx in blocks:
        d = len(idx)
        lo,hi = ptr[i0],ptr[i0+d]
        r = np.repeat(np.arange(d),np.diff(ptr[i0:i0+d+1]))
        c = col[lo:hi]-i0
        keep = (c>=0) & (c<d) # the rest is dust to another block
        out = np.zeros((d,d),dtype=m.dtype)
        np.add.at(out,(r[keep],c[keep]),m.data[lo:hi][keep])
        yield out
        i0 += d


def in_basis(Ul,a,Ur):
    """conj(Ul).T@a@Ur for a sparse a between two sets of vectors, with one
    dense product. In real arithmetic when the vectors are real and a is
    real or purely imaginary (Sy), with a float64 result when a is real."""
    a = sparse.csr_matrix(a)
    phase = None
    if a.dtype.kind=="c" and not (np.iscomplexobj(Ul) or np.iscomplexobj(Ur)):
        if not np.any(a.data.imag): a = a.real
        elif not np.any(a.data.real): a,phase = a.imag,1j
    if a.nnz>0.05*a.shape[0]*a.shape[1]: a = a.toarray() # no gain as sparse
    out = np.conjugate(Ul).T@np.asarray(a@Ur)
    return out if phase is None else phase*out


class _Twins():
    """np.linalg.eigh of the blocks of one matrix, which solves two equal
    blocks once. Without a field the block at -Sz is the one at Sz with its
    states in the reverse order, since flipping every spin reverses the
    index of a basis state. Two blocks are twins when every entry agrees,
    with no tolerance, in the same order or in the reverse one."""
    def __init__(self): self.seen = dict() # blocks by their sorted diagonal
    def eigh(self,h):
        if len(h)<16: return np.linalg.eigh(h) # cheaper than the search
        key = np.sort(np.real(np.diag(h))).tobytes()
        for h0,e,u in self.seen.get(key,()):
            if np.array_equal(h,h0): return e,u
            if np.array_equal(h,h0[::-1,::-1]):
                return e,np.ascontiguousarray(u[::-1])
        e,u = np.linalg.eigh(h)
        self.seen.setdefault(key,[]).append((h,e,u))
        return e,u


class BlockEigen():
    """All eigenpairs of a block-diagonal Hermitian matrix, kept by block.

    e: the eigenvalues, ascending over the whole matrix (stable across
    blocks). blocks[b]: the basis indices of block b. U[b]: its
    eigenvectors, d_b x d_b, column k at the global level levels[b][k].
    label[i]: the block of basis index i."""
    def __init__(self,h,blocks,real=False):
        self.dim = h.shape[0]
        self.blocks = blocks
        self.label = np.empty(self.dim,dtype=np.int_)
        es,self.U = [],[]
        twins = _Twins()
        for b,(idx,hb) in enumerate(zip(blocks,_dense_blocks(h,blocks))):
            self.label[idx] = b
            if real: hb = np.ascontiguousarray(np.real(hb))
            e,u = twins.eigh(hb)
            es.append(e)
            self.U.append(u)
        e = np.concatenate(es)
        order = np.argsort(e,kind="stable")
        self.e = e[order]
        pos = np.empty(len(e),dtype=np.int_)
        pos[order] = np.arange(len(e)) # global level of each block level
        self.levels,i0 = [],0
        for u in self.U:
            self.levels.append(pos[i0:i0+u.shape[1]])
            i0 += u.shape[1]
    @classmethod
    def whole(cls,e,v):
        """The eigenvalues e, ascending, and the eigenvectors v of a dense
        solve as one block"""
        v = np.asarray(v)
        if not np.any(np.imag(v)): v = np.ascontiguousarray(np.real(v))
        out = cls.__new__(cls)
        out.dim = len(v)
        out.blocks = [np.arange(out.dim)]
        out.label = np.zeros(out.dim,dtype=np.int_)
        out.e,out.levels = np.asarray(e),[np.arange(len(e))]
        out.U = [v]
        return out
    def states(self,e,p,cols=None):
        """The states of weight p[k]>0 at the energies e[k], one list entry
        (basis indices, vectors, energies, weights) per block. cols are the
        places of the basis states of this matrix in a larger space."""
        out = []
        for idx,lev,u in zip(self.blocks,self.levels,self.U):
            k = p[lev]>0.
            if np.any(k): out.append((idx if cols is None else cols[idx],
                                      u[:,k],e[lev[k]],p[lev[k]]))
        return out
    def largest_block(self):
        return max(len(b) for b in self.blocks)
    def dense(self):
        """The eigenvectors as one dense (dim,dim) complex array, columns
        in level order, the vs of a dense eigh"""
        v = np.zeros((self.dim,self.dim),dtype=np.complex128)
        for idx,lev,u in zip(self.blocks,self.levels,self.U):
            v[np.ix_(idx,lev)] = u
        return v
    def connected_pairs(self,a):
        """The pairs (b,c) of blocks with a nonzero entry of a between
        block b (rows) and block c (columns), sorted"""
        m = sparse.coo_matrix(a)
        nz = m.data!=0
        p = self.label[m.row[nz]]*len(self.blocks) + self.label[m.col[nz]]
        p = np.unique(p)
        return [(int(x)//len(self.blocks),int(x)%len(self.blocks)) for x in p]
    def operator_blocks(self,a):
        """{(b,c): <levels of b|a|levels of c>} over the pairs of blocks a
        connects; every other pair is an exact zero"""
        ac = sparse.csr_matrix(a)
        out = dict()
        for b,c in self.connected_pairs(ac):
            out[(b,c)] = in_basis(self.U[b],
                    ac[self.blocks[b]][:,self.blocks[c]],self.U[c])
        return out
    def transform(self,a):
        """<i|a|j> as a dense (dim,dim) array in level order, formed block
        pair by block pair"""
        out = np.zeros((self.dim,self.dim),dtype=np.complex128)
        for (b,c),m in self.operator_blocks(a).items():
            out[np.ix_(self.levels[b],self.levels[c])] = m
        return out


def block_eigen(h,real=False,maxblock=None):
    """BlockEigen of h when it splits into more than one block and the
    switch is on, otherwise None (the caller then takes its dense route).
    A block larger than maxblock raises ValueError before any eigh."""
    if not use_blocks: return None
    blocks = find_blocks(h)
    if blocks is None: return None
    big = max(len(b) for b in blocks)
    if maxblock is not None and big>maxblock:
        raise ValueError("the largest symmetry block of this Hamiltonian "
                "has dimension %d, above the maximum %d for a dense "
                "diagonalization" % (big,maxblock))
    return BlockEigen(h,blocks,real=real)


_CACHE_ATTR = "_eigen_blocks_cache"


def matrix_pairs(h):
    """All the eigenpairs of a Hermitian matrix h as a BlockEigen, of one
    block when h does not split"""
    from ..algebra import algebra
    r = algebra._real_matrix(h)
    m = h if r is None else r
    be = block_eigen(m,real=r is not None,maxblock=algebra.maxsize)
    return BlockEigen.whole(*algebra.eigh(m)) if be is None else be


def of_ed(edobj):
    """The BlockEigen of an ED object's Hamiltonian, or None when it is one
    block. Kept on the object and keyed by the H matrix itself, so a new
    Hamiltonian or a new sector (both a new matrix) diagonalizes again.
    Real arithmetic when every entry of H is real, as the dense route."""
    from ..algebra import algebra
    from . import edchain
    h = edobj.get_hamiltonian()
    cached = getattr(edobj,_CACHE_ATTR,None)
    if cached is not None and cached[0] is h and cached[2]==use_blocks:
        return cached[1]
    hr = algebra._real_matrix(h) if edchain.real_dense_eigh else None
    be = block_eigen(hr if hr is not None else h,real=hr is not None,
                     maxblock=algebra.maxsize)
    setattr(edobj,_CACHE_ATTR,(h,be,use_blocks))
    return be


def all_pairs(edobj):
    """All the eigenpairs of an ED object with a Hermitian H as a
    BlockEigen, of one block when H does not split. The cap algebra.maxsize
    is on the largest block."""
    be = of_ed(edobj)
    if be is None: be = BlockEigen.whole(*edobj.get_diagonalized_hamiltonian())
    return be


class ThermalState():
    """e^{-H/T}/Z of an ED object, kept as one dense matrix per symmetry
    block; made by thermal_state().

    A Hermitian H takes the eigenpairs of of_ed, computed once per
    Hamiltonian. The eigenvectors of a non-Hermitian H are not orthogonal,
    and sum_n p_n <R_n|O|R_n> over the right ones is not a trace, so there
    the exponential of each block is formed, which holds at an exceptional
    point too.

    rhos: the matrix of each block, or a pair (u,p) of its eigenvectors
    and their weights. The first trace takes the large blocks of the second
    kind from the eigenvectors, sum_n p_n <u_n|O|u_n>, which is one product
    with the sparse O. The next one forms the matrices: many observables at
    one temperature read them, one observable at many temperatures never
    pays for them."""
    def __init__(self,blocks,rhos):
        d = np.array([len(b) for b in blocks],dtype=np.int64)
        dim = int(np.sum(d))
        self.size = d # dimension of each block
        self.start = np.cumsum(d*d)-d*d # its first entry in rho
        self.label = np.empty(dim,dtype=np.int64) # block of a basis state
        self.pos = np.empty(dim,dtype=np.int64) # and its place in it
        for b,idx in enumerate(blocks):
            self.label[idx] = b
            self.pos[idx] = np.arange(len(idx))
        self.rhos = rhos
        # whether the next trace has to form the matrices
        self.read = max(d)<MIN_VECTOR_BLOCK
        self._rho = None
    @property
    def rho(self):
        """The matrices of all the blocks, one after another"""
        if self._rho is None:
            rhos = [(r[0]*r[1])@np.conjugate(r[0]).T if type(r)==tuple
                    else np.asarray(r) for r in self.rhos]
            self._rho = np.concatenate([r.reshape(-1) for r in rhos])
            self.rhos = None
        return self._rho
    def trace(self,O):
        """Tr[rho O] of a matrix O, from its stored entries"""
        m = sparse.coo_matrix(O)
        dim = len(self.label)
        if m.shape!=(dim,dim): # an operator of another conserved sector
            raise ValueError("a matrix of shape %s has no thermal average "
                    "in a space of dimension %d" % (m.shape,dim))
        b,c = self.label[m.row],self.label[m.col]
        k = b==c
        b,r,c,x = b[k],self.pos[m.row[k]],self.pos[m.col[k]],m.data[k]
        if self._rho is None and not self.read:
            self.read = True
            return self._trace_vectors(b,r,c,x)
        return np.complex128(np.sum(x*self.rho[self.start[b]
                                               +c*self.size[b]+r]))
    def _trace_vectors(self,b,r,c,x):
        """The trace from the eigenvectors, for the entries x at the places
        (r,c) of the blocks b"""
        order = np.argsort(b,kind="stable")
        ends = np.searchsorted(b[order],np.arange(len(self.size)+1))
        out = 0.
        for i,rho in enumerate(self.rhos):
            k = order[ends[i]:ends[i+1]]
            if len(k)==0: continue
            if type(rho)==tuple:
                u,p = rho
                if len(u)<MIN_VECTOR_BLOCK:
                    m = (u*p)@np.conjugate(u).T
                    out += np.sum(x[k]*m[c[k],r[k]])
                    continue
                o = sparse.csr_matrix((x[k],(r[k],c[k])),shape=(len(u),)*2)
                out += np.sum(np.conjugate(u)*(o@u),axis=0)@p
            else: out += np.sum(x[k]*np.asarray(rho)[c[k],r[k]])
        return np.complex128(out)


# below this dimension the matrix of a block costs less than the setup of a
# sparse product with its eigenvectors
MIN_VECTOR_BLOCK = 400
_THERMAL_ATTR = "_thermal_state_cache"


def thermal_state(edobj,T):
    """The ThermalState of an ED object at the temperature T, or None when
    a symmetry block is above algebra.maxsize, the cap of a dense
    diagonalization. The last one is kept on the object, keyed by the H
    matrix and T."""
    from ..algebra import algebra
    T = float(T)
    if not T>0.:
        raise ValueError("a thermal average needs T > 0, got T=%r" % T)
    h = edobj.get_hamiltonian()
    cached = getattr(edobj,_THERMAL_ATTR,None)
    if cached is not None and cached[0] is h and cached[1]==(T,use_blocks):
        return cached[2]
    dim = h.shape[0]
    whole = [np.arange(dim)] # H as one block
    blocks = find_blocks(h) if use_blocks else None
    if max(len(b) for b in (blocks or whole))>algebra.maxsize: return None
    if algebra.is_hermitian(h):
        be = of_ed(edobj)
        if be is None:
            e,U = edobj.get_diagonalized_hamiltonian()
            parts = [(np.arange(dim),np.asarray(U))]
        else: blocks,e,parts = be.blocks,be.e,list(zip(be.levels,be.U))
        p = np.exp(-(e-np.min(e))/T)
        p = p/np.sum(p)
        rhos = [(u,p[lev]) for lev,u in parts]
    else: rhos = _exponentials(h,blocks or whole,T)
    out = ThermalState(blocks or whole,rhos)
    setattr(edobj,_THERMAL_ATTR,(h,(T,use_blocks),out))
    return out


def full_trace(edobj,T,n=None):
    """The ThermalState the ED thermal averages take, or None when the
    average is a sum over the n lowest eigenstates: an explicit n below the
    dimension, or a block too large for thermal_state(). A non-Hermitian H
    has no such sum, since it needs the left eigenvectors, and raises
    NotImplementedError there."""
    from ..algebra import algebra
    h = edobj.get_hamiltonian()
    capped = n is not None and int(n)<h.shape[0]
    st = None if capped else thermal_state(edobj,T)
    if st is None and not algebra.is_hermitian(h):
        raise NotImplementedError("the thermal average of a non-Hermitian "
                "Hamiltonian is the full trace Tr[e^{-H/T} O]/Tr e^{-H/T}: "
                +("leave n= out" if capped else "it needs symmetry blocks "
                "of at most %d states (the space here has %d)"
                % (algebra.maxsize,h.shape[0])))
    return st


def _exponentials(h,blocks,T):
    """e^{-H/T}/Z of each block of a non-Hermitian h. The energies are
    counted from the lowest real part of all the levels, so nothing
    overflows at low T."""
    from scipy.linalg import expm
    hs = list(_dense_blocks(h,blocks))
    e0 = min(float(np.min(np.linalg.eigvals(hb).real)) for hb in hs)
    rhos = [expm(-(hb-e0*np.eye(len(hb)))/T) for hb in hs]
    Z = sum(np.trace(r) for r in rhos)
    # complex levels can cancel in Z, whose terms are of order one here
    if not abs(Z)>1e-12*sum(np.sum(np.abs(np.diag(r))) for r in rhos):
        raise ValueError("the partition function Tr e^{-H/T} of this "
                "non-Hermitian Hamiltonian vanishes at T=%r, so the "
                "thermal average is not defined" % T)
    return [r/Z for r in rhos]
