# routines to compute density matrices
import numpy as np

def reduced_dm(self,i=0,mode="DMRG",T=0.):
    """
    Compute the reduced density matrix of site i, of the ground state or,
    with T>0, of the thermal state. The site is as in a list: -1 is the last
    one, and one outside of the chain is an IndexError. The element [a,b] is
    <a|rho|b> in the order of the local states, so [1,0] is <C_i> on a
    spinless fermion. On itensor_version=2 an element between two states of
    different fermion parity has no Jordan-Wigner string and is not <C_i>
    for i>0: it is right only for a state of definite parity.
    """
    from .mode import resolve_mode
    i = range(len(self.sites))[i] # v3 stops the process on a wrong site
    if T: return thermal_dms(self,T,i,mode=mode)[0].T
    # On every backend, julia_live included: it used to be exempted
    # (`self.itensor_version!="julia_live" and ...`), so on julia_live
    # sc.mode="ED" died with "'State' object has no attribute 'jlmps'"
    # and get_rdm(mode="ED") quietly returned the DMRG matrix (2026-09-25
    # hole hunt 25b, lead session-julia-ed-guard-carveout-rdm-bond-
    # entropy). resolve_mode() answers "DMRG" on a julia_live chain that
    # asks for nothing else, so this costs that backend nothing.
    if resolve_mode(self,mode=mode)=="ED":
        A = _ed_arrays(self,self.get_gs(mode="ED"))
    else:
        from . import mpsinterop
        wf = self.get_gs() # compute ground state
        if self.itensor_version==2: return _session_dm(self,wf,i)
        A = mpsinterop.export_arrays(wf)
    # the contraction of thermal_dms and of the entropies: an element that
    # changes the fermion parity carries the string of the sites left of i,
    # and the session's own reduced_dm() leaves it out
    dm = _dms_of_arrays(self,A,i)[0].T
    n2 = np.trace(dm).real # the matrix of the ray, for any norm
    if not n2>0.0: # "not >", so that a NaN is caught too
        raise ValueError("get_rdm: the chain's state has zero norm "
                "(<wf|wf> = %r), so it has no density matrix"%n2)
    return dm/n2


def _session_dm(self,wf,i):
    """get_rdm on itensor_version=2, which does not export its site arrays"""
    # the state is normalized here: the session divides by <wf|wf>. Not
    # wf.normalize(), which returns None below its tolerance
    nrm2 = float(np.real(wf.dot(wf)))
    if not nrm2>0.0:
        raise ValueError("get_rdm: the chain's state has zero norm "
                "(<wf|wf> = %r), so it has no density matrix"%nrm2)
    if abs(nrm2-1.0)>1e-14: wf = wf*(1.0/np.sqrt(nrm2))
    return self._session.reduced_dm(wf.cpp_handle,i+1)



# On itensor_version="python" and 3 the density matrix of one or two sites
# is one contraction of the state (_pair_tensors) instead of one MPO and one
# contraction of the whole chain per matrix element. Set to False to take
# the element by element route on every backend: that is the reference the
# contraction is checked against (tests/test_audit_2026_12_23_pyreal.py).
ONE_CONTRACTION = True


def reduced_dm_projective(self,wf,i=0,j=None):
    """Reduced density matrix of the site i, or of the sites i and j, of the
    state wf as it is (not normalized).

    dm[a,b] = <wf|P_a^dagger P_b|wf>, with P_a = |top><a| the operator that
    takes the local state a to the top one. a runs over Sz = S, S-1, ..., -S
    on a spin and over (occupied, empty) on a spinless fermion site. For two
    sites P is the product P(i)*P(j), with the state of i the slow index;
    on fermions the operators of the two sites anticommute.

    On the other chains a runs over the local states in the order of the
    site arrays, and the matrix is the one of _general_dms."""
    if not _projective(self): return _general_dms(self,wf,i,j)[-1]
    if ONE_CONTRACTION:
        dms = _contracted_dms(self,wf,i,j)
        if dms is not None: return dms[-1]
    return _elementwise_dm(self,wf,i,j)


def site_and_pair_dms(self,wf,i,j):
    """(rho_i, rho_j, rho_ij), each one the matrix of reduced_dm_projective,
    from a single contraction where the backend has one"""
    if not _projective(self): return _general_dms(self,wf,i,j)
    if ONE_CONTRACTION:
        dms = _contracted_dms(self,wf,i,j)
        if dms is not None: return dms
    return (_elementwise_dm(self,wf,i),_elementwise_dm(self,wf,j),
            _elementwise_dm(self,wf,i,j))


def thermal_dms(self,T,i,j=None,mode="DMRG"):
    """(rho_i,) or (rho_i, rho_j, rho_ij) of e^{-H/T}/Tr e^{-H/T}, in the
    order of _general_dms, whose matrix is the transpose of get_rdm. The
    states are traced out on a purified state: of the doubled chain on DMRG
    (thermalmps.py), and of the levels, sum_n sqrt(p_n)|n>|n>, on ED. For a
    non-Hermitian H, e^{-H/T} is |R><L| of two such states, and the matrix is
    not Hermitian."""
    if not T>0.: raise ValueError("the temperature must be positive, got "
            "T=%r"%(T,))
    n = len(self.sites)
    i = range(n)[i] # as a list index, negative ones included
    if j is not None: j = range(n)[j]
    if not self.is_hermitian(self.hamiltonian):
        return _nh_thermal_dms(self,T,i,j,mode)
    if self.get_mode(mode=mode)=="DMRG":
        from . import mpsinterop, thermalmps
        doubled,wf = thermalmps.purified_state(self,T)
        # the operators of the doubled chain carry their string on the
        # physical sites only (thermalmps.doubled_operator)
        signs = [f for site in self.sites for f in (_string(site),None)]
        dms = _dms_of_arrays(doubled,mpsinterop.export_arrays(wf),2*i,
                             None if j is None else 2*j,signs=signs)
    else:
        from . import capabilities
        from .algebra import algebra
        ed = self._ed_reader()
        h = ed.get_hamiltonian()
        if h.shape[0]>algebra.maxsize:
            raise capabilities.REFUSAL("the density matrix of a site at T>0 "
                    "on ED needs every level, at most %d; this space has %d "
                    "states. Use mode=\"DMRG\""%(algebra.maxsize,h.shape[0]))
        es,vs = np.linalg.eigh(algebra.todense(h))
        p = np.exp(-(es-es[0])/T)
        keep = p>1e-16
        vs = np.asarray(vs)[:,keep]*np.sqrt(p[keep]/np.sum(p))
        dms = _dms_of_arrays(self,_split(self,vs,ed._sector_cols),i,j)
    return tuple(dm/np.trace(dm).real for dm in dms)


def _nh_thermal_dms(self,T,i,j,mode):
    """thermal_dms for a non-Hermitian H, whose states |R> and |L> are joined
    by |R><L| = 1/4 sum_k i^k |R+i^k L><R+i^k L|"""
    signs = None
    if self.get_mode(mode=mode)=="DMRG":
        from . import mpsinterop, thermalmps
        chain,L,R = thermalmps.thermal_pair(self,T)
        R,L = mpsinterop.export_arrays(R),mpsinterop.export_arrays(L)
        signs = [f for site in self.sites for f in (_string(site),None)]
        i,j = 2*i,None if j is None else 2*j
    else:
        from .edtk.nhthermal import density_matrix
        ed,chain = self._ed_reader(),self
        rho = np.asarray(density_matrix(ed,T))
        # two factors of the same size
        size = np.sqrt(np.linalg.norm(rho)/np.sqrt(len(rho)))
        R = _split(self,rho/size,ed._sector_cols)
        L = _split(self,size*np.eye(len(rho),dtype=complex),ed._sector_cols)
    out = None
    for k in range(4):
        dms = _dms_of_arrays(chain,_sum_arrays(R,L,1j**k),i,j,signs=signs)
        dms = [1j**k*np.asarray(dm) for dm in dms]
        out = dms if out is None else [x+y for x,y in zip(out,dms)]
    return tuple(dm/np.trace(dm) for dm in out)


def _sum_arrays(A,B,c):
    """The site arrays of A + c B, with one common last link"""
    out,n = [],len(A)
    for k,(a,b) in enumerate(zip(A,B)):
        if k==0: b = c*b
        l = (0,0) if k==0 else (a.shape[0],0)
        r = (0,0) if k==n-1 else (a.shape[2],0)
        shape = (b.shape[0]+l[0],a.shape[1],b.shape[2]+r[0])
        t = np.zeros(shape,dtype=np.complex128)
        t[:a.shape[0],:,:a.shape[2]] += a
        t[l[0]:,:,r[0]:] += b
        out.append(t)
    return out


def _projective(self):
    """Whether the chain has the projectors P_a of reduced_dm_projective"""
    from .fermionchain import Fermionic_Chain
    from .spinchain import Spin_Chain
    return type(self) in (Spin_Chain,Fermionic_Chain)


def _string(site):
    """The Jordan-Wigner string F on the local states of a site type, in the
    order of the site arrays: (empty, occupied) for a spinless mode, (empty,
    up, down, both) for an electron, and no string on any other site"""
    if site==0: return _FSIGN
    if site==1: return np.array([1.,-1.,-1.,1.])
    return None


def _ed_arrays(self,wf):
    """The site arrays of an ED state"""
    # the sector of the state itself: the chain can have another one now, of
    # the same dimension for instance
    return _split(self,np.asarray(wf.v).reshape(-1,1),
                  getattr(wf.MBO,"_sector_cols",None))


def _split(self,v,cols=None):
    """The site arrays of the columns of v, vectors of the ED space or of
    its states cols: a tensor with one leg per site, split by QR. The last
    link counts the columns. The first mode is the fastest index of the basis
    of the fermionic chains, and so is the first site of a spin chain; it is
    the slowest one on the other chains."""
    from .fermionchain import (Majorana_Chain, Spinful_Fermionic_Chain,
                               Spinful_Fermionic_Chain_Native)
    from .mixedchain import Mixed_Spin_Fermion_Chain
    from .bosonchain import Bosonic_Chain, SpinBoson_Chain
    from .parafermionchain import Parafermionic_Chain
    from .fermionchain import Fermionic_Chain
    from .spinchain import Spin_Chain
    known = {Spin_Chain:"reversed", Fermionic_Chain:"modes",
             Spinful_Fermionic_Chain:"modes",
             Spinful_Fermionic_Chain_Native:"modes",
             Mixed_Spin_Fermion_Chain:"sites", Bosonic_Chain:"sites",
             Parafermionic_Chain:"sites", SpinBoson_Chain:"sites",
             Majorana_Chain:"modes"}
    if type(self) not in known:
        raise NotImplementedError("the density matrix of a site has no ED "
                "route for a "+type(self).__name__+"; use a DMRG state of "
                "itensor_version=3 or \"python\"")
    from .multioperatortk.charge import chain_sites
    sites = chain_sites(self)
    dims = [sites.dim(k+1) for k in range(len(self.sites))]
    if cols is not None and len(v)!=int(np.prod(dims)):
        full = np.zeros((int(np.prod(dims)),v.shape[1]),dtype=v.dtype)
        full[np.asarray(cols)] = v
        v = full
    columns,v = v,np.arange(len(v)) # the order of the states
    if known[type(self)]=="reversed":
        # and the local states go from m=-S to S, those of an MPS from S
        v = v[::-1].reshape(dims[::-1]).transpose(range(len(dims)-1,-1,-1))
    if known[type(self)]=="modes":
        m = int(round(np.log2(len(v))))
        v = v.reshape([2]*m).transpose(range(m-1,-1,-1)).reshape(-1)
        if type(self) is Spinful_Fermionic_Chain_Native:
            # (up,down) = 00,01,10,11 to (empty, up, down, both)
            v = v.reshape([4]*len(dims))
            v = v[np.ix_(*[[0,2,1,3]]*len(dims))]
    A,M = [],columns[v.reshape(-1)].reshape(1,-1)
    for d in dims[:-1]:
        Q,M = np.linalg.qr(M.reshape(M.shape[0]*d,-1))
        A.append(Q.reshape(-1,d,Q.shape[1]))
    A.append(M.reshape(-1,dims[-1],columns.shape[1]))
    return A


def _general_dms(self,wf,i,j=None):
    """(rho_i,) or (rho_i, rho_j, rho_ij) on a chain of any site types, from
    the site arrays of the state.

    rho_ij[(s,t),(s',t')] is the conjugate of the matrix in which |s><s'| on
    i and |t><t'| on j are the operators of the two sites alone, in their own
    Jordan-Wigner order. With p the parity of a local state, the operators
    of the chain carry F^(p_t+p_t') on every site between i and j, and F to
    the power of the total change of parity on every site left of both. Its
    eigenvalues are those of the state of the two sites, so the entropies of
    fermions do not depend on the order of the modes in the chain."""
    from . import mpsinterop
    kind = mpsinterop.kind(wf)
    if kind in ("python",3,"julia_live"): A = mpsinterop.export_arrays(wf)
    elif kind is None and hasattr(wf,"v"): A = _ed_arrays(self,wf)
    else: raise NotImplementedError("the density matrix of a site of a "
            +type(self).__name__+" needs a state of itensor_version=3, "
            "\"python\" or \"julia_live\", or an ED state")
    return _dms_of_arrays(self,A,i,j)


def _dms_of_arrays(self,A,i,j=None,signs=None):
    """_general_dms from the site arrays, whose last link is traced out.
    signs is the _string of every site, by default those of the chain."""
    n = len(self.sites)
    if len(A)!=n: raise ValueError("a state of %d sites on a chain of %d"
            % (len(A),n))
    i = range(n)[i]
    if j is not None: j = range(n)[j]
    if signs is None: signs = [_string(site) for site in self.sites]
    signs = [np.ones(a.shape[1]) if f is None else f
             for f,a in zip(signs,A)]
    odd = [(1-f.astype(int))//2 for f in signs] # the parity of each state
    fermion = any(np.any(p) for p in odd)
    strings = (0,1) if fermion else (0,)
    def one(T,p):
        out = np.zeros(T[0].shape,dtype=np.complex128)
        for l in strings:
            out += np.where((p[:,None]+p[None,:])%2==l,T[l],0.)
        return out
    if j is None or i==j:
        dm = one(_site_tensors(A,i,strings,signs),odd[i])
        if j is None: return (dm,)
        return dm,dm.copy(),_same_site(dm)
    lo,hi = min(i,j),max(i,j)
    T = _pair_tensors(A,lo,hi,strings,fermion,signs)
    p,q = odd[lo],odd[hi]
    b = (q[:,None]+q[None,:])%2 # change of parity on hi, and on both
    l = (p[:,None,None,None]+p[None,:,None,None]+b[None,None])%2
    rho = np.zeros(T[(0,0)].shape,dtype=np.complex128)
    for (l0,b0),X in T.items():
        rho += np.where((l==l0)&(b[None,None]==b0),X,0.)
    d,e = rho.shape[0],rho.shape[2]
    # one site alone: the string of hi crosses lo
    dlo = one({k: np.einsum("abcc->ab",T[(k,0)]) for k in strings},p)
    dhi = one({k: np.einsum("a,aabc->bc",signs[lo]**k,T[(k,k)])
               for k in strings},q)
    if i<j: return dlo,dhi,rho.transpose(0,2,1,3).reshape(d*e,d*e)
    return dhi,dlo,rho.transpose(2,0,3,1).reshape(d*e,d*e)


def _site_kind(self,k):
    """"spin" or "fermion" for the site k, refusing any other chain"""
    from .fermionchain import Fermionic_Chain
    from .spinchain import Spin_Chain
    site = self.sites[k] # take this site
    if type(self)==Spin_Chain and site>=2: return "spin"
    if type(self)==Fermionic_Chain: return "fermion"
    raise NotImplementedError("reduced_dm_projective: implemented for "
            "Spin_Chain and Fermionic_Chain, not for site type "+str(site)
            +" of "+type(self).__name__)


def _same_site(dm):
    """The matrix of P(i)*P(j) at i=j: P_a P_b = P_b for a the top state
    and zero otherwise, so the site matrix is its first block"""
    d = dm.shape[0]
    out = np.zeros((d*d,d*d),dtype=np.complex128)
    out[:d,:d] = dm
    return out


def _contracted_dms(self,wf,i,j=None):
    """(rho_i,) or (rho_i, rho_j, rho_ij) from one contraction of the site
    arrays of a state of "python" or v3, None for any other state. The
    contraction runs over the whole chain, so the gauge does not matter."""
    from . import mpsinterop
    if mpsinterop.kind(wf) not in ("python",3): return None
    fermion = _site_kind(self,i)=="fermion"
    if j is not None: _site_kind(self,j)
    n = len(self.sites)
    i = range(n)[i] # as a list index, negative ones included
    if j is not None: j = range(n)[j]
    A = mpsinterop.export_arrays(wf) # (left link, site, right link)
    if len(A)!=n: return None # not a state of this chain
    if not any(np.any(a.imag) for a in A): A = [a.real for a in A]
    # An operator that changes the fermion parity carries the string of its
    # site to the left end of the chain. It has no expectation value in a
    # sector, but it does in a state that mixes the parities.
    strings = (0,)
    if fermion and not getattr(self,"conserved_sector",None): strings = (0,1)
    if j is None or i==j:
        T = _site_tensors(A,i,strings)
        dm = _fermion_site(T) if fermion else np.array(T[0],dtype=complex)
        if j is None: return (dm,)
        return dm,dm.copy(),_same_site(dm)
    T = _pair_tensors(A,min(i,j),max(i,j),strings,fermion)
    if fermion: return _fermion_pair(T,i<j)
    T = T[(0,0)] # (s_lo,s_lo',s_hi,s_hi')
    if i>j: T = T.transpose(2,3,0,1)
    d,e = T.shape[0],T.shape[2]
    dmi = np.einsum("abcc->ab",T)
    dmj = np.einsum("aabc->bc",T)
    dmij = T.transpose(0,2,1,3).reshape(d*e,d*e)
    return tuple(np.array(x,dtype=complex) for x in (dmi,dmj,dmij))


_FSIGN = np.array([1.,-1.]) # the string F on (empty, occupied)


def _left_env(A,lo,string,signs=None):
    """Contraction of the sites left of lo, (ket link, bra link), with F on
    each of them when string is set. signs is the string of every site, the
    one of a spinless mode when it is not given."""
    L = np.ones((1,1))
    for k in range(lo):
        X = np.tensordot(L,A[k],axes=(0,0)) # (bra, s, r)
        if string: X = X*(_FSIGN if signs is None else signs[k])[None,:,None]
        L = np.tensordot(X,A[k].conj(),axes=([0,1],[0,1]))
    return L


def _right_env(A,hi):
    """Contraction of the sites right of hi, (ket link, bra link)"""
    R = np.eye(A[-1].shape[2])
    for k in range(len(A)-1,hi,-1):
        X = np.tensordot(A[k],R,axes=(2,0)) # (l, s, bra)
        R = np.tensordot(X,A[k].conj(),axes=([1,2],[1,2]))
    return R


def _open_site(L,a):
    """The left environment moved over a site whose two physical legs stay
    open, (s, s', ket link, bra link), s the leg of the bra"""
    X = np.tensordot(L,a,axes=(0,0)) # (bra, s', r)
    X = np.tensordot(X,a.conj(),axes=(0,0)) # (s', r, s, bra r)
    return X.transpose(2,0,1,3)


def _site_tensors(A,i,strings,signs=None):
    """{string: T}, T[s,s'] = <|s><s'|> on the site i, times F on every site
    left of it for string=1"""
    R = _right_env(A,i)
    return {l: np.tensordot(_open_site(_left_env(A,i,l,signs),A[i]),R,
                            axes=([2,3],[0,1])) for l in strings}


def _pair_tensors(A,lo,hi,strings,fermion,signs=None):
    """{(l,b): T}, T[s,s',t,t'] = <|s><s'|_lo |t><t'|_hi> with the plain
    local matrices, times F on every site left of lo for l=1 and on every
    site between lo and hi for b=1 (fermions only)"""
    R = _right_env(A,hi)
    X = np.tensordot(A[hi],R,axes=(2,0)) # (l, t', bra r)
    B = np.tensordot(X,A[hi].conj(),axes=(2,2)) # (ket l, t', bra l, t)
    d,e = A[lo].shape[1],A[hi].shape[1]
    out = {}
    for l in strings:
        E0 = _open_site(_left_env(A,lo,l,signs),A[lo])
        E0 = E0.reshape((d*d,)+E0.shape[2:])
        for b in ((0,1) if fermion else (0,)):
            E = E0
            for k in range(lo+1,hi):
                X = np.tensordot(E,A[k],axes=(1,0)) # (ss', bra, u, ket r)
                if b: X = X*(_FSIGN if signs is None
                             else signs[k])[None,None,:,None]
                E = np.tensordot(X,A[k].conj(),axes=([1,2],[0,1]))
            T = np.tensordot(E,B,axes=([1,2],[0,2])) # (ss', t', t)
            out[(l,b)] = T.reshape(d,d,e,e).transpose(0,1,3,2)
    return out


# In the matrices below the index a=0 is the occupied state (P = N) and a=1
# the empty one (P = Cdag, odd), so the parity of P_a is a and the local
# state of the arrays, (empty, occupied), is 1-a.

def _fermion_site(T):
    """rho[a,a'] = <P_a^dagger P_a'> of one site from _site_tensors"""
    dm = np.zeros((2,2),dtype=np.complex128)
    for a in range(2):
        for a2 in range(2):
            l = (a+a2)%2
            if l in T: dm[a,a2] = T[l][1-a,1-a2]
    return dm


def _fermion_pair(T,ordered):
    """(rho_i, rho_j, rho_ij) from _pair_tensors, ordered when i<j.

    An element is <Pj_b^dag Pi_a^dag Pi_a' Pj_b'>, and an odd P carries F on
    every site to its left. Left of both sites these give F^(a+a'+b+b').
    For i<j the P of j put F^(b+b') between the sites and F^b, F^b' on the
    left and on the right of |a><a'| on the site i. For i>j the P of i put
    F^(a+a') between the sites, and between |b><top| and |top><b'| on the
    site j, where the top state is occupied, F = -1."""
    sign = (-1.,1.) # F on the state a
    dmij = np.zeros((4,4),dtype=np.complex128)
    for a in range(2):
        for a2 in range(2):
            for b in range(2):
                for b2 in range(2):
                    l = (a+a2+b+b2)%2
                    x = (b+b2)%2 if ordered else (a+a2)%2
                    if (l,x) not in T: continue
                    if ordered:
                        c = sign[a]**b * sign[a2]**b2
                        v = T[(l,x)][1-a,1-a2,1-b,1-b2]
                    else:
                        c = (-1.)**x
                        v = T[(l,x)][1-b,1-b2,1-a,1-a2]
                    dmij[2*a+b,2*a2+b2] = c*v
    # one site alone: the string of the right one crosses the left one
    site_lo = {l: np.einsum("abcc->ab",T[(l,0)]) for l in (0,1)
               if (l,0) in T}
    site_hi = {l: np.einsum("a,aabc->bc",_FSIGN**l,T[(l,l)]) for l in (0,1)
               if (l,l) in T}
    lo,hi = _fermion_site(site_lo),_fermion_site(site_hi)
    return (lo,hi,dmij) if ordered else (hi,lo,dmij)


def _transitions(self,k):
    """X[a][b] = |a><b| on the spin k as operators, a and b over
    Sz = S, S-1, ..., -S: a power of S+ or S- times the projector on b, a
    polynomial in Sz. Built from Sx+-i*Sy, which conserves a sector once the
    backend expands it."""
    d = self.sites[k]
    S = (d-1)/2.
    if d>4: raise NotImplementedError("reduced_dm_projective: spins above "
            "3/2 need a DMRG state of itensor_version=3 or \"python\"")
    ms = [S-a for a in range(d)]
    up = self.Sx[k] + 1j*self.Sy[k]
    dn = self.Sx[k] - 1j*self.Sy[k]
    X = [[None]*d for a in range(d)]
    for b in range(d):
        roots = [m for m in ms if m!=ms[b]]
        coefs = np.poly(roots)/np.prod([ms[b]-m for m in roots])
        proj,power = None,1
        for c in coefs[::-1]: # from the constant up
            if abs(c)>1e-12:
                proj = float(c)*power if proj is None else proj + float(c)*power
            power = power*self.Sz[k]
        X[b][b] = proj
        op,norm = proj,1.
        for a in range(b-1,-1,-1): # raise from ms[a+1] to ms[a]
            op = up*op
            norm = norm*np.sqrt(S*(S+1)-ms[a+1]*ms[a]) # <m+1|S+|m>
            X[a][b] = float(1./norm)*op
        op,norm = proj,1.
        for a in range(b+1,d): # lower from ms[a-1] to ms[a]
            op = dn*op
            norm = norm*np.sqrt(S*(S+1)-ms[a-1]*ms[a])
            X[a][b] = float(1./norm)*op
    return X


def _elementwise_dm(self,wf,i,j=None):
    """The matrix of reduced_dm_projective, one expectation value per
    element, on every backend and in ED"""
    ks = [i] if j is None else [i,j]
    kinds = [_site_kind(self,k) for k in ks]
    n = len(self.sites)
    if j is not None and range(n)[i]==range(n)[j]:
        return _same_site(_elementwise_dm(self,wf,i))
    if kinds[0]=="spin" and any(self.sites[k]!=2 for k in ks):
        # the product of |a><a'| of each spin: P_a^dagger P_a' written out has
        # many more terms
        Xs = [_transitions(self,k) for k in ks]
        ds = [len(X) for X in Xs]
        def element(a,b):
            if j is None: return Xs[0][a][b]
            (a1,a2),(b1,b2) = divmod(a,ds[1]),divmod(b,ds[1])
            return Xs[0][a1][b1]*Xs[1][a2][b2]
        dim = int(np.prod(ds))
    else:
        def projectors(k):
            """The operators that take each local state to the top one"""
            if kinds[0]=="spin":
                return [self.Sz[k]+0.5,self.Sx[k]+1j*self.Sy[k]]
            return [self.N[k],self.Cdag[k]]
        Pk = projectors(i)
        if j is not None: Pk = [pi*pj for pi in Pk for pj in projectors(j)]
        def element(a,b): return Pk[a].get_dagger()*Pk[b]
        dim = len(Pk)
    dm = np.zeros((dim,dim),dtype=np.complex128) # initialize
    # Each element is a single sandwich and not the overlap of two states
    # P_a|wf>: that needs no compression, and in a conserved sector P_a on
    # its own (S+, Cdag) changes the charge, where P_a^dagger P_b does not.
    in_sector = bool(getattr(self,"conserved_sector",None))
    for a in range(dim):
        for b in range(dim):
            op = element(a,b)
            if in_sector:
                try: dm[a,b] = wf.aMb(op,wf)
                except (ValueError,NotImplementedError):
                    # Pa^dag Pb changes the sector's charge, so the chain
                    # cannot represent it -- and its expectation value in
                    # a fixed-charge state is exactly zero anyway, which
                    # is what that entry is
                    dm[a,b] = 0.0
            else:
                dm[a,b] = wf.aMb(op,wf)
    return dm # return density matrix



#
#def explicit_dm(sc,wf,inds=[0]):
#    """Compute the density matrix explicitly by summing
#    over all the vectors. This is a very heavy procedure, but good
#    for benchmarking and debugging"""
#    sc = sc.copy() # make a copy
#    for site in sc.sites: # check that you only have S=1/2
#        if site !=2: 
#            print("Only implemented for S=1/2")
#            raise # stop
#    # now loop over all the sites
#    for ii in inds: # loop over sites where you want the entropy
#        for Bz in [-1,1]: # the two combinations
#            Hi = sc.Sz[ii] # the two magnetic fields
#
#
#

