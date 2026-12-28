import numpy as np



# dynamical_correlator_kpm() used to live here. It read a KPM_ENTROPY.OUT
# file written by the old file-based backend, via self.execute() -- both of
# which were removed with that backend, so it could only ever raise
# AttributeError. Its one caller (examples/dynamical_correlator/
# dynamical_correlator_entropy) no longer uses it.

# compute_entropy(b=None), a geometric mean over the bonds, lived here. It
# had no caller, and disagreed with the arithmetic mean MPS.get_entropy()
# returns (0 as soon as one bond was unentangled), so it was removed.


def _is_ed_state(wf):
    from .edtk.edchain import State
    return isinstance(wf,State)


def _length(self):
    """The number of sites of a chain or of its ED object"""
    from .densitymatrix import _codes
    return len(_codes(self))


def compute_entropy_single(self,psi,b=1):
    """Compute entanglement entropy in a bond"""
    ns = _length(self)
    # Bond b is the cut between sites b-1 and b, so with sites indexed
    # 0..ns-1 the valid range is 1..ns-1 -- which is exactly what
    # MPS.get_entropy(b=None) loops over (bonds 1..ns-1). The guard
    # used to read b>self.ns, one too far: b==ns slipped through to
    # ITensor, whose own check calls abort(), killing the whole process
    # with an uncatchable SIGABRT instead of reporting a bad index (the
    # "python" backend raised a plain IndexError for the same call).
    if b<1 or b>=ns:
        raise IndexError("bond %s is out of range: this chain has %d "
                "sites, so its bonds are 1..%d (bond b is the cut "
                "between sites b-1 and b)"%(repr(b),ns,ns-1))
    if _is_ed_state(psi):
        # the vector of the state as site arrays, cut as those of an MPS
        from .densitymatrix import _ed_arrays
        return _array_entropies(_ed_arrays(self,psi))[b-1]
    # The entropy belongs to the ray, so cut the normalized state: v2 and v3
    # take -sum w ln w over the raw Schmidt weights, and a state of norm^2 4
    # came out up to 3.5 too high there while "python" (which normalizes)
    # was exact (2026-10-23 hole hunt, finding 4). A unit-norm state, every
    # solver output, is left untouched.
    from . import mpsinterop
    psi = mpsinterop.native(self,psi) # on this chain's current sites
    n2 = psi.dot(psi).real
    if not n2>0.: raise ValueError("bond entropy of a zero state")
    if abs(n2-1.)>1e-12: psi = psi*(1./np.sqrt(n2))
    if self.itensor_version=="julia_live":
        # below the normalization, like the session backends: entropy.jl
        # sums -w ln w over the raw two-site Schmidt weights
        from .mpsjulialive import entropy as entjl
        return np.abs(entjl.bond_entropy(psi,b))
    return np.abs(self._session.bond_entropy(psi.cpp_handle,b))



# On itensor_version="python" and 3 the entropy at every bond is read by one
# sweep of the orthogonality centre (all_bond_entropies) instead of one
# norm, one copy and one position(b) from scratch per bond, O(L chi^3)
# instead of O(L^2 chi^3). Set to False to take the per-bond loop: that is
# the reference the sweep is checked against
# (tests/test_audit_2026_12_13_readers.py,
# tests/test_audit_2026_12_23_readers2.py).
ONE_SWEEP = True


def _array_entropies(arrays):
    """The entropy at every bond of the normalized state of the site arrays
    (left link, site, right link): a QR sweep makes every site but the first
    right-orthonormal, and a second one moves the centre to the right. The
    singular values of its R factor are the Schmidt values of the bond.
    Nothing is truncated; weights below 1e-12 are left out of the sum, as in
    Chain.bond_entropy."""
    A = list(arrays)
    if not any(np.any(a.imag) for a in A): A = [a.real for a in A]
    R = np.ones((1,1))
    for k in range(len(A)-1,0,-1):
        M = np.tensordot(A[k],R,axes=(2,0))
        l,d,r = M.shape
        Q,X = np.linalg.qr(M.reshape(l,d*r).conj().T)
        A[k] = Q.conj().T.reshape(-1,d,r)
        R = X.conj().T
    C = np.tensordot(A[0],R,axes=(2,0)) # the centre, which holds the norm
    norm = np.linalg.norm(C)
    if not (np.isfinite(norm) and norm>0.):
        raise ValueError("bond entropy of a zero state")
    C = C/norm
    out = []
    for k in range(len(A)-1): # the bond right of site k
        l,d,r = C.shape
        X = np.linalg.qr(C.reshape(l*d,r),mode="r")
        p = np.linalg.svd(X,compute_uv=False)**2
        p = p/np.sum(p)
        p = p[p>1e-12]
        out.append(np.abs(np.sum(p*np.log(p))))
        C = np.tensordot(X,A[k+1],axes=(1,0))
    return np.array(out)


def all_bond_entropies(self,wf):
    """The entropy at every bond b = 1..ns-1 (the cut between sites b-1
    and b), in that order, each one compute_entropy_single(self,wf,b) of
    the normalized state. One sweep on "python", where the centre moves one
    bond at a time and each bond is cut by the same two-site SVD as
    Chain.bond_entropy, and on v3, over the exported site arrays
    (_array_entropies), as on ED, over those of its vector. v2 and julia_live
    keep the per-bond route."""
    from .mode import resolve_mode
    if _is_ed_state(wf):
        from .densitymatrix import _ed_arrays
        return _array_entropies(_ed_arrays(self,wf))
    if not (ONE_SWEEP and self.itensor_version in ("python",3)
            and getattr(self,"ns",0)>=2 and resolve_mode(self)!="ED"):
        return np.array([wf.get_bond_entropy(b-1,b)
            for b in range(1,self.ns)])
    if self.itensor_version==3:
        from . import mpsinterop
        wf = mpsinterop.native(self,wf) # as compute_entropy_single
        return _array_entropies(mpsinterop.export_arrays(wf))
    from .pyitensor.tensor import commonIndex
    from .pyitensor.svd import svd
    from . import mpsinterop
    wf = mpsinterop.native(self,wf) # as compute_entropy_single
    n2 = wf.dot(wf).real # as compute_entropy_single
    if not n2>0.: raise ValueError("bond entropy of a zero state")
    if abs(n2-1.)>1e-12: wf = wf*(1./np.sqrt(n2))
    session = self._session
    psi = wf.cpp_handle.copy() # position() must not move the caller's state
    check = getattr(session,"_check_wf_sites",None)
    if check is not None: check(psi,"bond_entropy")
    sites = session.sites
    out = []
    for b in range(1,self.ns):
        psi.position(b)
        twosite = psi.A(b)*psi.A(b+1)
        left_link = commonIndex(psi.A(b),psi.A(b-1)) if b>1 else None
        left_inds = ([left_link] if left_link else []) + [sites.si(b)]
        _,_,_,spectrum = svd(twosite,left_inds,cutoff=0.0,maxdim=None)
        SvN = 0.0
        for p in spectrum.eigs():
            if p>1e-12:
                SvN += -p*np.log(p)
        out.append(np.abs(SvN))
    return np.array(out)


def bond_entropy(self,wf=None,i=0,j=1,T=0.,mode="DMRG"):
    """The entropy at the bond of the adjacent sites i and j, in the state wf,
    by default the ground state. At T>0 it is that of the sites left of the
    bond in the thermal state, from their density matrix, so for a block of up
    to densitymatrix.BLOCK_MAXDIM states"""
    # validate the site indices the caller actually passed, before they
    # are collapsed into a single bond index by max() -- otherwise the
    # error message points at a bond the caller never named
    ns = _length(self)
    for k in (i,j):
        if not (0<=k<ns):
            raise IndexError("site %s is out of range: this chain has %d "
                    "sites, indexed 0..%d"%(repr(k),ns,ns-1))
    if abs(i-j)==1: # use the DMRG approach
        if T: return _thermal_entropy(self,T,list(range(max(i,j))),wf,mode,
                "get_bond_entropy")
        if wf is None: wf = self.get_gs(mode=mode)
        return compute_entropy_single(self,wf,b=max([i,j]))
    else: raise ValueError("get_bond_entropy needs two adjacent sites "
            "(|i-j|==1), got i=%s, j=%s"%(repr(i),repr(j)))
#    from .densitymatrix import reduced_dm_projective
#    dm = reduced_dm_projective(self,wf,i=i,j=j) # compute density matrix
#    return entropy_dm(dm,normalize=True) # return the entropy


def _unit_state(wf):
    """The state divided by its norm; the entropy belongs to the ray"""
    n2 = wf.dot(wf).real
    if not n2>0.: raise ValueError("entropy of a zero state")
    if abs(n2-1.)>1e-12: wf = wf*(1./np.sqrt(n2))
    return wf


def _state(self,wf,mode="DMRG"):
    """The normalized state wf on this chain, the ground state for None"""
    if wf is None: wf = self.get_gs(mode=mode)
    if not _is_ed_state(wf):
        # on this chain, since wf.aMb reads wf.MBO: a sector state on a dense
        # chain built the charge-changing projectors on its sector chain
        from . import mpsinterop
        wf = mpsinterop.native(self,wf)
    return _unit_state(wf)


def _thermal_entropy(self,T,i,wf,mode,name):
    """The entropy of the site i, or of the sites of a list, in the thermal
    state"""
    _check_thermal(self,wf,name)
    from .densitymatrix import thermal_dms
    return entropy_dm(thermal_dms(self,T,i,mode=mode)[0])


def _check_thermal(self,wf,name):
    if wf is not None: raise ValueError(name+" takes a state or a "
            "temperature, not both")
    if not self.is_hermitian(self.hamiltonian):
        from .capabilities import REFUSAL
        raise REFUSAL(name+" at T>0 needs a Hermitian Hamiltonian: the "
                "density matrix of a non-Hermitian one is not Hermitian and "
                "has no entropy")


def pair_entropy(self,wf=None,i=0,j=1,T=0.,mode="DMRG"):
    """The entropy of the sites i and j together with the rest, in the state
    wf, by default the ground state, or in the thermal state at T>0. i and j
    can be lists of sites"""
    from .densitymatrix import reduced_dm_projective
    if T and np.ndim(i)==0 and np.ndim(j)==0 and range(_length(self))[i] \
            ==range(_length(self))[j]: j = [] # one site
    if T: return _thermal_entropy(self,T,
            list(np.atleast_1d(i))+list(np.atleast_1d(j)),wf,mode,
            "get_pair_entropy")
    # normalized like site_entropy: a state of norm^2 4 raised, and one of
    # norm^2 1.0004 passed the trace check and came out 1.1e-4 too high
    wf = _state(self,wf,mode)
    dm = reduced_dm_projective(self,wf,i=i,j=j) # compute density matrix
    return entropy_dm(dm,normalize=False) # return the entropy


def site_entropy(self,wf=None,i=0,T=0.,mode="DMRG"):
    """The entropy of the site i with the rest, or of all the sites of a list
    i together, in the state wf, by default the ground state, or in the
    thermal state at T>0"""
    from .densitymatrix import reduced_dm_projective
    if T: return _thermal_entropy(self,T,i,wf,mode,"get_site_entropy")
    wf = _state(self,wf,mode) # on this chain, of norm one
    dm = reduced_dm_projective(self,wf,i=i,j=None) # compute density matrix
    return entropy_dm(dm,normalize=False) # return the entropy


def mutual_information(self,wf=None,i=0,j=1,T=0.,mode="DMRG"):
    """Compute the mutual information of the sites i and j, or of two lists of
    sites, in the state wf, by default the ground state, or in the thermal
    state at T>0"""
    from .densitymatrix import site_and_pair_dms, thermal_dms
    if T:
        _check_thermal(self,wf,"get_mutual_information")
        di,dj,dij = thermal_dms(self,T,i,j,mode=mode)
        return entropy_dm(di) + entropy_dm(dj) - entropy_dm(dij)
    wf = _state(self,wf,mode)
    di,dj,dij = site_and_pair_dms(self,wf,i,j) # one contraction for the three
    return entropy_dm(di) + entropy_dm(dj) - entropy_dm(dij)



def entropy_dm(dm,normalize=False):
    from scipy.linalg import eigvalsh
    if np.abs(1.-np.trace(dm))>1e-3:
        raise ValueError("this density matrix is not normalized (trace = "
                +str(np.trace(dm))+", expected 1); its entropy is not "
                "meaningful")
    ds = eigvalsh(dm) # compute eigenvalues
    # Relative floor, only to drop roundoff (including negative eigenvalues).
    # An absolute 1e-6 dropped the -p ln p of a real weight p<=1e-6, so a
    # nearly product site with p=5.6e-7 gave 5.6e-7 for an exact 8.6e-6.
    ds = ds[ds>1e-14*np.max(np.abs(ds))]
    if normalize: 
        n = dm.shape[0]
        norm = np.log(n) # normalize
    else: norm = 1.
    return -np.sum(ds*np.log(ds))/norm # return the entropy


def central_charge(wf):
    """Compute the central charge of a wavefunction assuming it is critical"""
    L = _length(wf.MBO) # number of sites
    sr = all_bond_entropies(wf.MBO,wf) # entropy at bonds 1..L-1
    ls = np.array(range(1,L)) # lengths
    # S = c/6 log(2L/pi sin(pi l/L)) + const, J.Stat.Mech.0406:P06002,2004.
    # Linear in (c, const), so solved as a linear least-squares problem,
    # deterministic and with the same minimum the old random-start minimizer
    # found (identical to 6 digits on XX chains of 8, 20 and 40 sites). On a
    # short chain the alternating even/odd term dominates and that minimum
    # can be negative: -0.63 on the 8-site Heisenberg chain.
    x = np.log(2*L/np.pi*np.sin(np.pi*ls/L))/6.
    A = np.array([x,np.ones(len(x))]).T
    return np.linalg.lstsq(A,sr,rcond=None)[0][0] # return central charge

