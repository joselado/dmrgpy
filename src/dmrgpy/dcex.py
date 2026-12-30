import numpy as np
from . import operatornames


def get_cached_excited_states(self,n=20,scale=10.0,**kwargs):
    """Wrapper around self.get_excited_states(purify=False,...) that
    reuses a previous excited-state search on the same chain instance
    when the (n,scale,gram_schmidt) settings match. The excited states
    themselves don't depend on the two operators A,B being correlated,
    so computing them again for every dynamical_correlator(name=(A,B))
    call on the same Hamiltonian -- e.g. looping over several operator
    pairs, as several examples/dynamical_correlator/*_excited scripts do
    -- used to rerun the whole O(n) sequential DMRG excited-state search
    from scratch each time. The cache is invalidated by
    Many_Body_Chain.restart()/set_hamiltonian (see manybodychain.py),
    since a new Hamiltonian changes what "the excited states" means, and
    the key carries the solver parameters (groundstate.solver_key), since
    a basis solved at one maxm/nsweeps/cutoff is not the answer at
    another: a convergence loop over maxm used to reuse the first basis
    for every value. It deliberately does not carry the ground state.
    The basis's first vector is whatever state the session held when it
    was built (Chain::excited_states seeds from it) and the rest are the
    lowest states orthogonal to it, so at a degenerate ground state the
    basis holds the whole manifold whenever the search finds the
    partners, and dynamical_correlator() measures from whichever state
    the chain holds, reprojected onto the basis, with a span check
    (_reference_coefficients) for when it does not.

    The third entry of the cache is a dict for what depends on the basis
    and H only (_reduced_basis), so that it goes wherever the basis goes."""
    from .groundstate import solver_key
    from .edtk.edchain import EDchain
    # the ED chain (edtk/dynamics.py) comes through here too, and has no
    # solver parameters
    params = solver_key(self) if hasattr(self,"maxm") else None
    # nex above the dimension of the space, or of the conserved sector, is
    # the whole spectrum, the exact answer; get_excited_states refuses n
    # above it, so it is cut here
    if isinstance(self,EDchain): n = min(n,self.get_hamiltonian().shape[0])
    else:
        from .excited import hilbert_dimension,sector_dimension
        dim = sector_dimension(self)
        if dim is None: dim = hilbert_dimension(self)
        if dim: n = min(n,dim)
    # the keywords too: a crude search is not the answer of a finer one
    key = (n,scale,getattr(self,"excited_gram_schmidt",False),params,
           repr(sorted(kwargs.items())))
    cache = getattr(self,"_dcex_excited_cache",None)
    if cache is not None and cache[0]==key:
        return cache[1]
    # the basis has to hold the state measured, one set by hand too
    held = {} if isinstance(self,EDchain) else dict(from_held=True)
    result = self.get_excited_states(n=n,purify=False,scale=scale,**held,
                                     **kwargs)
    self._dcex_excited_cache = (key,result,{})
    return result


def dynamical_correlator(self,name="XX",i=0,j=0,delta=2e-2,
        nex=20,es=np.linspace(-1.0,10.0,1000),scale=10.0,**kwargs):
    """
    Compute dynamical correlator with excited states with DMRG
    """
#    self.gs_energy()
#    name = operatornames.str2MO(self,name)
#    task = {"dynamical_correlator_excited":"true",
#            "scale_lagrange_excited":str(scale),
#            "nexcited":str(nex),
#            }
#    self.task = task # override tasks
#    name[0] = name[0].get_dagger()
#    self.execute(lambda: name[0].write(name="dc_multioperator_i.in"))
#    self.execute(lambda: name[1].write(name="dc_multioperator_j.in"))
#    self.execute( lambda : taskdmrg.write_tasks(self)) # write tasks
#    self.execute( lambda : self.run()) # run calculation
#    # now read the data
#    eex = self.get_file("EXCITED.OUT").T[0] # excitation energies
#    eex = eex[1:len(eex)] - eex[0] # substract GS energy
#    cs = self.get_file("EXCITED_OVERLAPS.OUT") # overlaps with GS
#    c1 = cs[:,0] + 1j*cs[:,1] # first overlap
#    c2 = cs[:,2] - 1j*cs[:,3] # second overlap
    # compute the two correlators. "scale" here used to be silently
    # dropped (never forwarded to get_excited_states, due to this
    # function's own "scale" kwarg shadowing it) -- now passed through
    # explicitly, with the default kept at 10.0 to match what
    # get_excited_states_dmrg's own default actually was, so this fix
    # doesn't change default behavior, only lets a caller-supplied
    # scale= finally take effect.
    if _every_level(self,nex):
        # the search for the levels of a non-Hermitian H wants a larger space
        # than their number, and the sum over all of them is the resolvent
        from .nonhermitian.dynamics import dynamical_correlator_non_hermitian
        import warnings
        warnings.warn("get_dynamical_correlator(submode='EX'): nex=%d takes "
            "every level of this non-Hermitian Hamiltonian, whose sum is the "
            "resolvent, so submode='CVM_explicit' is used instead%s"%(nex,
            "" if not kwargs else ", without the keyword(s) "
            +", ".join(sorted(kwargs))),RuntimeWarning,stacklevel=4)
        return dynamical_correlator_non_hermitian(self,
                name=operatornames.str2MO(self,name,i=i,j=j),es=es,delta=delta)
    esex,wsex = get_cached_excited_states(self,n=nex,scale=scale,**kwargs)
    kept = self._dcex_excited_cache[2] # what depends on the basis and H only
    # normalize name= first: a documented string ("ZZ" with i=/j=) used to
    # reach name[0].get_dagger() as a bare str and die with
    # "AttributeError: 'str' object has no attribute 'get_dagger'"
    name = operatornames.str2MO(self,name,i=i,j=j)
    A,B = name[0].get_dagger(),name[1] # operators
    if not kept: kept.update(_reduced_basis(self,wsex))
    U = kept["U"]
    if not kept["hermitian"]:
        return _non_hermitian(self,wsex,U,kept["Hred"],A,B,es,delta)
    esex,C = kept["levels"] # column n of C: raw-basis coefficients of |n>
    # from now on we operate with numpy arrays
    #
    # The reference state is the chain's own ground state, reprojected onto
    # the rediagonalized basis, d_n = <n|wf0>. It used to be wsex[0], the
    # lowest vector of this basis, which the basis alone decides: at a
    # degenerate ground state that is whichever member the search grew
    # from, so EX ignored set_gs() and get_kondo_spectrum(n_gs>1) returned
    # the n_gs=1 value for every member, anywhere in [1, 2] against the
    # manifold average 1.5 (2026-09-24b hole hunt, finding 15). The basis
    # stays cached: it holds the state the session had when it was built
    # plus the lowest states orthogonal to it, so a member of a degenerate
    # manifold set later lies in its span (to 1e-14 on the crossing chain
    # of that finding), and _reference_coefficients raises when a state
    # does not. At a unique ground state the chain's state is the basis's
    # lowest vector and the two agree to roundoff (4e-15 measured).
    d = _reference_coefficients(self,wsex,C)
    # A and B enter through their elements with the reference only, one
    # sandwich per basis state and operator. The reference changes with
    # set_gs() on one cached basis, so these are formed at every call.
    wfa = np.conjugate(C.T)@_reference_elements(self,A,wsex) # <n|A^dag|wf0>
    wfb = np.conjugate(C.T)@_reference_elements(self,B,wsex) # <n|B|wf0>
    c1,c2 = np.conjugate(wfa),wfb # <wf0|A|n>, <n|B|wf0>
    # transitions from the reference's own energy, <wf0|H|wf0> in this
    # basis, the ED references' convention (each initial state measured
    # from its own energy); it is esex[0] at a unique ground state
    e_ref = float(np.real(np.vdot(d,esex*d)))
    eex = esex - e_ref # difference
    es,adv = dcex(eex,c1,c2,es=es,delta=delta) # return correlator
    es,ret = dcex(eex,c2,c1,es=es,delta=-delta) # return correlator
    out = 1j*(adv-ret)/(2.*np.pi)
    _warn_missing_weight(self,A,B,d,wfa,wfb,eex,es,delta,out)
    return es,out # return correlator



def _every_level(self,nex):
    """Whether nex takes every level, or all but one, of a non-Hermitian H on
    an MPS backend"""
    from .edtk.edchain import EDchain
    from .excited import space_dimension
    if isinstance(self,EDchain) or self.is_hermitian(self.hamiltonian):
        return False
    dim = space_dimension(self)
    return dim is not None and nex>dim-2


def _warn_missing_weight(self,A,B,d,wfa,wfb,eex,es,delta,curve):
    """Warn when the poles of the states beyond the basis, all above the
    highest excitation of eex, carry more than 1 - CAPTURED_WARN of the
    correlator of A^dagger|GS> and B|GS>, the elastic line left out, and the
    frequencies es come near them, or when they can move the curve by more
    than CURVE_WARN of its peak (_left_out). The weight is
    sum_n |<n|B|GS>|^2 over the basis against |B|GS>|^2, and for a pair the
    product of the two."""
    from .edtk.edchain import State
    if len(es)==0: return
    ref = self.get_gs()
    missing,weight,vs = 1.,1.,[]
    for op,x in ((A,wfa),(B,wfb)):
        if isinstance(ref,State): v = _ed_matrix(self,op)@ref.v
        else: v = op*ref
        vs.append(v)
        total = np.real(_overlap(v,v))/np.real(ref.dot(ref))
        elastic = abs(np.vdot(d,x))**2
        if not total-elastic > 1e-10*total: return # only the elastic line
        left = max(0.,total-np.sum(np.abs(x)**2))
        missing *= left/(total-elastic)
        weight *= left
    missing,weight = np.sqrt(missing),np.sqrt(weight)
    if _vanishes(_overlap(*vs),_overlap(vs[0],vs[0]),_overlap(vs[1],vs[1]),
                 delta,curve): return
    near = np.max(es) >= np.max(eex) - 3.*abs(delta)
    error = _left_out(es,delta,[np.max(eex)],[weight],curve)
    if not (near and missing > 1.-CAPTURED_WARN) and error <= CURVE_WARN:
        return
    import warnings
    from .taskdmrg import _caller_stacklevel
    warnings.warn("submode='EX': the %d states of the sum leave out %.2g%% of "
            "the spectral weight, which is above the excitation energy %.3g of "
            "the highest one and can move the curve by up to %.2g of its peak. "
            "Raise nex, or take submode='CVM', 'KPM' or 'TD' "
            "for these frequencies"%(len(eex),100*missing,np.max(eex),error),
            RuntimeWarning,stacklevel=_caller_stacklevel())


# The largest error that the states beyond the basis can give the curve,
# relative to its peak, above which EX warns
CURVE_WARN = 0.03


# A correlator below this part of its operators' weights is zero: the states
# of DMRG break the symmetry at 1e-7
ZERO_PAIR = 1e-5


def _overlap(a,b):
    """<a|b> of two states, or of two ED vectors"""
    return np.vdot(a,b) if isinstance(a,np.ndarray) else a.dot(b)


def _vanishes(ab,aa,bb,delta,curve):
    """Whether a pair has no correlator by symmetry: the curve is zero, and so
    is its whole weight ab = <A B>, next to those of A^dagger|n> and B|n>"""
    scale = np.sqrt(np.real(aa)*np.real(bb))
    return abs(ab) <= ZERO_PAIR*scale and \
            np.max(np.abs(curve)) <= ZERO_PAIR*scale/(np.pi*abs(delta))


def _left_out(es,delta,tops,weights,curve):
    """The largest change of the curve on es from lines of width delta with
    the given weights, each anywhere above its excitation energy of tops,
    relative to the peak of the curve. A line below the frequency asked can
    sit on it, and one above gives the tail of its Lorentzian."""
    es = np.asarray(es,dtype=float)
    gap = np.maximum(np.asarray(tops)[:,None]-es[None,:],0.)
    line = np.asarray(weights)[:,None]*abs(delta)/np.pi/(gap**2+delta**2)
    error,peak = np.max(np.sum(line,axis=0)),np.max(np.abs(curve))
    if not error > 0.: return 0.
    return float(error/peak) if peak > 0. else np.inf


# The Boltzmann weight of the highest state of the basis, relative to Z,
# above which thermal_correlator warns: the states left out come next.
THERMAL_WEIGHT_TOL = 1e-3


def thermal_correlator(self,name,T,delta=2e-2,nex=20,
        es=np.linspace(-1.0,10.0,1000),scale=10.0,**kwargs):
    """submode="EX" at T>0, sum_nm p_n <n|A|m><m|B|n> delta(w-E_m+E_n) with
    n and m in the nex lowest eigenstates and p_n = e^{-E_n/T}/Z over them.
    The initial states need T well below the energy of the highest one, which
    is checked; the lines to states above it are missing, as at T=0."""
    from .edtk.edchain import EDchain
    from .excited import space_dimension
    from .edtk.dynamics import _add_pairs
    from .edtk.polesum import PoleSum
    ed = isinstance(self,EDchain)
    if not ed:
        from . import groundstate
        if groundstate.state_supplied(self): # the basis would grow from it
            self = groundstate.ground_state_clone(self)
    es = np.asarray(es,dtype=float)
    _,ws = get_cached_excited_states(self,n=nex,scale=scale,**kwargs)
    kept = self._dcex_excited_cache[2]
    if not kept: kept.update(_reduced_basis(self,ws))
    if not kept["hermitian"]: raise NotImplementedError(
            "get_dynamical_correlator: T>0 needs a Hermitian Hamiltonian")
    e,C = kept["levels"]
    p = np.exp(-(e-e[0])/T)
    p = p/np.sum(p)
    dim = space_dimension(self)
    if p[-1]>THERMAL_WEIGHT_TOL and (dim is None or len(e)<dim):
        import warnings
        warnings.warn("submode='EX' at T=%g: the highest of the %d states has "
                "a Boltzmann weight of %.1e, so the states left out count; "
                "raise nex" % (T,len(e),p[-1]),RuntimeWarning,stacklevel=5)
    def elements(op):
        if ed: O = _ed_elements(_ed_matrix(self,op),ws)
        else: O = np.array([[a.aMb(op,b) for b in ws] for a in ws])
        return np.conjugate(C.T)@O@C
    A,B = [elements(x) for x in operatornames.str2MO(self,name)]
    s = PoleSum(es,delta,len(e)**2,e[0]-e[-1],e[-1]-e[0])
    _add_pairs(s,e,e,A,B,p)
    out = delta*s.result()/np.pi
    if len(es) and (dim is None or len(e)<dim):
        _warn_thermal_weight(self,name,ws,C,e,p,A,B,es,delta,out,T)
    return es,out


def _weights(us,vs,c):
    """<u_n|v_n> for the columns n of c, the coefficients on the lists us, vs"""
    G = np.array([[_overlap(a,b) for b in vs] for a in us])
    out = np.sum(np.conjugate(c)*(G@c),axis=0)
    return np.real(out) if us is vs else out


def _warn_thermal_weight(self,name,ws,C,e,p,A,B,es,delta,curve,T):
    """_warn_missing_weight at T>0: the lines from each populated state |n> to
    the states above the basis, whose weight is that of B|n> and A^dagger|n>
    outside of the basis and which start at the highest level minus E_n"""
    from .edtk.edchain import State
    pop = np.flatnonzero(p>THERMAL_WEIGHT_TOL)
    # the basis states that the populated ones are made of
    raw = np.flatnonzero(np.max(np.abs(C[:,pop]),axis=1)>1e-6)
    weight,vectors,c = p[pop].copy(),[],C[np.ix_(raw,pop)]
    A0,B0 = operatornames.str2MO(self,name)
    for op,kept in ((A0.get_dagger(),np.sum(np.abs(A[pop,:])**2,axis=1)),
                    (B0,np.sum(np.abs(B[:,pop])**2,axis=0))):
        if isinstance(ws[0],State):
            M = _ed_matrix(self,op)
            vs = [M@ws[k].v for k in raw]
        else: vs = [op*ws[k] for k in raw]
        vectors.append(vs)
        weight *= np.sqrt(np.maximum(_weights(vs,vs,c)-kept,0.))
    U,V = vectors
    if _vanishes(*[np.sum(p[pop]*_weights(x,y,c)) for x,y in
                   ((U,V),(U,U),(V,V))],delta,curve): return
    error = _left_out(es,delta,e[-1]-e[pop],weight,curve)
    if error <= CURVE_WARN: return
    import warnings
    from .taskdmrg import _caller_stacklevel
    warnings.warn("submode='EX' at T=%g: the lines from the populated states to "
            "the ones above the %d of the sum can move the curve by up to %.2g "
            "of its peak; raise nex, or leave submode out"%(T,len(e),error),
            RuntimeWarning,stacklevel=_caller_stacklevel())


def _reduced_basis(self,ws):
    """What the EX correlator needs of the basis ws and of H alone, as a
    dict: "U", the S-orthonormal directions of the basis, "Hred", H on
    them, "hermitian", whether H is Hermitian, and then "levels", the
    energies and the raw-basis coefficients C (one column per state) of H
    rediagonalized in the span."""
    h = self.hamiltonian # Hamiltonian
    n = len(ws) # number of states
    # Matrix representations in the raw nex-state basis returned by the
    # excited-state search, WITHOUT assuming it is orthonormal: DMRG
    # excited states are only approximately orthogonal even after
    # Gram-Schmidt (each MPS is separately bond-truncated). wfi.aMb(Op,wfj)
    # is a direct <i|Op|j> sandwich: applying Op to wfj first would need a
    # variational compression at bond dimension maxm for every element.
    Sop = np.array([[ws[a].dot(ws[b]) for b in range(n)] for a in range(n)])
    from .edtk.edchain import State
    if isinstance(ws[0],State):
        # ED vectors: one sparse matrix for all the elements, since aMb
        # builds it again at every call
        from .algebra import algebra
        M = _ed_matrix(self,h)
        Hop = _ed_elements(M,ws)
        hermitian = algebra.is_hermitian(M)
    else:
        Hop = np.array([[ws[a].aMb(h,ws[b]) for b in range(n)] for a in range(n)])
        hermitian = self.is_hermitian(h)
    # H is diagonalized in this (possibly non-orthogonal) basis via the
    # generalized eigenvalue problem Hc=eSc, solved by canonical (Loewdin)
    # orthogonalization rather than scipy.linalg.eigh(Hop,b=Sop) directly:
    # that call needs a Cholesky factorization of Sop and either raises
    # LinAlgError ("leading minor ... not positive definite") or silently
    # returns a spurious huge-magnitude eigenvalue when Sop is
    # (near-)singular -- confirmed directly, e.g. a 2-state basis with
    # overlap 0.999999999 already produces a spurious eigenvalue of
    # ~1.3e9. Near-linear-dependence among the nex excited states is
    # expected in practice (nex requested past what the bond dimension can
    # resolve as distinct, or a genuine physical degeneracy), so this isn't
    # a hypothetical edge case: it's exactly the situation the old
    # gram_smith()+remove_none() combination used to guard against, by
    # dropping near-zero-norm directions during orthogonalization.
    # Diagonalizing Sop and keeping only directions above a relative
    # tolerance reproduces that same protection: U's columns are an
    # explicitly S-orthonormal (U^H Sop U = 1) basis for the
    # well-conditioned part of the original nex-dim space, so Hop
    # transforms into a smaller, genuinely orthonormal basis where a plain
    # (non-generalized) eigh is exact and numerically safe.
    from scipy.linalg import eigh
    sval,svec = eigh(Sop)
    keep = sval>1e-8*np.max(sval)
    U = svec[:,keep]/np.sqrt(sval[keep])
    Hred = np.conjugate(U.T)@Hop@U
    out = {"U":U,"Hred":Hred,"hermitian":hermitian}
    if hermitian:
        e,vs = eigh(Hred) # well-conditioned, ordinary eigenvalue problem
        out["levels"] = (e,U@vs)
    return out


def _reference_elements(self,op,ws):
    """<a|op|wf0>/||wf0|| for every state a of the raw basis ws, wf0 the
    chain's ground state: one sandwich per state on MPS, one sparse product
    on ED vectors."""
    from .edtk.edchain import State
    ref = self.get_gs()
    nrm = np.sqrt(np.real(ref.dot(ref)))
    if isinstance(ref,State):
        v = _ed_matrix(self,op)@ref.v
        return np.array([np.sum(np.conjugate(w.v)*v) for w in ws])/nrm
    return np.array([w.aMb(op,ref) for w in ws])/nrm


def _non_hermitian(self,ws,U,Hred,Ad,B,es,delta):
    """The EX correlator of a non-Hermitian H, a Lehmann sum over the
    levels of H in the span of the basis ws, in the house convention of
    the non-Hermitian CVM (nonhermitian/dynamics.py): <GS|A (z-H)^-1 B|GS>
    with <GS| the conjugate of the right ground state, and (z-H)^-1 =
    sum_n |R_n><L_n|/(z-E_n), <L_n|R_m> = delta_nm. Hred is H in the
    S-orthonormal coordinates U of the basis, and Ad is A^dagger. The
    Hermitian route
    diagonalized Hred with eigh, which reads one triangle of a matrix that
    is not Hermitian, and took <n| for the bra of B|GS>; on the
    non-reciprocal chain of 6 sites with the whole Fock space as basis it
    was 0.88 off against a peak of 0.91
    (docs/nh_eigensolver_plan/ex_non_hermitian.py).

    The bra <L_n| of B|GS>: on ED vectors the true left eigenvector of the
    level (_true_left_states), so that a truncated basis drops the poles
    it does not hold and keeps the exact residues of the others; on MPS
    the left vector of the projected problem, P L_n with P the projector
    on the span, whose residue differs by <L_n|(1-P)B|GS> for a non-normal
    H, until the left states of the MPS solver are wired (a Fable read of
    2026-12-01, standing in for the author). With nex=20 on that chain the
    sum over the 20 lowest levels with their true left states is 9.5e-3
    from the exact correlator, and the projected one 0.16. On MPS a
    warning names the weight of B|GS> that the span holds, when it is
    below CAPTURED_WARN. The left vectors of the projected problem are
    taken as the inverse of the right ones, so that they stay
    biorthonormal inside a degenerate level."""
    from .algebra import algebra
    esex,YR = np.linalg.eig(Hred)
    o = algebra.eigen_order(esex)
    esex,YR = esex[o],YR[:,o]
    cond = np.linalg.cond(YR)
    if not cond<1e8:
        import warnings
        warnings.warn("submode='EX': the right eigenvectors of H in the span "
                "of the basis have a condition number of %.1e, so a level is "
                "near a defective one (an exceptional point), and the residues "
                "of its poles, of order this number, cancel between near "
                "poles; submode='CVM' inverts (z-H) without eigenvectors"
                %cond,RuntimeWarning,stacklevel=4)
    YL = np.conjugate(np.linalg.inv(YR).T) # YL^dag YR = 1
    C,CL = U@YR,U@YL # raw-basis coefficients of the right and left states
    # the reference: its S-orthonormal coordinates p, and its own
    # Rayleigh quotient in the span
    p = _reference_projection(self,ws,U)
    wf0 = U@p # the reference, in the raw basis
    e_ref = np.vdot(p,Hred@p)/np.vdot(p,p)
    wfa = _reference_elements(self,Ad,ws) # its conjugate contracts as <wf0|A
    c1 = [np.conjugate(wfa).dot(C[:,k]) for k in range(C.shape[1])]
    from .edtk.edchain import State
    if isinstance(ws[0],State): # ED vectors: the true left states
        V = np.array([w.v for w in ws]).T # the raw basis as columns
        R = V@C # the right states in the full space
        L = _cached_left_states(self,esex,R)
        bgs = _ed_matrix(self,B)@(V@wf0) # B|GS> in the full space
        c2 = [np.vdot(L[:,k],bgs) for k in range(C.shape[1])]
        ags = _ed_matrix(self,Ad)@(V@wf0) # and A^dagger|GS>
        # their parts on the levels left out, by the projector 1 - R L^dagger
        left = (ags-L@(np.conjugate(R.T)@ags),bgs-R@np.array(c2))
    else:
        left = None
        wfb = _reference_elements(self,B,ws)
        c2 = [np.conjugate(CL[:,k]).dot(wfb) for k in range(C.shape[1])]
        kappa = np.linalg.norm(YL,axis=0)*np.linalg.norm(YR,axis=0)
        _warn_captured(self,B,U,wfb,float(np.max(kappa)))
    eex = esex-e_ref
    es,adv = dcex(eex,c1,c2,es=es,delta=delta)
    es,ret = dcex(eex,c2,c1,es=es,delta=-delta)
    out = 1j*(adv-ret)/(2.*np.pi)
    if left is not None and len(es) and not _vanishes(np.vdot(ags,bgs),
            np.vdot(ags,ags),np.vdot(bgs,bgs),delta,out):
        error = _left_out(es,delta,[np.max(np.real(eex))],
                [np.linalg.norm(left[0])*np.linalg.norm(left[1])],out)
        if error > CURVE_WARN:
            import warnings
            from .taskdmrg import _caller_stacklevel
            warnings.warn("submode='EX': the levels above the %d of the sum "
                    "can move the curve by about %.2g of its peak; raise nex, "
                    "or take submode='CVM'"%(len(eex),error),RuntimeWarning,
                    stacklevel=_caller_stacklevel())
    return es,out


# On MPS the residue of a kept pole differs from the true one by
# <L_n|(1-P)B|GS>, at most kappa_n sqrt(1-captured) of ||B|GS>||, with
# captured the weight of B|GS> in the span. A warning names both when the
# weight is below CAPTURED_WARN or the bound above RESIDUE_WARN. The weight
# alone missed the case it was picked for: on the 6-site non-reciprocal
# chain on "python" with nex=20 the span held 0.97 to 0.99 of the weight
# and the correlator was 0.62 off against a peak of 0.91, at kappa 4 to 30.
CAPTURED_WARN = 0.9
RESIDUE_WARN = 0.1


def _ed_matrix(self,op):
    """The matrix of op on the EDchain self."""
    return self.MO2matrix(op)


def _ed_elements(M,ws):
    """<a|M|b> over the ED vectors ws for the sparse matrix M, formed as
    State.aMb forms each element (the sum of conj(a.v)*(M@b.v)), with one
    product M@b.v per vector."""
    Mv = [M@w.v for w in ws]
    return np.array([[np.sum(np.conjugate(a.v)*Mv[b]) for b in range(len(ws))]
                     for a in ws])


def _cached_left_states(self,esex,R):
    """_true_left_states, kept with the cached basis: the left states
    depend on the basis and on H only, so a second operator pair on the
    same basis costs no diagonalization of H^dagger (a dense eig, 2.1 s at
    dimension 1024). The key is the cached basis itself (the object
    get_cached_excited_states keeps, replaced whenever the basis is), and
    the levels it gave."""
    base = getattr(self,"_dcex_excited_cache",None)
    cache = getattr(self,"_dcex_left_cache",None)
    if (base is not None and cache is not None and cache[0] is base[1]
            and np.array_equal(cache[1],esex)):
        return cache[2]
    L = _true_left_states(self,esex,R)
    if base is not None: self._dcex_left_cache = (base[1],np.array(esex),L)
    return L


# The measured left states of _true_left_states: a left residual or a
# biorthogonality error above this (relative to the scale of the levels,
# and to 1) means the left states of a kept level were not all found.
LEFT_CHECK_TOL = 1e-6


def _left_candidates(esex,el,win):
    """The indices of the left values el (eigenvalues of H^dagger) that
    pair_left_right needs for the kept levels esex: every one whose
    conjugate lies inside the window win of a kept level, which holds
    the left states of every copy of the level, and in any case one
    distinct left value per kept level, the nearest by an assignment, so
    that a degenerate level whose copies are split by more than the
    window (an ill-conditioned level carries an error of eps times its
    kappa) still has as many left states as right ones."""
    from scipy.optimize import linear_sum_assignment
    D = np.abs(np.asarray(esex)[:,None]-np.conjugate(np.asarray(el))[None,:])
    near = set(np.flatnonzero(D.min(axis=0)<=win).tolist())
    near |= set(int(j) for j in linear_sum_assignment(D)[1])
    return sorted(near)


def _true_left_states(self,esex,R):
    """The left eigenvectors of H for the levels esex whose right states
    are the columns of R (ED vectors), as columns L with L^dag R = 1
    inside each level: the eigenvectors of H^dagger taken by their
    eigenvalue, every one whose conjugate lies in the tie window of a
    kept level, paired with the right ones by
    algebra.blockdavidson.pair_left_right (nearest conjugate value, each
    used once, the left states of a level rotated inside its group).

    They were the n+6 lowest states of H^dagger in eigen_order, whose
    order inside a set of levels with one real part is reversed with
    respect to H (Im conj(E) = -Im E): when such a set at the cut had more
    than six members beyond the kept ones, the left states of a kept level
    were missing. The call raised an opaque ValueError, or, with part of
    the left states of a degenerate level present, returned left states
    that are not left eigenvectors and wrong residues with no warning
    (nex=31 to 33 on the 6-site PT-symmetric XX chain, 2026-12-06 hole
    hunt, finding nh-5). Below algebra.maxsize the whole spectrum of
    H^dagger is at hand, from the full diagonalization lowest_states
    already did; above it the ARPACK search is widened until it holds the
    whole set of levels that share the real part of the cut. The result
    is measured, left residual and L^dag R = 1, and a failure raises."""
    import scipy.linalg as dlg
    from .algebra import algebra
    from .algebra.blockdavidson import pair_left_right,_tie_window
    h = self.get_hamiltonian() # the EDchain's matrix
    hd = algebra.dagger(h)
    n,dim = R.shape[1],R.shape[0]
    esex = np.asarray(esex)
    win = _tie_window(esex)
    if dim<=algebra.maxsize:
        hdd = hd.toarray() if hasattr(hd,"toarray") else np.asarray(hd)
        el,Lc = dlg.eig(hdd)
    else:
        # the ARPACK search, widened until its values pass the real part
        # of the cut, so that the set of levels sharing it is whole
        top = float(np.max(esex.real))
        k = min(dim,n+6)
        kcap = max(k,dim-2-algebra._extra_states) # what eigs can return
        while True:
            el,vl = algebra.lowest_states(hd,n=k)
            el = np.asarray(el)
            Lc = np.array([np.asarray(v).reshape(-1) for v in vl]).T
            if k>=kcap or np.max(el.real)>top+win: break
            k = min(kcap,2*k)
    sel = _left_candidates(esex,el,win)
    el,Lc = np.asarray(el)[sel],Lc[:,sel]
    Lc = Lc/np.linalg.norm(Lc,axis=0)
    R = R/np.linalg.norm(R,axis=0)
    ra = np.linalg.norm(h@R-R*esex,axis=0)
    rl = np.linalg.norm(hd@Lc-Lc*el,axis=0)
    groups,X,kappa,assigned = pair_left_right(esex,ra,el,rl,
            np.conjugate(Lc.T)@R,np.conjugate(Lc.T)@Lc)
    L = np.zeros(R.shape,dtype=complex)
    for (ri,li),Xg in zip(groups,X):
        L[:,ri] = Lc[:,li]@Xg
    # the measurement: left eigenvectors, biorthonormal to R
    scale = max(float(np.max(np.abs(esex))),float(np.ptp(esex.real)),1e-300)
    nl = np.linalg.norm(L,axis=0)
    resl = np.linalg.norm(hd@L-L*np.conjugate(esex),axis=0)/nl/scale
    bio = np.max(np.abs(np.conjugate(L.T)@R-np.eye(n)))
    if not (np.max(resl)<=LEFT_CHECK_TOL and bio<=LEFT_CHECK_TOL):
        raise ValueError(
            "submode='EX': the left states of the %d kept levels could not "
            "be formed (largest left residual %.1e of the scale of the "
            "levels, largest error of L^dag R = 1 %.1e). The levels that "
            "share the real part of the cut, Re E = %.6g, are not all "
            "available; take nex at the edge of a set of levels with one "
            "real part, or submode='CVM'"
            %(n,float(np.max(resl)),bio,float(np.max(esex.real))))
    return L # <L_n|R_n> = 1 for the unit R_n, which the columns of R are


def _warn_captured(self,B,U,wfb,kappa):
    """Warn when the span of the basis holds less than CAPTURED_WARN of
    the weight of B|GS>, ||P B|GS>||^2 / <GS|B^dag B|GS> from the
    S-orthonormal coordinates U and one expectation value, or when kappa
    (the largest condition number of the levels in the span) times
    sqrt(1-captured) is above RESIDUE_WARN."""
    import warnings
    ref = self.get_gs()
    nrm2 = float(np.real(ref.dot(ref)))
    full = float(np.real(ref.aMb(B.get_dagger()*B,ref)))/nrm2
    if not full>0.: return
    q = np.conjugate(U.T)@wfb
    captured = float(np.real(np.vdot(q,q)))/full
    bound = kappa*np.sqrt(max(0.,1.-captured))
    if captured<CAPTURED_WARN or bound>RESIDUE_WARN:
        warnings.warn("submode='EX': the basis of nex excited states holds "
                "%.3f of the weight of B|GS>, and with condition numbers of "
                "the levels up to %.3g the residues of the kept poles can be "
                "off by up to %.2g of ||B|GS>||: for a non-Hermitian H on "
                "MPS they carry the coupling to the rest of the space, so "
                "raise nex or take submode='CVM'"%(captured,kappa,bound),
                RuntimeWarning,stacklevel=4)


def _reference_projection(self,ws,U):
    """p_k = <e_k|wf0>/||wf0|| on the S-orthonormal directions e_k =
    sum_a U[a,k]|a> of the raw basis ws, checked to lie in their span
    (||p||^2 = 1) as _reference_coefficients does."""
    ref = self.get_gs()
    nrm = np.sqrt(np.real(ref.dot(ref)))
    o = np.array([ws[a].dot(ref) for a in range(len(ws))])/nrm
    p = np.conjugate(U.T)@o
    _check_span(float(np.real(np.vdot(p,p))))
    return p


def _check_span(weight):
    if abs(weight-1.0)>REFERENCE_SPAN_TOL:
        raise ValueError(
            "submode='EX' measures from the chain's ground state expressed "
            "in its cached excited-state basis, and that state lies outside "
            "the basis: its weight in it is %.8f, not 1 (tolerance %g). "
            "This happens when the state was set with set_gs() or "
            "set_initial_wf() after the basis was built, or when the solver "
            "parameters changed since; the basis is cached per Hamiltonian "
            "(Many_Body_Chain._dcex_excited_cache, cleared by "
            "set_hamiltonian()), so clear it, or raise nex so the basis "
            "holds the state."%(weight,REFERENCE_SPAN_TOL))


# How far the chain's state may lie outside the span of the cached basis:
# 1 - ||d||^2 is the fraction of the reference the basis cannot represent,
# and the correlator loses that weight. A state in the span gives 1e-14 (a
# unique ground state, or a member of a manifold the basis holds); what
# this catches is a state the basis never saw, e.g. one set with set_gs()
# after the basis was built from a different one.
REFERENCE_SPAN_TOL = 1e-6


def _reference_coefficients(self,ws,C):
    """d_n = <n|wf0>/||wf0||, the chain's ground state in the orthonormal
    rediagonalized basis |n> = sum_a C[a,n]|a> of the raw MPS basis ws,
    checked to lie in its span (||d||^2 = 1)."""
    ref = self.get_gs() # the chain's state (cheap: current by now)
    nrm = np.sqrt(np.real(ref.dot(ref)))
    o = np.array([ws[a].dot(ref) for a in range(len(ws))])/nrm
    d = np.conjugate(C.T)@o
    _check_span(float(np.real(np.vdot(d,d))))
    return d


def dcex(eex,c1,c2,es=np.linspace(-1.0,10.0,300),delta=1e-1):
    """
    Compute a dynamical correlator with excitation energies and
    matrix elements
    """
    if len(eex)!=len(c1): raise ValueError("eex has %d energies but c1 has %d matrix elements" % (len(eex),len(c1))) # something wrong
    if len(eex)!=len(c2): raise ValueError("eex has %d energies but c2 has %d matrix elements" % (len(eex),len(c2))) # something wrong
    if es is None: es = np.linspace(-1.0,np.max(np.real(eex)),2000)
    out = np.zeros(len(es),dtype=np.complex128) # output
    out = [] # empty list
    out = 0.0j # initialize
    for i in range(len(eex)): # loop over excited states
        out = out + c1[i]*c2[i]/(es-eex[i]+1j*delta) # dynamical correlator
    return es,out # return 








