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
    (_reference_coefficients) for when it does not."""
    from .groundstate import solver_key
    # the ED chain (edtk/dynamics.py) comes through here too, and has no
    # solver parameters
    params = solver_key(self) if hasattr(self,"maxm") else None
    key = (n,scale,getattr(self,"excited_gram_schmidt",False),params)
    cache = getattr(self,"_dcex_excited_cache",None)
    if cache is not None and cache[0]==key:
        return cache[1]
    result = self.get_excited_states(n=n,purify=False,scale=scale,**kwargs)
    self._dcex_excited_cache = (key,result)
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
    esex,wsex = get_cached_excited_states(self,n=nex,scale=scale,**kwargs)
    wsex_raw = wsex # the MPS of the basis, for the reprojection below
    # normalize name= first: a documented string ("ZZ" with i=/j=) used to
    # reach name[0].get_dagger() as a bare str and die with
    # "AttributeError: 'str' object has no attribute 'get_dagger'"
    name = operatornames.str2MO(self,name,i=i,j=j)
    A,B = name[0].get_dagger(),name[1] # operators
    h = self.hamiltonian # Hamiltonian
    n = len(wsex) # number of states
    # Matrix representations in the raw nex-state basis returned by the
    # excited-state search, WITHOUT assuming it is orthonormal: DMRG
    # excited states are only approximately orthogonal even after
    # Gram-Schmidt (each MPS is separately bond-truncated). wfi.aMb(Op,wfj)
    # (a direct <i|Op|j> sandwich contraction) replaces what used to be
    # wfi.dot(Op*wfj): the latter first applies Op to wfj as an
    # intermediate MPS, requiring a variational compression/fit at bond
    # dimension maxm for every one of the nex^2 matrix elements -- aMb
    # needs no such intermediate MPS (and thus no compression error) for
    # any of Sop/Aop/Bop/Hop.
    Sop = np.array([[wsex[a].dot(wsex[b]) for b in range(n)] for a in range(n)])
    Aop = np.array([[wsex[a].aMb(A,wsex[b]) for b in range(n)] for a in range(n)])
    Bop = np.array([[wsex[a].aMb(B,wsex[b]) for b in range(n)] for a in range(n)])
    Hop = np.array([[wsex[a].aMb(h,wsex[b]) for b in range(n)] for a in range(n)])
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
    if not self.is_hermitian(h):
        return _non_hermitian(self,wsex_raw,U,Hred,Aop,Bop,es,delta)
    esex,vs = eigh(Hred) # well-conditioned, ordinary eigenvalue problem
    C = U@vs # column n: raw-basis coefficients of rediagonalized state |n>
    wsex = C.T # coefficients back in the original nex-state basis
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
    d = _reference_coefficients(self,wsex_raw,C)
    wf0 = C@d # the reference, in the raw nex-state basis
    wfa = Aop@wf0 # A times ground state
    wfb = Bop@wf0 # B times ground state
    c1 = [np.conjugate(wfa).dot(wfi) for wfi in wsex] # matrix element
    c2 = [np.conjugate(wfi).dot(wfb) for wfi in wsex] # matrix element
    # transitions from the reference's own energy, <wf0|H|wf0> in this
    # basis, the ED references' convention (each initial state measured
    # from its own energy); it is esex[0] at a unique ground state
    e_ref = float(np.real(np.vdot(d,esex*d)))
    eex = esex - e_ref # difference
    es,adv = dcex(eex,c1,c2,es=es,delta=delta) # return correlator
    es,ret = dcex(eex,c2,c1,es=es,delta=-delta) # return correlator
    return es,1j*(adv-ret)/(2.*np.pi) # return correlator





def _non_hermitian(self,ws,U,Hred,Aop,Bop,es,delta):
    """The EX correlator of a non-Hermitian H in the span of the basis ws,
    in the house convention of the non-Hermitian CVM
    (nonhermitian/dynamics.py): <GS|A (z-H)^-1 B|GS> with <GS| the
    conjugate of the right ground state, and (z-H)^-1 = sum_n
    |R_n><L_n|/(z-E_n) over the right and left eigenvectors of H in the
    span, <L_n|R_m> = delta_nm. Hred is H in the S-orthonormal coordinates
    U of the basis. The Hermitian route diagonalized Hred with eigh, which
    reads one triangle of a matrix that is not Hermitian, and took <n| for
    the bra of B|GS>; on the non-reciprocal chain of 6 sites with the
    whole Fock space as basis it was 0.88 off against a peak of 0.91
    (docs/nh_eigensolver_plan/ex_non_hermitian.py). The left vectors are
    taken as the inverse of the right ones, so that they stay
    biorthonormal inside a degenerate level."""
    from .algebra import algebra
    esex,YR = np.linalg.eig(Hred)
    o = algebra.eigen_order(esex)
    esex,YR = esex[o],YR[:,o]
    YL = np.conjugate(np.linalg.inv(YR).T) # YL^dag YR = 1
    C,CL = U@YR,U@YL # raw-basis coefficients of the right and left states
    # the reference: its S-orthonormal coordinates p, its coefficients
    # d_n = <L_n|wf0> on the right states, and its own Rayleigh quotient
    p = _reference_projection(self,ws,U)
    d = np.conjugate(YL.T)@p
    wf0 = U@p # the reference, in the raw basis
    e_ref = np.vdot(p,Hred@p)/np.vdot(p,p)
    wfa = Aop@wf0 # as in the Hermitian route: its conjugate contracts as <wf0|A
    wfb = Bop@wf0
    c1 = [np.conjugate(wfa).dot(C[:,k]) for k in range(C.shape[1])]
    c2 = [np.conjugate(CL[:,k]).dot(wfb) for k in range(C.shape[1])]
    eex = esex-e_ref
    es,adv = dcex(eex,c1,c2,es=es,delta=delta)
    es,ret = dcex(eex,c2,c1,es=es,delta=-delta)
    return es,1j*(adv-ret)/(2.*np.pi)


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
    if es is None: es = np.linspace(-1.0,np.max(eex),2000)
    out = np.zeros(len(es),dtype=np.complex128) # output
    out = [] # empty list
    out = 0.0j # initialize
    for i in range(len(eex)): # loop over excited states
        out = out + c1[i]*c2[i]/(es-eex[i]+1j*delta) # dynamical correlator
    return es,out # return 








