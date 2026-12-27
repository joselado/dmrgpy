import numpy as np
import scipy.linalg as lg
from ..multioperatortk.charge import conserving_part


# the documented enumerations get_correlation_matrix dispatches over, kept
# here so the dispatcher and the "you typo'd it" message cannot drift apart
DM_MODES = ("simple","fast","explicit","full")
DM_BASES = ("electron","Nambu")
CT_MODES = ("explicit","full","sweep","fold","batched")


def nambu_operators(operators):
    """(X, partner): the list closed under the dagger that basis="Nambu"
    stands for, the given operators and then the dagger of each one whose
    dagger is not in the list; partner[a] is the index of the operator that
    the a-th added one is the dagger of. The eigenvalues of the correlation
    matrix come in pairs (nu, 1 - nu) on a closed list only."""
    from ..multioperator import MultiOperator
    operators = list(operators)
    if not all(isinstance(o,MultiOperator) for o in operators):
        raise TypeError("get_correlation_matrix: basis=\"Nambu\" adds the "
                "daggers of operators=, which must be operators of the "
                "chain (such as fc.C[i]), not MPOs")
    added,partner = [],[]
    for i,o in enumerate(operators):
        d = o.get_dagger()
        if any((d-p).is_zero() for p in operators): continue
        added.append(d)
        partner.append(i)
    return operators+added,partner


def _charge_groups(self,operators=None,basis="electron",dmmode=None,wf=None,
                   T=0.,**kwargs):
    """(operators, groups) in a conserved sector: the list of the matrix and
    the indices of its operators for each charge that they carry. None when
    there is no sector, when one charge holds them all, or when an operator
    has no definite charge. An ED state wf= keeps the space it was made in,
    so its own sector decides: one of the full space can mix the charges."""
    sector = getattr(self,"conserved_sector",None)
    if not sector: return None
    if T==0. and getattr(wf,"mode",None)=="ED":
        sector = getattr(wf.MBO,"conserved_sector",None)
        if not sector: return None
    if basis not in DM_BASES or dmmode=="full": return None
    if operators is None:
        from .. import fermionchain
        modes = fermionchain.electron_modes(self)
        if modes is None: return None
        operators = modes[0]
        if basis=="Nambu": operators = modes[0]+modes[1]
    elif basis=="Nambu": operators = nambu_operators(operators)[0]
    from ..multioperator import MultiOperator
    from ..multioperatortk.charge import charge_components
    if not all(isinstance(o,MultiOperator) for o in operators): return None
    names = tuple(sorted(sector))
    groups = dict()
    for i,o in enumerate(operators):
        parts = charge_components(self,o,names)
        if parts is None or len(parts)!=1: return None
        groups.setdefault(next(iter(parts)),[]).append(i)
    if len(groups)<2: return None
    return list(operators),list(groups.values())


def _of_the_thermal_state(self,T):
    """The chain whose thermal average at T is the one asked of this chain:
    itself, or on a Spinon_Chain the one projected on one particle per
    site"""
    if T>0. and hasattr(self,"_thermal_chain"): return self._thermal_chain(T)
    return self


def get_correlation_matrix(self,T=0.,**kwargs):
    """Compute the correlation matrix of a finite temperature state: T>0 is
    the exact trace on ED by default, and with mode="DMRG" the average of
    the purified state (thermalmps.py)"""
    self = _of_the_thermal_state(self,T)
    if T!=0. and kwargs.get("mode")=="DMRG" and self.get_mode()=="DMRG":
        from ..thermalmps import thermal_correlation_matrix
        return thermal_correlation_matrix(self,T,**{k:v for k,v in
                                          kwargs.items() if k!="mode"})
    blocks = _charge_groups(self,T=T,**kwargs)
    if blocks is not None:
        # <X_i^dagger X_j> is zero between operators of different charge,
        # and the product is not an operator of the sector
        operators,groups = blocks
        kwargs = {k:v for k,v in kwargs.items() if k!="basis"}
        cm = np.zeros((len(operators),)*2,dtype=np.complex128)
        for g in groups:
            kwargs["operators"] = [operators[i] for i in g]
            cm[np.ix_(g,g)] = get_correlation_matrix(self,T=T,**kwargs)
        return cm
    if T==0.: return get_correlation_matrix_zeroT(self,**kwargs)
    else: return get_correlation_matrix_finiteT(self,T=T,**kwargs)



def get_correlation_matrix_finiteT(self,T=1.,n=None,**kwargs):
    """Correlation matrix Tr[e^{-H/T} X_i^dagger X_j]/Tr e^{-H/T}, ED
    only, by the routes of vevtk.thermalvev.thermal_vev_ex: the full trace
    by default, for a Hermitian and a non-Hermitian H, and the
    Boltzmann-weighted sum of the matrices of the n lowest eigenstates
    (get_correlation_matrix_zeroT with wf=eigenstate) with n= below the
    dimension or when a symmetry block is above algebra.maxsize (then n=10
    by default), for a Hermitian H. `**kwargs` (operators=, basis=,
    dmmode=, ...) are those of get_correlation_matrix_zeroT.

    A truncated sum whose highest-included state still carries
    non-negligible Boltzmann weight raises RuntimeError instead of
    silently returning a wrong average -- pass a larger n= in that case."""
    from ..edtk.eigenblocks import full_trace
    if not T>0.: raise ValueError("get_correlation_matrix: T must be >= 0, "
                                  "got T=%r" % (T,))
    ed = self._ed_reader() # refuses a chain with no Hamiltonian
    rho = full_trace(ed,T,n=n)
    if rho is not None: return _thermal_pairs(self,ed,rho,**kwargs)
    return _boltzmann_sum(self,ed,T,n,"get_correlation_matrix",
            lambda wf: get_correlation_matrix_zeroT(self,wf=wf,**kwargs))


def _boltzmann_sum(self,ed,T,n,caller,measure):
    """sum_k p_k measure(k) over the n (default 10) lowest eigenstates k of
    ED, for an H too large for the full trace. It raises when the highest one
    still has weight."""
    dim = ed.get_hamiltonian().shape[0] # dimension of the space (the sector)
    n_used = min(10 if n is None else int(n),dim)
    truncated = n_used<dim # did we actually leave out any eigenstates?
    (es,wfs) = self.get_excited_states(mode="ED",n=n_used)
    es = es - np.min(es) # with respect to the GS
    P = np.exp(-es/T) # Boltzmann probabilities
    P = P/np.sum(P) # normalize
    if truncated and P[-1]>1e-6*np.max(P):
        raise RuntimeError(
            caller+": the "+str(n_used)+" excited states "
            "computed do not capture the full Boltzmann weight at T="+str(T)+
            " (highest included state has relative weight "+str(P[-1]/np.max(P))+
            " of the largest). Pass a larger n= to include more excited states.")
    return sum(p*measure(wf) for p,wf in zip(P,wfs))


def _thermal_pairs(self,ed,rho,operators=None,basis="electron",dmmode=None,
                   mode=None,**kwargs):
    """Tr[rho X_i^dagger X_j] of an eigenblocks.ThermalState, with the
    keywords and the default operators of get_correlation_matrix_zeroT.
    Every dmmode names the same matrix here. A non-Hermitian H gives a
    matrix that is not Hermitian, so there every entry is computed."""
    from .. import fermionchain
    from ..algebra.algebra import dagger,is_hermitian
    if kwargs:
        raise TypeError("get_correlation_matrix: at T>0 the keywords %s "
                        "are not read" % ", ".join(sorted(kwargs)))
    if basis not in DM_BASES or dmmode not in (None,)+DM_MODES:
        raise ValueError("get_correlation_matrix: basis=%r, dmmode=%r; "
                "expected one of %s and one of %s, or None"
                % (basis,dmmode,DM_BASES,DM_MODES))
    if operators is None:
        modes = fermionchain.electron_modes(self)
        if modes is None:
            raise ValueError("get_correlation_matrix: this chain (%s) is not "
                    "fermionic, so there is no default set of operators; "
                    "pass operators= explicitly" % type(self).__name__)
        operators = modes[0]
        if basis=="Nambu": operators = modes[0]+modes[1]
    elif dmmode=="full" and not _is_own_C(self,operators):
        raise ValueError("get_correlation_matrix: dmmode=\"full\" is the "
                "matrix of the chain's own C operators; leave dmmode unset")
    elif basis=="Nambu": operators = nambu_operators(operators)[0]
    if getattr(ed,"_sector_cols",None) is None: # each operator once
        X = [ed.obj2matrix(o) for o in operators]
        Xd = [dagger(x) for x in X]
        pair = lambda i,j: Xd[i]@X[j]
    else: # only the product keeps the charge of the sector
        dag = [o.get_dagger() for o in operators]
        def pair(i,j):
            X = conserving_part(self,dag[i]*operators[j])
            return None if X is None else ed.obj2matrix(X)
    n = len(operators)
    herm = is_hermitian(ed.get_hamiltonian())
    cm = np.zeros((n,n),dtype=np.complex128)
    for i in range(n):
        for j in range(i if herm else 0,n):
            op = pair(i,j) # None where the entry is zero
            if op is not None: cm[i,j] = rho.trace(op)
            if herm: cm[j,i] = np.conjugate(cm[i,j])
    return cm




def get_correlation_matrix_zeroT(self,operators=None,
                              basis ="electron", 
                              dmmode=None,
                              wf=None,**kwargs):
    """Compute the correlation matrix of a ground state"""
    from .. import fermionchain
    if basis not in DM_BASES: # a typo here would silently give the
        # electron basis (the old `else` branch below served both
        # "electron" and "you typo'd it"), i.e. a wrong matrix rather
        # than a message
        raise ValueError("get_correlation_matrix: basis=%s is not "
                "recognized; expected one of %s"
                %(repr(basis),", ".join(repr(m) for m in DM_BASES)))
    if operators is not None and basis=="Nambu":
        operators = nambu_operators(operators)[0]
    if dmmode is not None and dmmode not in DM_MODES:
        # checked here, before get_gs(), so a misspelling doesn't cost a
        # full ground-state solve before it is reported
        raise ValueError("get_correlation_matrix: dmmode=%s is not "
                "recognized; expected one of %s, or None to auto-select"
                %(repr(dmmode),", ".join(repr(m) for m in DM_MODES)))
    if dmmode=="full" and basis=="Nambu":
        dmmode="fast"
        print("C++ mode not implemented with Nambu basis")
    if dmmode=="full" and operators is not None and \
            not _is_own_C(self,operators):
        # "full" is the matrix <Cdag_i C_j> of the chain's own C and never
        # reads operators=, so it would answer for other operators than
        # the ones passed; checked before get_gs(), like the typo above
        raise ValueError("get_correlation_matrix: dmmode=\"full\" computes "
                "<Cdag_i C_j> of the chain's own C operators only, and the "
                "operators= passed are not those; use dmmode=\"explicit\", "
                "or leave dmmode unset")
#    print(dmmode)
    if wf is None: wf = self.get_gs(**kwargs) # compute ground state
    elif set(kwargs) - {"mode"}: # the keywords go to get_gs only, which
        # wf= skips (mode= of the solve is moot there): a typo of
        # operators= returned the matrix of the whole chain
        raise TypeError("get_correlation_matrix: with wf= the keywords %s "
                        "are not read" % ", ".join(sorted(set(kwargs)
                                                          - {"mode"})))
    else: # a state of another backend, session or storage
        from .. import mpsinterop
        wf = mpsinterop.native(self,wf) # on this chain's current sites
    wf = wf.normalize() # normalize wavefunction
    # the default is resolved *after* the wavefunction exists, because it
    # is resolved against what that wavefunction can actually do (see
    # _default_dmmode) rather than against which backend this chain was
    # built with, and against the operators= it is asked for
    auto = dmmode is None
    if auto:
        dmmode = _default_dmmode(self,wf,basis,operators)
    if operators is None: # no operators provided
        modes = fermionchain.electron_modes(self)
        if modes is not None:
            if basis=="Nambu": operators = modes[0]+modes[1]
            else: operators = modes[0] # just normal basis
        else:
            raise ValueError("get_correlation_matrix: no operators= given "
                    "and this chain (%s) is not fermionic, so there is no "
                    "default set of single-fermion operators to build the "
                    "correlation matrix from -- pass operators= explicitly"
                    %type(self).__name__)
    if auto and dmmode!="full": # one sweep for every pair, when it serves
        cm = correlation_matrix_pairs(operators,wf,self)
        if cm is not None: return cm
    # create the matrix
    if dmmode=="simple":
        return correlation_matrix_clean(operators,wf,self)
    elif dmmode=="fast":
        return correlation_matrix_fast(operators,wf)
    elif dmmode=="explicit":
        return correlation_matrix_explicit(operators,wf,self)
    elif dmmode=="full":
        from ..edtk.edchain import State
        if isinstance(wf,State) or not _C_of_sites(self):
            # an ED state has no session to sweep it, and the sweep has the
            # C of spinless sites only, in their order; the matrix is the
            # same one
            return correlation_matrix_explicit(operators,wf,self)
        return cpp_correlation_matrix(wf)
    else: # unreachable: dmmode was validated against DM_MODES above
        raise ValueError("get_correlation_matrix: dmmode=%s is not "
                "recognized; expected one of %s, or None to auto-select"
                %(repr(dmmode),", ".join(repr(m) for m in DM_MODES)))
    n = len(operators)
    cm = np.zeros((n,n),dtype=np.complex128)
    for i in range(n):
        A = self.get_dagger(operators[i])
        for j in range(i,n):
            B = operators[j]
            wf1 = B*wf # first operator
            wf2 = A*wf1 # second operator
            out = wf.dot(wf2) # overlap
            cm[i,j] = out
            cm[j,i] = np.conjugate(out)
    return cm # return matrix



def correlation_matrix_explicit(operators,wf,self):
    """Compute the correlation entropy using a version that works
    for Julia ITensor. An entry that changes the charge of the sector of
    the chain self is zero."""
    n = len(operators) # number of operators
    As = operators # operators
    Bs = [A.get_dagger() for A in As] # dagger operators
    m = np.zeros((n,n),dtype=np.complex128) # initialize
    for i in range(n):
        for j in range(i,n):
            C = conserving_part(self,Bs[i]*As[j],wf) # operator
            if C is None: continue
            cij = wf.aMb(C,wf) # overlap
            m[i,j] = cij # original
            m[j,i] = np.conjugate(cij) # conjugate
    return m



def correlation_matrix_pairs(operators,wf,self):
    """The matrix <X_i^dagger X_j> of one- and two-site products from one
    sweep of the state (correlator.sweep_vevs), or None when the sweep does
    not serve this state or one of the operators, and the caller takes
    another route. Exact, without the truncated X_i*wf of the route
    "fast"."""
    if getattr(wf,"cpp_handle",None) is None: return None # an ED state
    from .. import correlator
    n = len(operators)
    # operators that are long sums (c_k of a chain) expand into many
    # products per pair, and there applying each one to the state is cheaper
    if sum(len(getattr(o,"op",())) for o in operators)>4*n: return None
    dag = [self.get_dagger(o) for o in operators]
    pairs = [(i,j) for i in range(n) for j in range(i,n)]
    ops = [conserving_part(self,dag[i]*operators[j],wf) for (i,j) in pairs]
    pairs = [p for (p,o) in zip(pairs,ops) if o is not None] # the rest is 0
    out = correlator.sweep_vevs(self,[o for o in ops if o is not None],wf=wf)
    if out is None: return None
    cm = np.zeros((n,n),dtype=np.complex128)
    for (i,j),c in zip(pairs,out):
        cm[i,j] = c
        cm[j,i] = np.conjugate(c)
    return cm



def correlation_matrix_clean(operators,wf,self):
    """Compute the correlation matrix of a wavefunction with the fastest 
    algorithm"""
    # create the matrix
    n = len(operators)
    cm = np.zeros((n,n),dtype=np.complex128)
    for i in range(n):
        A = self.get_dagger(operators[i])
        for j in range(i,n):
            B = operators[j]
            wf1 = B*wf # first operator
            wf2 = A*wf1 # second operator
            out = wf.dot(wf2) # overlap
            cm[i,j] = out
            cm[j,i] = np.conjugate(out)
    return cm # return matrix

def correlation_matrix_fast(operators,wf):
    """Compute the correlation matrix of a wavefunction with the fastest 
    algorithm"""
    # create the matrix
    n = len(operators)
    wfs = [o*wf for o in operators] # compute all the wavefunctions
    cm = np.zeros((n,n),dtype=np.complex128)
    for i in range(n):
        for j in range(i,n):
            out = wfs[i].dot(wfs[j]) # overlap
            cm[i,j] = out
            cm[j,i] = np.conjugate(out)
    return cm # return matrix



## High order correlation entropy


def get_highorder_correlation_matrix(self,operators=None,wf=None,T=0.,
                                     **kwargs):
    """The two-particle density matrix <X_i^dag X_j^dag X_l X_k> of the
    ground state, or of the ray of the state wf, with the pairs i<j as rows
    and k<l as columns. For the chain's own C it is read off the four-point
    tensor (_pairs_from_tensor) where that tensor comes from one engine;
    otherwise every entry of the upper triangle is one expectation value.
    T>0 gives the thermal average, by default on DMRG (thermalmps.py). On ED
    n= is the number of lowest eigenstates in the average, as in
    get_correlation_matrix, when H is too large for the full trace."""
    from .. import fermionchain, groundstate, mpsinterop
    if not T>=0.: raise ValueError("get_highorder_correlation_matrix: T must "
                                   "be >= 0, got T=%r" % (T,))
    if T>0.:
        if wf is not None: raise ValueError("get_highorder_correlation_matrix:"
                " give wf= or T=, not both")
        return _pairs_thermal(_of_the_thermal_state(self,T),T,operators,
                              **kwargs)
    if wf is None: wf = self.get_gs(**kwargs) # compute ground state
    wf = mpsinterop.native(self,wf) # on this chain's current sites
    wf = groundstate.unit_copy(wf) # as get_correlation_matrix
    if operators is None:
        modes = fermionchain.electron_modes(self)
        if modes is not None: operators = modes[0]
        else: # same shape as get_correlation_matrix_zeroT's own default
            raise ValueError("get_highorder_correlation_matrix: no "
                    "operators= given and this chain (%s) has no default "
                    "set of single-fermion operators -- pass operators= "
                    "explicitly"%type(self).__name__)
    if not _four_point_serves(wf,operators):
        return _pairs_explicit(wf,operators,self)
    cm = _pairs_from_tensor(get_four_correlation_tensor(wf))
    dev = np.sum(np.abs(cm-np.conjugate(cm.T))) # non-Hermitian part
    if dev>1e-4: # internal consistency: this matrix must come out Hermitian
        raise RuntimeError("get_highorder_correlation_matrix: the resulting "
                "matrix is not Hermitian (|M-M^dag| summed to "+str(dev)+
                ", tolerance 1e-4)")
    return cm # return matrix


def _pairs_thermal(self,T,operators=None,mode="DMRG",n=None):
    """Tr[rho X_i^dag X_j^dag X_l X_k], i<j and k<l, rho = e^{-H/T}/Z: with
    the ED density matrix, or as the overlaps of X_l X_k on the purified
    state on DMRG"""
    if operators is None:
        from ..fermionchain import electron_modes
        operators = (electron_modes(self) or (None,))[0]
        if operators is None: raise ValueError(
                "get_highorder_correlation_matrix: this chain (%s) is not "
                "fermionic; pass operators= explicitly" % type(self).__name__)
    no = len(operators)
    pairs = [(i,j) for i in range(no) for j in range(i+1,no)]
    right = [operators[l]*operators[k] for (k,l) in pairs]
    if self.get_mode(mode=mode)=="DMRG":
        if n is not None: raise TypeError("get_highorder_correlation_matrix: "
                "n= is the number of eigenstates of mode=\"ED\"")
        from ..thermalmps import thermal_overlaps
        return thermal_overlaps(self,T,right)
    from ..algebra.algebra import is_hermitian
    from ..edtk.eigenblocks import full_trace
    ed = self._ed_reader()
    rho = full_trace(ed,T,n=n)
    if rho is None:
        return _boltzmann_sum(self,ed,T,n,"get_highorder_correlation_matrix",
            lambda wf: get_highorder_correlation_matrix(self,wf=wf,
                                                        operators=operators))
    herm = is_hermitian(ed.get_hamiltonian()) # else neither is the matrix
    cm = np.zeros((len(pairs),)*2,dtype=np.complex128)
    for a in range(len(pairs)):
        for b in range(a if herm else 0,len(pairs)):
            X = conserving_part(self,right[a].get_dagger()*right[b])
            if X is None: continue
            cm[a,b] = rho.trace(ed.obj2matrix(X))
            if herm: cm[b,a] = np.conjugate(cm[a,b])
    return cm


def _four_point_serves(wf,operators):
    """True when get_four_correlation_tensor(wf) is the tensor of
    `operators` and an engine computes it as a whole. The tensor is the one
    of the C of the state's chain, so `operators` must be exactly those, on
    spinless fermion sites or on native spinful sites only. The per-tuple
    routes ("full", "explicit", the only one of an ED state) evaluate more
    expectation values than _pairs_explicit does."""
    if getattr(wf,"cpp_handle",None) is None \
            and getattr(wf,"jlmps",None) is None: return False # an ED state
    if not _is_own_C(wf.MBO,operators): return False
    sites = set(str(s) for s in wf.MBO.sites)
    ctmode = _four_correlation_tensor_default_ctmode(wf)
    if ctmode=="sweep": return sites=={"0"}
    return ctmode in ("batched","fold") and sites in ({"0"},{"1"})


def _pairs_from_tensor(T):
    """<c+_i c+_j c_l c_k>, i<j and k<l, from T[i,j,k,l] = <c+_i c_j c+_k c_l>
    by one anticommutation: T[i,k,j,l] for j!=k, and -T[i,l,j,k] for j!=l.
    k<l, so one of the two always holds, and no correlation matrix enters."""
    T = np.asarray(T)
    I,J = np.triu_indices(T.shape[0],1) # the pairs i<j, i the slow index
    cm = np.array(T[I[:,None],I[None,:],J[:,None],J[None,:]],
                  dtype=np.complex128)
    r,c = np.nonzero(J[:,None]==I[None,:]) # j==k
    cm[r,c] = -T[I[r],J[c],J[r],I[c]]
    return cm


def _pairs_explicit(wf,operators,self=None):
    """<X_i^dag X_j^dag X_l X_k>, i<j and k<l, one expectation value per
    entry of the upper triangle. The matrix is Hermitian for any X."""
    n = len(operators)
    pairs = [(i,j) for i in range(n) for j in range(i+1,n)]
    dag = [o.get_dagger() for o in operators]
    left = [dag[i]*dag[j] for (i,j) in pairs]
    right = [operators[l]*operators[k] for (k,l) in pairs]
    cm = np.zeros((len(pairs),len(pairs)),dtype=np.complex128)
    for a in range(len(pairs)):
        for b in range(a,len(pairs)):
            X = conserving_part(self,left[a]*right[b],wf)
            if X is None: continue
            out = wf.aMb(X,wf) # overlap
            cm[a,b] = out
            cm[b,a] = np.conjugate(out)
    return cm


def entropy_density(dm):
    """Compute the entropy density"""
    from scipy.linalg import eigh
    (es,ws) = eigh(dm) # compute
    ws = ws.T # transpose
    d = 0. # initialize
    for i in range(len(es)):
        e = es[i]
        w = ws[i] ; w2 = np.abs(w)**2
        if e>1e-8:
            d = d + e*np.log(e)*w2
    return -d




def cpp_correlation_matrix(wf):
    """Compute the correlation matrix using the C++
    specialized function"""
    self = wf.MBO
    if getattr(wf,"jlmps",None) is not None: # julia_live, correlations.jl
        from ..mpsjulialive.juliasession import Main
        return np.array(Main.correlation_matrix_cdc(wf.jlmps),
                dtype=np.complex128)
    session = self._session
    if self.itensor_version==3 and hasattr(session,"correlation_matrix_sweep"):
        # one environment walk per row instead of one AutoMPO per pair,
        # equal to 5e-15 and 81x faster at 64 sites (29.8 s against 0.37 s);
        # session.correlation_matrix stays the per-pair reference
        return session.correlation_matrix_sweep(wf.cpp_handle)
    return session.correlation_matrix(wf.cpp_handle)


def _default_dmmode(self,wf,basis,operators=None):
    """Pick the dmmode for get_correlation_matrix_zeroT() when the caller
    didn't request one explicitly. `self` is the chain that was asked (it
    is the one carrying the sector), `wf` the state to be measured (it is
    the one carrying the backend handle -- the two are not the same object
    on the ED route, and need not even be the same class), `operators` the
    caller's operators= (None for the chain's own C).

    "full", the one-sweep matrix of the chain's own C, whenever
    _full_applies() says it answers for this state and these operators,
    with or without a sector. Otherwise "fast" without a sector: it
    applies each operator to the state on its own and overlaps the
    results, the cheapest route that reads operators=. That same step
    changes the particle number, so under a conserved sector it raises
    before computing anything (2026-08 audit, finding #11), and
    "explicit" answers there: it builds each product X_i^dagger X_j
    before applying it, which conserves the sector, and it works on every
    backend, ED included, exact against "full" and against ED to 1e-12.

    Both branches read the one predicate, so that a condition "full"
    needs (a session, spinless sites, no foreign operators=) cannot hold
    in one branch and be missing from the other."""
    if _full_applies(self,wf,basis,operators):
        return "full"
    if getattr(self,"conserved_sector",None):
        return "explicit" # always correct, backend-agnostic
    return "fast"


def _full_applies(self,wf,basis,operators=None):
    """True when dmmode="full", cpp_correlation_matrix(wf), is the matrix
    the caller asks for and the state can compute it: basis="electron";
    no operators= or exactly the chain's own C in order (the session
    matrix is <Cdag_i C_j> of those and reads nothing else); and either a
    "python" or v3 session on a chain of spinless fermion sites that has
    the one-sweep method, or a julia_live state on spinless fermion sites.

    The session test is on `wf.MBO` (an ED wavefunction's MBO is an
    edtk/pyfermion object with no session, not the chain that was asked),
    and the site test on `self`, the chain whose C the matrix is of.

    "python": pyitensor/chain.py's correlation_matrix_sweep, exact, 17x
    faster than "fast" at 32 sites (the author's pick of 2026-11-15). v3:
    Chain::correlation_matrix_sweep, 0.37 s against 19 s for "fast" at 64
    sites. julia_live: ITensorMPS's correlation_matrix (correlations.jl),
    one sweep, 0.09 s against 14 s for "fast" at 32 sites. v2 has no
    one-sweep method, so its default stays "fast"."""
    if basis=="Nambu": return False # the session matrix has no Nambu form
    if operators is not None and not _is_own_C(self,operators):
        return False
    mbo = getattr(wf,"MBO",None)
    if not _C_of_sites(self): return False
    if getattr(wf,"cpp_handle",None) is not None and \
            getattr(mbo,"itensor_version",None) in ("python",3) and \
            hasattr(getattr(mbo,"_session",None),"correlation_matrix_sweep"):
        return True
    return _julia_spinless(wf) # julia_live, mpsjulialive/correlations.jl


def _C_of_sites(self):
    """True when every site of the chain is a spinless fermion and its C is
    that of the sites, in their order: a subclass can define another one,
    and the one-sweep matrix is the one of the sites"""
    sites = getattr(self,"sites",None)
    return sites is not None and len(sites)>0 and \
            all(str(c)=="0" for c in sites) and \
            _single_factor_modes(getattr(self,"C",[])) \
                    ==[("C",k+1) for k in range(len(sites))]


def _is_own_C(self,operators):
    """True when `operators` is exactly the chain's own C list, in order,
    read term by term (a rebuilt fc.C[i] is a new object). A subset, a
    reordering, a rescaling or a linear combination is not."""
    own = _single_factor_modes(getattr(self,"C",[]))
    if not own: return False
    try: modes = _single_factor_modes(operators)
    except (TypeError,ValueError): return False # not a list of operators
    return modes==own


def _julia_spinless(wf):
    """True for a julia_live state on a chain of spinless fermion sites
    only, the one case mpsjulialive/correlations.jl answers."""
    if getattr(wf,"jlmps",None) is None: return False
    from ..mpsjulialive.juliasession import Main
    return bool(Main.seval("psi -> all(s -> hastags(s,\"Fermion\"), "
            "siteinds(psi))")(wf.jlmps))


def get_four_correlation_tensor(wf,ctmode=None,**kwargs):
    """Return the correlation tensor as <Cdag_i C_j Cdag_k C_l>.

    ctmode=None (the default) auto-selects the fastest method actually
    available for this wavefunction's backend/chain type, in this order:
    "batched", then "sweep", then "fold" (native spinful sites), then
    "full", then the always-correct but slowest "explicit" fallback.
    _four_correlation_tensor_default_ctmode() is the resolver and its
    docstring says which backend/chain each one needs and why they are
    ordered that way -- keep that one authoritative rather than
    duplicating the conditions here. Passing a ctmode explicitly is still
    a hard request: it raises rather than silently falling back if that
    method isn't available for this wavefunction."""
    if getattr(wf,"MBO",None) is not None and hasattr(wf.MBO,"sites"):
        # a state whose chain has moved to another backend or site set
        # since it was made, on the chain's current one (mpsinterop.py)
        from .. import mpsinterop
        wf = mpsinterop.native(wf.MBO,wf)
    if ctmode is None:
        ctmode = _four_correlation_tensor_default_ctmode(wf)
    elif ctmode not in CT_MODES: # a typo, not an unavailable method: the
        # per-mode helpers below raise their own clear message for the
        # latter, and this branch used to serve both
        raise ValueError("get_four_correlation_tensor: ctmode=%s is not "
                "recognized; expected one of %s, or None to auto-select"
                %(repr(ctmode),", ".join(repr(m) for m in CT_MODES)))
    if ctmode=="explicit":
        return get_four_correlation_tensor_explicit(wf,**kwargs)
    elif ctmode=="full":
        return get_four_correlation_tensor_cpp(wf,**kwargs)
    elif ctmode=="sweep":
        return get_four_correlation_tensor_sweep(wf,**kwargs)
    elif ctmode=="fold":
        return get_four_correlation_tensor_fold(wf,**kwargs)
    elif ctmode=="batched":
        return get_four_correlation_tensor_batched(wf,**kwargs)
    else: # unreachable: ctmode was validated against CT_MODES above
        raise ValueError("get_four_correlation_tensor: ctmode=%s is not "
                "recognized; expected one of %s, or None to auto-select"
                %(repr(ctmode),", ".join(repr(m) for m in CT_MODES)))




def _julia_sweep_applies(MBO):
    """Whether mpsjulialive/fourpoint.py's sweep takes this chain: plain
    spinless fermion sites, one C/Cdag per site."""
    sites = list(getattr(MBO,"sites",[]))
    n = len(sites)
    return n>0 and all(int(s)==0 for s in sites) \
            and _single_factor_modes(getattr(MBO,"C",[])) \
                    ==[("C",m+1) for m in range(n)] \
            and _single_factor_modes(getattr(MBO,"Cdag",[])) \
                    ==[("Cdag",m+1) for m in range(n)]


def _single_factor_modes(ops):
    """[(operator_name, site_1based), ...] read off a list of one-factor
    MultiOperators (a chain's own `self.C`/`self.Cdag`), or None if any entry
    is not a single named operator on a single site.

    This is what lets `ctmode="fold"` be flavor-agnostic: a spinless chain's
    `C[m]` is `[[1.0, ["C", m]]]` and a native spinful chain's is
    `[[1.0, ["Cup", m//2]]]` / `[[1.0, ["Cdn", m//2]]]`, so the mode-to-
    (name, site) map falls straight out with no per-class special-casing."""
    modes = []
    for op in ops:
        terms = getattr(op, "op", None)
        if not terms or len(terms) != 1:
            return None
        term = terms[0]
        if len(term) != 2 or abs(complex(term[0]) - 1.0) > 1e-12:
            return None
        name, site = term[1]
        modes.append((name, int(site) + 1))
    return modes


def get_four_correlation_tensor_fold(wf, accelerate=True, **kwargs):
    """Four-point tensor by local operator folds
    (pyitensor.chain.Chain.four_correlation_tensor_fold).

    Works for any chain whose `C`/`Cdag` are single named operators on a
    single site -- spinless *and* native spinful -- and needs no MPO per
    tuple, unlike `ctmode="explicit"`, which is otherwise the only option
    for native spinful sites."""
    MBO = wf.MBO
    version = getattr(MBO, "itensor_version", None)
    if version not in ("python", 3):
        raise NotImplementedError("ctmode='fold' needs itensor_version="
                                  "'python' or 3; use ctmode='explicit'")
    cdag_ops = _single_factor_modes(MBO.Cdag)
    c_ops = _single_factor_modes(MBO.C)
    if cdag_ops is None or c_ops is None:
        raise ValueError("ctmode='fold': this chain's C/Cdag are not "
                          "single-site single-operator MultiOperators")
    session = MBO._session
    if version == 3:
        # the C++ binding takes parallel name/site vectors rather than a
        # list of pairs, which pybind11 converts without a custom caster
        return session.four_correlation_tensor_fold(
            wf.cpp_handle,
            [nm for nm, _s in cdag_ops], [s for _nm, s in cdag_ops],
            [nm for nm, _s in c_ops], [s for _nm, s in c_ops],
            accelerate)
    return session.four_correlation_tensor_fold(
        wf.cpp_handle, cdag_ops, c_ops, accelerate)


def get_four_correlation_tensor_batched(wf, accelerate=True, **kwargs):
    """Four-point tensor with the transfer contractions batched
    (pyitensor.fourpoint.four_correlation_tensor_batched).

    Same applicability rule as `ctmode="fold"` -- any chain whose `C`/`Cdag`
    are single named operators on a single site -- and one site type on the
    whole chain. It is a pyitensor engine: a state of itensor_version=3
    enters it through its site arrays, dense also in a sector."""
    from .. import mpsinterop
    MBO = wf.MBO
    version = mpsinterop.kind(wf)
    if version not in ("python", 3):
        raise NotImplementedError("ctmode='batched' needs itensor_version="
                                  "'python' or 3; use ctmode=None, the "
                                  "fastest route of this backend")
    cdag_ops = _single_factor_modes(MBO.Cdag)
    c_ops = _single_factor_modes(MBO.C)
    if cdag_ops is None or c_ops is None:
        raise ValueError("ctmode='batched': this chain's C/Cdag are not "
                          "single-site single-operator MultiOperators")
    if version == 3:
        from ..pyitensor.chain import Chain
        engine = Chain(list(MBO.sites))
        psi = engine.mps_from_site_arrays(mpsinterop.export_arrays(wf))
        return engine.four_correlation_tensor_batched(
            psi, cdag_ops, c_ops, accelerate)
    return MBO._session.four_correlation_tensor_batched(
        wf.cpp_handle, cdag_ops, c_ops, accelerate)


FOUR_VECTORS_BYTES = 1<<29 # the most memory of _four_correlation_vectors


def _four_correlation_vectors(wf):
    """The four field correlation tensor of an ED state from the n^2 vectors
    V_kl = Cdag_k C_l |wf>: <Cdag_i C_j Cdag_k C_l> = <V_ji|V_kl>, one matrix
    product. ED applies an operator with no truncation, so this is exact.
    The vectors are those of the full space for a state of a sector, which C
    leaves. None where it does not serve: another kind of state, or vectors
    above FOUR_VECTORS_BYTES."""
    from ..algebra.algebra import ismatrix
    from ..edtk.edchain import State
    if not isinstance(wf,State): return None
    C = getattr(wf.MBO,"C",None)
    if not C or not all(ismatrix(c) for c in C): return None
    cols = getattr(wf.MBO,"_sector_cols",None)
    n = len(C)
    dim = wf.v.shape[0] if cols is None else C[0].shape[1]
    if C[0].shape[1]!=dim or 32*n**2*dim>FOUR_VECTORS_BYTES: return None
    Cdag = wf.MBO.Cdag
    V = np.zeros((n,n,dim),dtype=np.complex128)
    v = np.asarray(wf.v).reshape(-1) # also a column vector
    if cols is not None: # a state of a sector, in the full space
        full = np.zeros(dim,dtype=np.complex128)
        full[cols] = v
        v = full
    for l in range(n):
        w = C[l]@v
        for k in range(n): V[k,l] = Cdag[k]@w
    W = V.transpose(1,0,2).reshape(n*n,dim) # the row (i,j) is V_ji
    return (np.conj(W)@V.reshape(n*n,dim).T).reshape(n,n,n,n)


def get_four_correlation_tensor_explicit(wf,accelerate=True,**kwargs):
    """Compute the four field correlation tensor explicitly.

    <Cdag_i C_j Cdag_k C_l>^dagger = Cdag_l C_k Cdag_j C_i, so
    ct[i,j,k,l] and ct[l,k,j,i] are complex conjugates of each other --
    accelerate=True (the default) exploits this to only ever evaluate
    one representative of each (current,conjugate) pair, same as
    get_four_correlation_tensor_cpp()'s own accelerate flag and
    pyitensor.chain.Chain.four_correlation_tensor()'s (this was the one
    of the three implementations that didn't have it yet).
    """
    out = _four_correlation_vectors(wf) # an ED state
    if out is not None: return out
    C = wf.MBO.C
    Cdag = wf.MBO.Cdag
    n = len(C) # dimension
    ct = np.zeros((n,n,n,n),dtype=np.complex128)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                for l in range(n):
                    current,conjugate = (i,j,k,l),(l,k,j,i)
                    if accelerate and current>conjugate: continue
                    Op = conserving_part(wf.MBO,(Cdag[i]*C[j])*(Cdag[k]*C[l]))
                    if Op is None: continue
                    out = wf.aMb(Op,wf) # overlap
                    ct[i,j,k,l] = out
                    if accelerate and current!=conjugate:
                        ct[l,k,j,i] = np.conjugate(out)
    return ct


def get_four_correlation_tensor_cpp(wf,accelerate=True,**kwargs):
    """Compute the correlation tensor using the C++
    specialized function"""
    self = wf.MBO
    from .. import fermionchain
    if getattr(self,"itensor_version",None)=="julia_live":
        # one exact MPO per tuple and inner(psi',M,psi), in Julia
        # (mpsjulialive/gs_extra.jl), on spinless "Fermion" sites, and on
        # native spinful "Electron" sites over their 2n flat modes
        from ..mpsjulialive.juliasession import Main as Mainjl
        if type(self)==fermionchain.Spinful_Fermionic_Chain_Native:
            return np.array(Mainjl.four_correlation_tensor_spinful(
                    self.jlsites,wf.jlmps,bool(accelerate)),dtype=complex)
        if not _julia_spinless_fermions(self):
            raise NotImplementedError("ctmode=\"full\" on julia_live needs "
                    "a chain of spinless fermions or of native spinful "
                    "sites; use ctmode=\"explicit\"")
        return np.array(Mainjl.four_correlation_tensor(self.jlsites,
                wf.jlmps,bool(accelerate)),dtype=complex)
    if type(self)==fermionchain.Spinful_Fermionic_Chain_Native:
        # Native (Electron/Hubbard) sites: ITensor's ElectronSite has no
        # plain "Cdag"/"C" operator (only Cup/Cdn/Cdagup/Cdagdn), so the
        # generic four_correlation_tensor() C++ method can't be used
        # as-is -- four_correlation_tensor_spinful() is the flavor-
        # resolved counterpart (mpscpp3/chain_session.h), returning the
        # same tensor over the 2*n flat fermionic modes this chain's n
        # native sites represent. pyitensor's Chain has the same method,
        # one AutoMPO per tuple of the same names.
        if not hasattr(self._session,"four_correlation_tensor_spinful"):
            raise NotImplementedError("ctmode=\"full\" on native spinful "
                    "sites needs itensor_version=3 or \"python\", got "
                    "itensor_version=%r; use ctmode=\"explicit\""
                    %(self.itensor_version,))
        return self._session.four_correlation_tensor_spinful(wf.cpp_handle,accelerate)
    return self._session.four_correlation_tensor(wf.cpp_handle,accelerate)


def _julia_spinless_fermions(self):
    """True for a julia_live chain whose every site is a spinless fermion
    (site code 0, ITensor's "Fermion" site, whose "C"/"Cdag" the Julia
    four-point tensor names)."""
    from .. import fermionchain
    if type(self)==fermionchain.Spinful_Fermionic_Chain_Native: return False
    sites = getattr(self,"sites",None)
    return sites is not None and len(sites)>0 and all(
            str(s)=="0" for s in sites)


def get_four_correlation_tensor_sweep(wf,accelerate=True,**kwargs):
    """Compute the four-point correlator tensor with the fast,
    single-sweep, environment-reuse method (mpscpp3/chain_session.h's
    Chain::four_correlation_tensor_sweep for itensor_version=3,
    pyitensor/chain.py's own port of the same algorithm for
    itensor_version="python" -- see either docstring for the algorithm,
    which follows the reuse idea of ITensorCorrelators.jl,
    https://github.com/ITensor/ITensorCorrelators.jl, rather than
    get_four_correlation_tensor_cpp()'s independent per-tuple AutoMPO
    build). Real, measured speedup over ctmode="full" that grows with
    system size (roughly 1.2x at n=6 up to >2.5x at n=16 for a Hubbard
    chain at maxm=60 under itensor_version=3 -- reproduced directly by
    examples/staticcorrelators/four_correlation_tensor_sweep_VS_full),
    at machine-precision agreement. The default is "batched" where it
    applies, and this one after it
    (_four_correlation_tensor_default_ctmode).

    accelerate only gates the repeated-index entries here,
    unlike get_four_correlation_tensor_cpp()'s own accelerate, which
    skips ~half of the *dominant* per-tuple AutoMPO builds via conjugate-
    pair symmetry -- there's no equivalent saving available in this
    method's dominant pairwise-distinct sweep (see either
    four_correlation_tensor_sweep()'s own docstring, C++ or pyitensor,
    for why), so don't expect the usual ~2x win from accelerate=True here.

    Only implemented for itensor_version in (3,"python") on the plain
    (non-native-spinful) fermionic sites: itensor_version=3 needs the
    compiled mpscpp3 extension, and neither has a counterpart yet for
    Spinful_Fermionic_Chain_Native (whose four_correlation_tensor_spinful()
    instead hands ITensor's AutoMPO the literal flavor-resolved
    Cdagup/Cup/Cdagdn/Cdn names and lets its own automatic fermionic
    threading handle two flavors sharing one physical site -- a different
    JW convention this sweep's per-flat-mode gap rule doesn't reproduce
    as-is)."""
    self = wf.MBO
    from .. import fermionchain
    if type(self)==fermionchain.Spinful_Fermionic_Chain_Native:
        raise NotImplementedError("ctmode=\"sweep\" has no native-spinful-site "
                "counterpart yet; use ctmode=\"fold\", the same tensor by "
                "local folds on itensor_version=3 and \"python\"")
    if self.itensor_version=="julia_live": # mpsjulialive/fourpoint.jl
        from ..mpsjulialive import fourpoint
        return fourpoint.four_correlation_tensor_sweep(wf,accelerate)
    if self.itensor_version not in (3,"python") or \
            not hasattr(self._session,"four_correlation_tensor_sweep"):
        raise NotImplementedError("ctmode=\"sweep\" requires itensor_version=3 "
                "(with the compiled mpscpp3 extension) or \"python\", got "
                "itensor_version="+str(self.itensor_version))
    return self._session.four_correlation_tensor_sweep(wf.cpp_handle,accelerate)


def _four_correlation_tensor_default_ctmode(wf):
    """Pick the best available ctmode for get_four_correlation_tensor()
    when the caller didn't request one explicitly: "batched" whenever it
    applies (itensor_version="python", and 3 on a chain of one fermionic
    site type, spinless or native-spinful alike);
    then "sweep" whenever it applies (itensor_version=3, non-native-
    spinful); for native-spinful, "fold" under itensor_version=3; else
    "full" whenever it applies (itensor_version in (2,3,"python"));
    else "explicit" (always correct, backend-agnostic, and by far the
    slowest -- it is a per-tuple MPO build and full-chain sweep). Only ever reached
    for DMRG-backed wavefunctions (mps.py/mpsjulialive's own
    get_four_correlation_tensor): ED-backed ones (edtk/edchain.py,
    pyfermion/mbfermion.py) always force ctmode="explicit" themselves and
    never call this -- so wf.MBO here is guaranteed a proper
    Many_Body_Chain with .itensor_version/._session, but getattr() is used
    anyway rather than assuming that, since a missing/unexpected attribute
    should just fall back to "explicit" (always correct) rather than
    crash."""
    self = wf.MBO
    from .. import fermionchain
    is_native_spinful = type(self)==fermionchain.Spinful_Fermionic_Chain_Native
    itensor_version = getattr(self,"itensor_version",None)
    session = getattr(self,"_session",None)
    # "batched" first, and for both flavours: it batches every transfer
    # contraction over the site combinations that share it (pyitensor/
    # fourpoint.py), which subsumes "sweep"'s environment reuse and extends
    # it to the repeated-index tuples "sweep" left as per-tuple folds --
    # measured 61-65% of "sweep"'s own runtime at n=12..20. Exact against
    # both to machine precision, and 15-28x faster at n=8..30. On v3 it
    # runs on the exported site arrays, 8 to 27x faster than the C++ sweep
    # and fold from 10 modes on, equal to 1e-14.
    # `_single_factor_modes` returns [] for a chain with no C/Cdag at all
    # (a spin chain, say), which is not None -- so test for a non-empty
    # list, or this would claim a mode-less chain and hand back a 0x0x0x0
    # tensor instead of falling through to "explicit".
    if itensor_version=="python" \
            and hasattr(session,"four_correlation_tensor_batched") \
            and _single_factor_modes(getattr(self,"C",[])) \
            and _single_factor_modes(getattr(self,"Cdag",[])):
        return "batched"
    if itensor_version==3 and hasattr(session,"mps_site_arrays") \
            and set(str(s) for s in self.sites) in ({"0"},{"1"}) \
            and _single_factor_modes(getattr(self,"C",[])) \
            and _single_factor_modes(getattr(self,"Cdag",[])):
        return "batched"
    if not is_native_spinful and itensor_version in (3,"python") \
            and hasattr(session,"four_correlation_tensor_sweep"):
        return "sweep"
    if itensor_version=="julia_live" and _julia_sweep_applies(self):
        return "sweep"
    if is_native_spinful:
        # "fold" before "full": for native spinful sites the only previous
        # option under itensor_version="python" was "explicit", which builds
        # an MPO and sweeps the whole chain per tuple (profiled at 4 sites:
        # 55% to_mpo, 38% inner). Local folds are exact to machine precision
        # against it and measured 8-12x faster.
        if itensor_version in ("python", 3) \
                and hasattr(session,"four_correlation_tensor_fold"):
            return "fold"
        if itensor_version==3 and hasattr(session,"four_correlation_tensor_spinful"):
            return "full"
        if itensor_version=="julia_live": # gs_extra.jl, 0.35 s against
            return "full"                  # 0.49 s for "explicit" at 3 sites
        return "explicit"
    if itensor_version in (2,3,"python") and hasattr(session,"four_correlation_tensor"):
        return "full"
    if itensor_version=="julia_live" and _julia_spinless_fermions(self):
        return "full"
    return "explicit"
