from .manybodychain import Many_Body_Chain
import numpy as np
from .multioperatortk.staticoperator import symbolic
import scipy.linalg as lg
from .pyfermion import mbfermion
from .algebra import algebra
from .fermionchaintk import staticcorrelator
from . import capabilities
from . import funtk
from . import gap
from . import groundstate
from .kondospectrumtk.kondomethod import KondoSpectrumMixin
from .kondoscreening import KondoScreeningMixin
from .esrstm import ESRSpectrumMixin
from .spinreaders import SpinReadersMixin

class Fermionic_Chain(Many_Body_Chain):
    """Class for fermionic Hamiltonians"""
    def __init__(self,n,**kwargs):
        """Build a spinless fermionic chain of n sites"""
        self.F = [self.get_operator("F",i) for i in range(n)] # Fermi string
        self.C = [self.get_operator("C",i) for i in range(n)]
        self.Cdag = [self.get_operator("Cdag",i) for i in range(n)]
        self.A = [self.get_operator("A",i) for i in range(n)]
        self.Adag = [self.get_operator("Adag",i) for i in range(n)]
        self.N = [self.get_operator("N",i) for i in range(n)]
#        self.N = [self.Cdag[i]*self.C[i] for i in range(n)]
        self.Id = self.get_operator("Id",1)
        Many_Body_Chain.__init__(self,[0 for i in range(n)],**kwargs)
        self.fermionic = True
        self.use_ampo_hamiltonian = True # use ampo
    def get_gaussian_state(self,h=None,nf=None,cm=None,delta=None,**kwargs):
        """The normalized Gaussian state of this chain, for instance a start
        for DMRG: the Slater determinant that fills the nf lowest orbitals
        of the hopping matrix h (H = sum_ij h[i,j] Cdag_i C_j), the ground
        state of h with the pairing matrix delta (grand canonical, no nf),
        or the state of correlation matrix cm (<Cdag_i C_j>, or the
        generalized one on (C_0, Cdag_0, C_1, ...)). Built by the
        Fishman-White circuit on the MPS backends and directly on ED; the
        keywords (eigval_cutoff, maxblocksize, gutzwiller, maxm, cutoff,
        mode) are those of gaussianmps.gaussian_state."""
        from . import gaussianmps
        return gaussianmps.gaussian_state(self,h=h,nf=nf,cm=cm,delta=delta,
                                          **kwargs)
    def get_gaussian_basis(self,h=None,nf=None,cm=None,fixed=None,**kwargs):
        """The basis of modes rotated by the Fishman-White circuit of a
        reference state (the Slater determinant of h with nf fermions, or
        the correlation matrix cm), with the fixed orbitals or modes (an
        impurity) left as they are (arXiv:2212.09798). Its rotate(op)
        writes a Hamiltonian or an observable in the new modes, where the
        ground state of an impurity model is weakly entangled. The
        keywords (eigval_cutoff, maxblocksize) are those of
        gaussianbasis.gaussian_basis."""
        from . import gaussianbasis
        return gaussianbasis.gaussian_basis(self,h=h,nf=nf,cm=cm,fixed=fixed,
                                            **kwargs)
    def set_gaussian_basis(self,basis,H=None,**kwargs):
        """Set the Hamiltonian H of the original modes, rotated to the
        Gaussian basis `basis` (from get_gaussian_basis or natural_basis),
        and keep both on the chain as fc.gaussian_basis and
        fc.site_hamiltonian, so that get_kondo_screening and
        get_kondo_cloud measure the original bath. A basis built on
        another chain is copied and bound to this one, so one basis set on
        several chains measures each chain with its natural_basis. Without
        H the Hamiltonian kept by the last call is used, so
        fc.set_gaussian_basis(fc.gaussian_basis.natural_basis())
        moves the chain to the natural orbitals of its ground state. A
        later set_hamiltonian drops both. Extra keywords go to
        set_hamiltonian."""
        if H is None:
            H = getattr(self,"site_hamiltonian",None)
            if H is None:
                raise ValueError("set_gaussian_basis: no H given, and the "
                        "chain keeps no Hamiltonian of the original modes")
        if basis.V.shape[0]!=self.ns:
            raise ValueError("set_gaussian_basis: the basis has %d modes "
                    "and the chain %d" % (basis.V.shape[0],self.ns))
        if basis.chain is not self:
            # a basis of another chain is copied and bound to this one, so
            # that the other chain keeps measuring itself with its
            # natural_basis; V and the reference are never changed
            import copy
            basis = copy.copy(basis)
            basis.chain = self
        self.set_hamiltonian(basis.rotate(H),**kwargs)
        self.gaussian_basis = basis
        self.site_hamiltonian = H
    def get_charge_gap(self,**kwargs):
        """E0(N+d) - E0(N), the energy to add d particles (d=1 by
        default) to the ground state, see gap.charge_gap: by a penalty on
        N, or in the shifted sector when the chain holds one.

        d: the integer number of particles added (default 1).
        lagrange: the starting weight of the penalty lagrange*(N-N0-d)^2
            (default: the median coefficient of H). It is doubled while the lowest state misses N0+d,
            up to 4 times the energy scale of H, where an error is raised.
        info: print each doubling of the penalty (default False).
        mode: "DMRG" or "ED"."""
        return gap.charge_gap(self,sum(self.N),len(self.N),**kwargs)
    def get_density_spinless(self,**kwargs):
        """Return the electronic density"""
        return staticcorrelator.get_density_spinless(self,**kwargs)
    def get_density(self,**kwargs):
        """Return the electronic density"""
        return staticcorrelator.get_density_spinless(self,**kwargs)
    def get_density_fluctuation_spinless(self,**kwargs):
        """Return the electronic density fluctuations"""
        return staticcorrelator.get_density_fluctuation_spinless(self,**kwargs)
    def get_density_fluctuation(self,**kwargs):
        """Return the electronic density fluctuations"""
        return staticcorrelator.get_density_fluctuation_spinless(self,**kwargs)
    def get_correlator_spinless(self,**kwargs):
        """Return a static correlator between single (spinless) sites"""
        return staticcorrelator.get_correlator_spinless(self,**kwargs)
    def get_pairing(self,**kwargs):
        """
        Return the pair amplitudes <c_i c_j> of the list pairs=[(i,j),...],
        with i and j counted as in get_gr
        """
        return staticcorrelator.get_pairing_spinless(self,**kwargs)
    def get_two_particle_density_matrix(self,operators=None,wf=None,
            **kwargs):
        """The two-particle density matrix <c_i^dag c_j^dag c_l c_k> of the
        ground state, or of the state wf (normalized first), with the pairs
        i<j as rows and k<l as columns. operators: the single-fermion
        operators c_i, by default the chain's own C, whose matrix comes from
        the four-point tensor. For other operators each entry is one
        expectation value. The cost grows as the fourth power of the number
        of operators."""
        from .entropytk.correlationentropy import \
                get_highorder_correlation_matrix
        return get_highorder_correlation_matrix(self,operators=operators,
                wf=wf,**kwargs)
    def vev_spinless(self,MO,**kwargs):
        """ Return a vacuum expectation value"""
        return self.vev(MO,**kwargs)
    def excited_vev_spinless(self,MO,**kwargs):
        """ Return a vaccum expectation value"""
        return self.excited_vev_MB(MO,**kwargs)
#    def get_excited(self,mode="DMRG",**kwargs):
#          """
#          Wrapper for static correlator
#          """
#          if mode=="DMRG": # using DMRG
#            return Many_Body_Chain.get_excited(self,**kwargs)
#          elif mode=="ED":
#            MBF = self.get_ED_obj() # get the object
#            return algebra.lowest_eigenvalues(MBF.h,**kwargs)
    def get_gr(self,**kwargs):
        """Return (es, G^R_ij(w)), the retarded Green's function of the
        ground state, see the module function get_gr"""
        return get_gr(self,**kwargs)
    def gs_energy(self,mode="DMRG",**kwargs):
        """Compute ground state energy, overrriding the method"""
        # This override answers mode="ED" directly instead of routing
        # through mode.get_mode(), so ask it about the mode anyway: it is
        # what refuses to answer a conserved-sector chain with a solver
        # that has no quantum numbers (which would silently return the
        # global ground state instead of the sector's).
        self.get_mode(mode=mode)
        if mode=="DMRG": 
            return Many_Body_Chain.gs_energy(self,**kwargs)
        elif mode=="ED":
            # the base class's ED route, which reads gs_energy()'s keywords
            # (groundstate.ed_ground_state); this branch used to drop them,
            # the third entry point of 2026-09-25b hole hunt finding 2. Its
            # energy is the same number: MBFermion.gs_energy() is the lowest
            # eigenvalue of MBF.get_hamiltonian(), H in the conserved
            # sector when one is set
            return Many_Body_Chain.gs_energy(self,mode="ED",**kwargs)
        else: raise ValueError("Unknown mode %s" % (mode,)) # unrecognised
    def get_sector_charge_operators(self):
        """Spinless fermions conserve the particle number"""
        return {"Nf":sum(self.N)}
    def get_ED_obj(self):
        """
        Return the many body fermion object
        """
        if self.has_ED_obj: # if the ED object has been computed
            return self.ED_obj # return the stored object
        else:
            MBf = mbfermion.MBFermion(self.ns) # create object
            from .entanglement import _modes_per_site
            MBf.modes_per_site = _modes_per_site(self) # modes of C per site
            MBf.levels_per_string = 1 # F[i] is the string of level i
            MBf.add_multioperator(self.hamiltonian) # add the Hamiltonian
            self._apply_sector_to_ed(MBf) # conserved sector, if any
            self.ED_obj = MBf # store the object
            self.has_ED_obj = True # set to True
            return self.ED_obj # return the object






def get_gr(self,delta=0.002,es=np.linspace(-10.0,10.0,800),i=0,j=0,
           mode="DMRG",T=0.):
    """Retarded Green's function of the chain's ground state |GS>,

        G^R_ij(w) = <GS| c_i (w + i delta - (H - E0))^-1 c_j^dag |GS>
                  + <GS| c_j^dag (w + i delta + (H - E0))^-1 c_i |GS>,

    on the frequencies es, measured from E0 (a chemical potential is a
    term of H). For free fermions with H = sum_ab c_a^dag T_ab c_b this is
    [(w + i delta - T)^-1]_ij, so -Im G^R_ii/pi is the local spectral
    function, Lorentzian of half width delta, with the particle and the
    hole poles on both sides of w = 0. Returns (es, G), G complex.

    Both terms are resolvents in the upper half plane evaluated directly,
    never a density turned into a Green's function:
    G^R = R_{c_i,c_j^dag}(w + i delta) - R_{c_j^dag,c_i}(-w - i delta),
    R_AB(z) = <GS|A (z - (H - E0))^-1 B|GS>. On mode="ED" R is the exact
    Lehmann sum over the full spectrum. On mode="DMRG" it is the direct
    resolvent solve of submode="CVM_explicit" (cvmexplicit.py), on
    every backend but v2, with bond dimension chain.cvm_maxm,
    sweeps chain.inverse_nsweeps and tolerance chain.cvm_weight_tol; a
    frequency whose solve misses its certificate is returned with a
    RuntimeWarning naming the two keywords. itensor_version=2 raises
    NotImplementedError. In a conserved sector
    c_j^dag|GS> is solved outside of it.

    For a non-Hermitian H the ground state is the one of gs_energy(), the
    level E0 of lowest real part, and the two averages are biorthogonal,
    <L|...|R>/<L|R> with its left and right eigenvectors (nh_left_wf and
    get_gs()). With H = sum_ab c_a^dag T_ab c_b this is again
    [(w + i delta - T)^-1]_ij, at any filling: with G = (z - T)^-1 and D_ab
    = <c_b^dag c_a>, the particle term is G - DG and the hole term GD, and
    D commutes with T since <L|[c_b^dag c_a, H]|R> = 0. The bra <R| in
    place of <L| breaks this. A level E with Im(E - E0) > delta puts its
    pole above the line where G is evaluated. A state given with set_gs()
    has no left partner and is refused.

    T>0 gives the thermal average of the same two terms, with every state in
    place of |GS> and its energy in place of E0, in a sector over its states.
    For a non-Hermitian H the average is Tr[e^{-H/T} ...]/Tr e^{-H/T}, that of
    vev(O, T=T), with the left states as the bras again.
    On DMRG it is solved on the purified state (thermalmps.py)."""
    from .cvm import check_delta
    from . import groundstate
    check_delta(delta)
    delta = float(delta)
    es = np.asarray(es)
    if es.ndim!=1 or es.size==0 or np.iscomplexobj(es) or \
            not np.all(np.isfinite(es)):
        raise ValueError("get_gr: es must be a non-empty one-dimensional "
                         "array of real frequencies")
    es = es.astype(float)
    C,Cdag = _green_modes(self)
    ns = len(C)
    for name,k in (("i",i),("j",j)):
        if isinstance(k,bool) or not isinstance(k,(int,np.integer)) or \
                not 0<=k<ns:
            raise ValueError("get_gr: %s must be a site index in [0,%d), "
                             "got %r" % (name,ns,k))
        if C[k] is None: raise ValueError("get_gr: %s=%d is a mode of a "
                             "spin site, which holds no electron" % (name,k))
    A,B = C[int(i)],Cdag[int(j)]
    groundstate.require_hamiltonian(self)
    if not T>=0.: raise ValueError("get_gr: T must be >= 0, got %r"%(T,))
    # c_j^dag and c_i lead to other sectors
    from .sectorpair import hermitian_beyond
    if T>0.:
        if self.get_mode(mode=mode)=="ED":
            return (es,_gr_ed_thermal(self,es,delta,A,B,float(T)))
        if not hermitian_beyond(self):
            from .thermalmps import nh_green_function
            return (es,nh_green_function(self,es,delta,A,B,float(T)))
        from .thermalmps import difference_chain,doubled_operator
        chain,(A,B) = difference_chain(self,T,"get_gr"),(
                        doubled_operator(X) for X in (A,B))
        return (es,_gr_dmrg(chain,es,delta,A,B,e0=0.))
    if not hermitian_beyond(self):
        if self.get_mode(mode=mode)=="ED":
            return (es,_gr_ed_biorthogonal(self,es,delta,A,B))
        return (es,_gr_dmrg_biorthogonal(self,es,delta,A,B))
    if getattr(self,"conserved_sector",None):
        # c_j^dag|GS> and c_i|GS> are in other sectors
        from .sectorpair import without_sector
        mode = self.get_mode(mode=mode)
        return get_gr(without_sector(self,mode),es=es,delta=delta,i=i,j=j,
                      mode=mode)
    mode = self.get_mode(mode=mode)
    if mode=="ED": G = _gr_ed(self,es,delta,A,B)
    else: G = _gr_dmrg(self,es,delta,A,B)
    return (es,G)


def _green_modes(self):
    """The lists of c and c^dag that i and j of get_gr count: those of the
    chain, and on Mixed_Spin_Fermion_Chain, whose lists run over the
    locations, 2k up and 2k+1 down of location k as on the spinful chains,
    None at a spin"""
    if hasattr(self,"C"): return self.C,self.Cdag
    def flat(up,dn):
        return [o if kind=="fermion" else None
                for k,kind in enumerate(self.kind) for o in (up[k],dn[k])]
    return flat(self.Cup,self.Cdn),flat(self.Cdagup,self.Cdagdn)


def _gr_ed(self,es,delta,A,B):
    """G^R of get_gr on mode="ED", for A = c_i and B = c_j^dag: the exact Lehmann sum of both resolvents
    over the eigenstates of H, from the state the ED object holds (the
    solved ground state, or a state set with set_gs(), measured from its
    own energy, as edtk/dynamics.py does)."""
    edobj = self._ed_reader()
    h = edobj.get_hamiltonian()
    wf0 = np.asarray(edobj.get_gs_array(),dtype=np.complex128).ravel()
    wf0 = wf0/np.linalg.norm(wf0)
    if getattr(edobj,"_injected_state",False):
        e_ref = float(np.real(np.conjugate(wf0)@(h@wf0)))
    else: e_ref = float(edobj.lowest_energy())
    from .edtk.eigenblocks import all_pairs
    initial = [(np.arange(len(wf0)),wf0[:,None],np.zeros(1),np.ones(1))]
    return _gr_lehmann(initial,all_pairs(edobj),e_ref,edobj,es,delta,A,B)


def _gr_lehmann(initial,final,e0,full,es,delta,A,B):
    """sum_nm p_n [A_nm B_mn/(w+i delta-E_m+E_n) + B_nm A_mn/(w+i
    delta+E_m-E_n)] over the states n of initial and m of final, as in
    edtk/dynamics.lehmann_terms; full is the ED object of final"""
    from .edtk.dynamics import lehmann_terms
    zs = np.asarray(es)+1j*delta
    a,b = full.get_operator(A),full.get_operator(B)
    out = np.zeros(len(zs),dtype=np.complex128)
    for sign,x,y in ((1.,a,b),(-1.,b,a)):
        for ei,p,ej,X,Y in lehmann_terms(initial,final,e0,x,y):
            m,d = X*Y.T*p[:,None],sign*(ej[None,:]-ei[:,None])
            out += np.array([np.sum(m/(z-d)) for z in zs])
    return out


def _gr_ed_thermal(self,es,delta,A,B,T):
    """G^R at T>0 on ED, sum_nm p_n [A_nm B_mn/(w+i delta-E_m+E_n)
    + B_nm A_mn/(w+i delta+E_m-E_n)]: n runs over the states of the
    conserved sector, if there is one, and m over all of them"""
    from .edtk.eigenblocks import all_pairs
    if isinstance(self,Spinon_Chain): # the states of its thermal chain
        ed = self._thermal_chain(T)._ed_reader()
        full,cols = self._evolution_chain()._ed_reader(),ed._sector_cols
    else:
        ed = self._ed_reader()
        full,cols = ed,None
    if full is ed and getattr(self,"conserved_sector",None):
        out = self.clone()
        out.set_conserved_sector()
        full,cols = out._ed_reader(),ed._sector_cols
    from .algebra import algebra
    if not algebra.is_hermitian(full.get_hamiltonian()):
        from .edtk import nhthermal
        return nhthermal.green_function(ed,es,delta,A,B,T,
                full=None if full is ed else full)
    be = all_pairs(ed)
    e0 = np.min(be.e)
    p = np.exp(-(be.e-e0)/T)
    return _gr_lehmann(be.states(be.e-e0,p/np.sum(p),cols=cols),
                       all_pairs(full),e0,full,es,delta,A,B)


_NO_LEFT_STATE = ("get_gr: the Green's function of a non-Hermitian H needs "
    "the left eigenvector that pairs with the ground state, and a state "
    "given with set_gs() or gs_energy(wf0=...) has none; restart() and "
    "solve it with gs_energy()")


def _gr_ed_biorthogonal(self,es,delta,A,B):
    """G^R of get_gr for a non-Hermitian H on ED, by one triangular solve
    per frequency on the Schur form of H, which exists for a defective H
    too. In a sector the ground state is that of the sector and H acts on
    the whole space."""
    from scipy.linalg import schur, solve_triangular
    from .algebra import algebra
    ed = self._ed_reader()
    h = ed.level_matrix()
    if algebra.is_hermitian(h): # in the sector of the state
        vr = vl = np.asarray(ed.get_gs_array()).ravel()
        e0 = np.vdot(vr,h@vr).real/np.vdot(vr,vr).real
    elif ed.state_given():
        raise RuntimeError(_NO_LEFT_STATE)
    else: e0,vr,vl = algebra.biorthogonal_ground_state(h)
    vr,vl = (np.asarray(v,dtype=np.complex128).ravel() for v in (vr,vl))
    full = ed
    if getattr(self,"conserved_sector",None):
        out = self.clone()
        out.set_conserved_sector()
        full,cols = out._ed_reader(),ed._sector_cols
        def lift(v):
            u = np.zeros(full.sector_dimension(),dtype=np.complex128)
            u[cols] = v
            return u
        vr,vl = lift(vr),lift(vl)
    t,q = schur(np.asarray(algebra.todense(full.get_hamiltonian())),
                output="complex")
    a,b = full.get_operator(A).tocsr(),full.get_operator(B).tocsr()
    def resolvent(a,b,zs):
        bra = np.conjugate(a.conj().T@vl)@q # <L|A
        ket = q.conj().T@(b@vr)
        one = np.eye(len(t))
        return np.array([bra@solve_triangular((z+e0)*one-t,ket) for z in zs])
    return (resolvent(a,b,es+1j*delta)
            - resolvent(b,a,-es-1j*delta))/np.vdot(vl,vr)


def _paired_chain(self,psil,psir,version=None):
    """The states |R> and |L> as one state of the chain with one spin 1/2
    more, |W> = |R>|up> + |L>|dn>, and that chain. An operator B P with P
    the projection on up gives B|R>|up>, and A^dagger S+ gives
    A^dagger|L>|up>, so <L|A f(H) B|R> is an element of f(H) on |W> alone,
    the form that the session's resolvent_correlator takes. The chain is on
    the backend version, or on that of self."""
    from . import mpsinterop
    from .manybodychain import Many_Body_Chain
    out = Many_Body_Chain(list(self.sites)+[2],
                          itensor_version=version or self.itensor_version)
    for name in ("maxm","cutoff","mpomaxm","verbose","compress_method",
                 "nsweeps","noise"):
        setattr(out,name,getattr(self,name))
    r,l = (mpsinterop.export_arrays(x) for x in (psir,psil))
    arrays = []
    for k,(x,y) in enumerate(zip(r,l)):
        m = np.zeros((x.shape[0]+y.shape[0],x.shape[1],
                      x.shape[2]+y.shape[2]),dtype=np.complex128)
        m[:x.shape[0],:,:x.shape[2]] = x
        m[x.shape[0]:,:,x.shape[2]:] = y
        arrays.append(m if k>0 else m[:1]+m[1:]) # the left end is shared
    arrays.append(np.eye(2,dtype=np.complex128).reshape(2,2,1))
    return out,mpsinterop.from_arrays(out,arrays)


def _gr_dmrg_biorthogonal(self,es,delta,A,B):
    """G^R of get_gr for a non-Hermitian H on DMRG, with the pair of left
    and right states of gs_energy() (nh_left_wf)"""
    _check_gr_backend(self)
    e0 = self.gs_energy()
    psir,psil = self.wf0,getattr(self,"nh_left_wf",None)
    h = (self._level_hamiltonian() if hasattr(self,"_level_hamiltonian")
         else self.hamiltonian) # P H P of spinons can be Hermitian alone
    if self.is_hermitian(h): psil = psir # in its sector
    elif psil is None or getattr(self,"_nh_left_for",None) is not psir:
        raise RuntimeError(_NO_LEFT_STATE)
    chain,wf = _paired_chain(self,psil,psir)
    return _gr_dmrg(self,es,delta,A,B,e0=e0,pair=(chain,wf))/psil.dot(psir)


def _on_last_spin(terms,n,factors):
    """The terms times sum_k c_k X_k on the site n, factors = [(c_k,X_k)]"""
    if not isinstance(terms,list): # a MultiOperator, for julia_live
        from .multioperator import obj2MO
        return terms*sum(c*obj2MO([(x,n-1)]) for c,x in factors)
    return [(complex(c)*x,list(ops)+[(name,n)]) for c,ops in terms
            for x,name in factors]


def _check_gr_backend(self):
    if self.itensor_version=="julia_live": return
    if self.itensor_version not in ("python",3) or \
            getattr(self,"_session",None) is None:
        raise NotImplementedError(
            "get_gr: the retarded Green's function on DMRG needs the direct "
            "resolvent solve of itensor_version='python', 3 or 'julia_live' "
            "(got %r); use mode='ED' at small size" % (self.itensor_version,))


def _gr_dmrg(self,es,delta,A,B,e0=None,pair=None):
    """G^R of get_gr on mode="DMRG", for A = c_i and B = c_j^dag, on the
    state of the chain of energy e0: both resolvents by the direct sweeps
    of the session's resolvent_correlator, the solver of
    submode="CVM_explicit", with its certificate read per frequency. pair is
    the output of _paired_chain for a non-Hermitian H, whose bra is the left
    state."""
    _check_gr_backend(self)
    from . import cvm, cvmexplicit
    from .groundstate import ground_state_on_session
    from .multioperatortk import canonical
    from .pyitensor.resolvent import certified, DISCARDED_FACTOR
    tol = cvmexplicit.weight_tolerance(self)
    maxm = cvm.correction_vector_maxm(self)
    nsweeps = cvm.inverse_nsweeps(self)
    from .mpsalgebra import handle_of, session_of, terms_of
    if pair is None:
        if self.itensor_version!="julia_live": # it has no session
            ground_state_on_session(self) # the chain's state, there too
        chain,wf = self,self.get_gs()
    else:
        from .mpsalgebra import push_sweep_params
        chain,wf = pair
        push_sweep_params(chain)
    if e0 is None: e0 = self.gs_energy()
    terms_h = terms_of(chain,symbolic(self.hamiltonian))
    def resolvent(A,B,zs):
        terms_a,terms_b = terms_of(chain,A.get_dagger()),terms_of(chain,B)
        if pair is not None: # the ket |R> and the bra <L| of _paired_chain
            n = len(chain.sites)
            terms_a = _on_last_spin(terms_a,n,[(1.0,"S+")])
            terms_b = _on_last_spin(terms_b,n,[(0.5,"Id"),(1.0,"Sz")])
        elif canonical.is_dagger_pair(A,B): terms_a = None
        recs = session_of(chain).resolvent_correlator(terms_h,terms_b,
                terms_a,handle_of(wf),[complex(z) for z in zs],maxm,
                nsweeps,tol,pair is None,"complex")
        from .pyitensor.gse import warn_session_rejections
        warn_session_rejections(session_of(chain),"get_gr") # see cvmexplicit
        return [dict(r) for r in recs]
    rp = resolvent(A,B,[e0+w+1j*delta for w in es])
    rh = resolvent(B,A,[e0-w-1j*delta for w in es])
    G = np.array([complex(p["G"])-complex(q["G"]) for p,q in zip(rp,rh)],
                 dtype=np.complex128)
    def passed(rec):
        # a solve with no sweep is exact only for a zero right-hand side
        # or a zero bra, (z - H)^-1 0 = 0
        if rec["sweeps"]==0: return rec["bnorm"]==0.0 or rec["anorm"]==0.0
        return certified(rec,tol)
    bad = [k for k in range(len(es)) if not (passed(rp[k]) and passed(rh[k]))]
    if bad:
        import warnings
        est = [max(DISCARDED_FACTOR*r["discarded"][-1] if r["discarded"]
                   else 0.0 for r in (rp[k],rh[k])) for k in bad]
        warnings.warn(
            "get_gr: the resolvent solves miss their certificate "
            "(cvm_weight_tol=%g) at %d of %d frequencies, the largest "
            "truncation estimate %.2g; raise chain.cvm_maxm (now %d) or "
            "chain.inverse_nsweeps (now %d). G^R is returned uncertified."
            % (tol,len(bad),len(es),max(est),maxm,nsweeps),
            RuntimeWarning,stacklevel=3)
    return G



class Majorana_Chain(Fermionic_Chain):
    """n Majorana operators G, built from (n+1)//2 fermions, at least two:
    C[j] = (G[2j] - i G[2j+1])/sqrt(2). C, Cdag and N are those of the
    fermions, so the inherited get_density() is their occupation. For an
    odd n the last fermion, and for n<3 also the second one, holds
    Majoranas that are not in G and that no Hamiltonian of G fixes."""
    def __init__(self,n,**kwargs):
        """ Rewrite the init method to take twice as many sites"""
        nf = (n+1)//2 # number of conventional fermions
        nf = max([2,nf]) # fix
        super().__init__(nf,**kwargs) # initialize the Hamiltonian
        # define the Majorana operators
        G = [0 for i in range(nf*2)] # empty list
        for jf in range(nf): # loop over fermions
            G[2*jf] = (self.C[jf] + self.Cdag[jf])/np.sqrt(2)
            G[2*jf+1] = 1j*(self.C[jf] - self.Cdag[jf])/np.sqrt(2)
        self.G = [G[i] for i in range(n)] # store those operators





class Spinful_Fermionic_Chain(KondoSpectrumMixin,KondoScreeningMixin,ESRSpectrumMixin,
        SpinReadersMixin,Fermionic_Chain):
    """
    Class to deal with fermionic Hamiltonians with
    spin degree of freedom
    """
    def __init__(self,n,**kwargs):
        """ Rewrite the init method to take twice as many sites (n
        orbitals, each represented by two interleaved spinless-fermion
        sites for the up/down flavors)

        **kwargs is forwarded to Fermionic_Chain/Many_Body_Chain, so
        itensor_version (and anything else Many_Body_Chain accepts) can be
        set at construction. Without that forwarding the only way to pick
        a backend was to assign chain.itensor_version afterwards and call
        initialize() a second time -- which works, but rebuilds the whole
        session for nothing and is not discoverable."""
        super().__init__(2*n,**kwargs) # initialize the Hamiltonian
        self.site_cells = (2,)*n # sites of every orbital (correlator.sweep_vevs)
        self.Sx = [0.5*self.Cdag[2*i]*self.C[2*i+1] +
                0.5*self.Cdag[2*i+1]*self.C[2*i] for i in range(n)]
        self.Sy = [-0.5*1j*self.Cdag[2*i]*self.C[2*i+1] +
                1j*0.5*self.Cdag[2*i+1]*self.C[2*i] for i in range(n)]
        self.Sz = [0.5*self.N[2*i] +
                (-1)*0.5*self.N[2*i+1] for i in range(n)]
        self.Delta = [0.5*self.C[2*i]*self.C[2*i+1] for i in range(n)]
        self.Cup = [self.C[2*i] for i in range(n)]
        self.Cdagup = [self.Cdag[2*i] for i in range(n)]
        self.Cdn = [self.C[2*i+1] for i in range(n)]
        self.Cdagdn = [self.Cdag[2*i+1] for i in range(n)]
        self.Nup = [self.N[2*i] for i in range(n)]
        self.Ndn = [self.N[2*i+1] for i in range(n)]
        self.Ntot = [self.Nup[i]+self.Ndn[i] for i in range(n)]
        self.use_ampo_hamiltonian = True # use ampo
    def get_sector_charge_operators(self):
        """The same two quantities the native spinful chain offers, on the
        interleaved up/down representation this class uses (mode 2*i is
        up, 2*i+1 is down). Sz is in 2*Sz units, so each electron
        contributes +-1. The DMRG sites carry the same two, by the spin
        labels of _site_spins()."""
        return {"Nf":sum(self.Ntot),
                "Sz":sum(self.Nup) + (-1)*sum(self.Ndn)}
    def _site_spins(self):
        """Mode 2*i holds the up electron of orbital i and 2*i+1 the down
        one"""
        return (1,-1)*(self.ns//2)
    def get_density_spinful(self,**kwargs):
        """
        Return the density in each site, summing over spin channels
        """
        return staticcorrelator.get_density_spinful(self,**kwargs)
    def get_density(self,**kwargs):
        """
        Return the density in each site, summing over spin channels
        """
        return staticcorrelator.get_density_spinful(self,**kwargs)
    def get_magnetization(self,**kwargs):
        """Return magnetization"""
        return staticcorrelator.get_magnetization_spinful(self,**kwargs)
    def get_onsite_pairing(self,**kwargs):
        """
        Return the expectation value of the onsite pairing
        """
        return staticcorrelator.get_onsite_pairing_spinful(self,**kwargs)
    def get_density_fluctuation_spinful(self,**kwargs):
        """Return the electronic density"""
        return staticcorrelator.get_density_fluctuation_spinful(self,**kwargs)
    def get_density_fluctuation(self,**kwargs):
        """Return the electronic density"""
        return staticcorrelator.get_density_fluctuation_spinful(self,**kwargs)



class Spinful_Fermionic_Chain_Native(KondoSpectrumMixin,KondoScreeningMixin,ESRSpectrumMixin,
        SpinReadersMixin,Many_Body_Chain):
    """
    Spinful fermionic (Hubbard-like) chain built directly on native
    spinful sites: each orbital is a *single* tensor-network site with a
    local Hilbert space of dimension 4 (Empty, Up, Down, UpDn -- ITensor
    v3's own "Electron"/"Hubbard" site, mpscpp3/get_sites.h's site-type
    code 1: HubbardSite, an alias for ElectronSite -- see
    mpscpp3/ITensor/itensor/mps/sites/electron.h), instead of the two
    separate spinless-fermion sites per orbital that
    Spinful_Fermionic_Chain uses (site-type code 0, interleaved
    up/down). Jordan-Wigner strings are still threaded explicitly at the
    Python level (multioperatortk/jordanwigner_spinful.py), exactly as
    done for the spinless case in multioperatortk/jordanwigner.py -- this
    backend does not rely on ITensor AutoMPO's own automatic fermionic
    sign insertion (autompo.cc's isFermionic()/fermionicTerm()), even
    though it exists and would also work here; keeping the Jordan-Wigner
    transform in Python keeps ED, the C++ extensions and the pure-Python
    engine fed from the exact same term list (julia_live is the
    exception, see below).

    Every DMRG backend wires up a native spinful site: the HubbardSite
    of mpscpp2/ and mpscpp3/get_sites.h, pyitensor/sites/fermion.py's
    ElectronSite, and ITensors.jl's own "Electron" site on
    itensor_version="julia_live" (mpsjulialive/sites.jl, same basis
    order Emp, Up, Dn, UpDn). The Julia backend receives the raw
    Cup/Cdagup/Cdn/Cdagdn names (mpsjulialive/mpo.py sends MO2list
    without the Jordan-Wigner transform), and ITensorMPS threads the
    strings itself, with the same mode ordering (up before down on a
    site). Cross-checking against mode="ED" always works (see
    get_ED_obj() below): ED never builds tensor-network sites at all, it
    diagonalizes a plain occupation-number Fock space directly.

    Performance (measured, not just argued from theory): halving the
    number of tensor-network sites (n instead of 2n) does keep every
    nearest-neighbor hopping term nearest-neighbor and every
    Jordan-Wigner string half as long, so the a priori expectation was
    that this class would be faster. Directly benchmarked against
    Spinful_Fermionic_Chain instead (same Hubbard-chain Hamiltonian,
    same itensor_version=3, same maxm/nsweeps/noise, n=6..14): it is
    NOT. At matched bond dimension, Spinful_Fermionic_Chain's DMRG run
    is both faster (roughly 2-3x at maxm>=40, growing with n) *and*
    converges to a slightly lower/more accurate energy -- this class
    never wins on either axis in the sizes tested. The reason is that
    ITensor v3's two-site dmrg() sweep cost is governed by the LOCAL
    physical dimension of the two-site block being diagonalized/SVD'd,
    which scales with the *square* of each site's local dimension: a
    two-site block here spans two dimension-4 sites (16 combined local
    states) versus two dimension-2 sites (4 combined local states) on
    the interleaved chain. That per-step cost increase more than
    outweighs sweeping over half as many sites -- the entanglement
    entropy across a cut (what actually sets the bond dimension needed
    for a given accuracy) does not improve just from repackaging two
    flavors already at the same physical location into one site instead
    of two, so there is no compensating win on the memory/bond-dimension
    side either.

    The same disadvantage was checked, and confirmed, in every other
    regime that could plausibly have favored native sites instead:
    strong on-site coupling (U/t=20, where the two flavors' entanglement
    is purely local -- doubled still wins, at every bond dimension
    tried); long-range/power-law-decaying hopping (where native sites'
    shorter Jordan-Wigner strings should shrink the MPO the most --
    doubled still wins at matched bond dimension, from maxm=20 up to
    160); real-time evolution via two-site TDVP (same combined-local-
    dimension penalty as two-site DMRG -- doubled wins by a wider margin
    once an actual entangling quench is run, not just a near-static
    check); one-site TDVP with global subspace expansion
    ("TDVP_GSE", the one method whose cost is linear rather than
    quadratic in local dimension, so the best a priori candidate -- near
    parity on a weakly-entangling test, but doubled again slightly ahead
    once a real quench is run); and the KPM dynamical correlator itself
    (doubled faster at every kpmmaxm tried, by a smaller margin than the
    ground-state case -- roughly 1.2-1.6x rather than 2-3x, since KPM's
    per-moment cost is an MPO-MPS application/truncation rather than a
    two-site diagonalization+SVD, but still not a win).

    One case DOES flip in this class's favor: the 4-point correlator
    tensor <Cdag_i C_j Cdag_k C_l> (mps.MPS.get_four_correlation_tensor(),
    entropytk/correlationentropy.py). This class exposes self.C/self.Cdag
    as flat, single-flavor-per-entry lists (mode 2*i=up, 2*i+1=down,
    matching Spinful_Fermionic_Chain's own indexing exactly, so the two
    classes' tensors are directly comparable index for index) purely so
    the existing, backend-agnostic ctmode="explicit" implementation works
    unchanged. That implementation is a Python loop of independent
    static overlaps <wf|Op|wf> (one per (i,j,k,l), each a single-shot
    MPO-MPS-MPS contraction, not an iterative two-site variational
    search), so it does not pay the combined-local-dimension penalty
    that dominates two-site DMRG/TDVP.

    ctmode="full" (mpscpp3/chain_session.h's C++-accelerated AutoMPO
    implementation) is ALSO available for this class, via a dedicated
    Chain::four_correlation_tensor_spinful() -- unlike every other
    Jordan-Wigner string in this codebase (threaded explicitly at the
    Python level for backend-agnosticism, see multioperatortk/
    jordanwigner_spinful.py), this one instead hands ITensor's own
    AutoMPO the literal flavor-resolved "Cdagup"/"Cup"/"Cdagdn"/"Cdn"
    operator names directly and lets its built-in automatic fermionic-
    sign machinery (autompo.cc's isFermionic()/fermionicTerm(), which
    triggers on any operator name starting with 'C') do the threading;
    safe to do only for this one, self-contained, always-freshly-built
    AutoMPO calculation, not a change to the general Hamiltonian/MPO
    pipeline. The plain (non-spinful) Chain::four_correlation_tensor()
    can't be reused as-is: it hardcodes the literal "Cdag"/"C" operator
    names, which ITensor's ElectronSite doesn't define (only
    Cup/Cdn/Cdagup/Cdagdn are).

    Leave ctmode unset for the four-point tensor: the default "batched"
    route, on itensor_version=3 and "python", is much faster than "full"
    and "explicit". See
    examples/staticcorrelators/four_correlation_tensor_spinful_native.

    Kept as an alternative backend (correctness cross-checked exactly
    against ED and against Spinful_Fermionic_Chain, for the ground-state
    energy, the KPM dynamical correlator, and the 4-point correlator
    tensor, in both ctmode="explicit" and ctmode="full") -- a genuine
    performance edge for this one static-overlap calculation, not a
    general-purpose speedup for anything iterative.
    """
    def __init__(self,n,**kwargs):
        """Create the sites"""
        self.Cup = [self.get_operator("Cup",i) for i in range(n)]
        self.Cdagup = [self.get_operator("Cdagup",i) for i in range(n)]
        self.Cdn = [self.get_operator("Cdn",i) for i in range(n)]
        self.Cdagdn = [self.get_operator("Cdagdn",i) for i in range(n)]
        self.Nup = [self.get_operator("Nup",i) for i in range(n)]
        self.Ndn = [self.get_operator("Ndn",i) for i in range(n)]
        self.Ntot = [self.Nup[i]+self.Ndn[i] for i in range(n)]
        self.Sx = [0.5*self.Cdagup[i]*self.Cdn[i] +
                0.5*self.Cdagdn[i]*self.Cup[i] for i in range(n)]
        self.Sy = [-0.5*1j*self.Cdagup[i]*self.Cdn[i] +
                0.5*1j*self.Cdagdn[i]*self.Cup[i] for i in range(n)]
        self.Sz = [0.5*self.Nup[i] + (-1)*0.5*self.Ndn[i] for i in range(n)]
        self.Delta = [0.5*self.Cup[i]*self.Cdn[i] for i in range(n)]
        # Flat, single-flavor-per-entry operator lists (2*n entries: mode
        # 2*i = up, 2*i+1 = down at physical site i), matching exactly
        # the same flat-mode convention used throughout
        # jordanwigner_spinful.py and the interleaved
        # Spinful_Fermionic_Chain's own self.C/self.Cdag (there, C[2*i]
        # and C[2*i+1] literally *are* two separate spinless-fermion
        # sites; here they are the same Cup[i]/Cdn[i] MultiOperators
        # already built above, just re-exposed under the generic
        # name/indexing entropytk/correlationentropy.py's
        # get_four_correlation_tensor()/get_correlation_matrix() expect
        # (via wf.MBO.C/wf.MBO.Cdag) -- this is what makes those
        # backend-agnostic functions work unchanged for this class too,
        # and keeps the resulting tensor/matrix indices directly
        # comparable, index for index, against Spinful_Fermionic_Chain's.
        self.C = []
        self.Cdag = []
        for i in range(n):
            self.C.append(self.Cup[i]); self.C.append(self.Cdn[i])
            self.Cdag.append(self.Cdagup[i]); self.Cdag.append(self.Cdagdn[i])
        self.Id = self.get_operator("Id",1)
        Many_Body_Chain.__init__(self,[1 for i in range(n)],**kwargs)
        self.fermionic = True
        self.use_ampo_hamiltonian = True # use ampo
    get_gaussian_state = Fermionic_Chain.get_gaussian_state
    def get_charge_gap(self,**kwargs):
        """E0(N+d) - E0(N), the energy to add d electrons (d=1 by
        default) to the ground state, see gap.charge_gap: by a penalty on
        N, or in the shifted sector when the chain holds one.

        d: the integer number of particles added (default 1).
        lagrange: the starting weight of the penalty lagrange*(N-N0-d)^2
            (default: the median coefficient of H). It is doubled while the lowest state misses N0+d,
            up to 4 times the energy scale of H, where an error is raised.
        info: print each doubling of the penalty (default False).
        mode: "DMRG" or "ED"."""
        return gap.charge_gap(self,sum(self.Ntot),2*len(self.Ntot),**kwargs)
    # both read the flat list C only, C[2*i] up and C[2*i+1] down on site i,
    # so i and j of get_gr count the modes as on Spinful_Fermionic_Chain
    get_gr = Fermionic_Chain.get_gr
    get_two_particle_density_matrix = \
            Fermionic_Chain.get_two_particle_density_matrix
    get_pairing = Fermionic_Chain.get_pairing
    def get_density(self,**kwargs):
        """
        Return the density in each site, summing over spin channels
        """
        # one sweep on "python" and v3, one vev per site otherwise
        # (correlator.profile_vevs)
        from . import correlator
        return correlator.real_averages(self,
                correlator.profile_vevs(self,self.Ntot,**kwargs),**kwargs)
    def get_onsite_pairing(self,**kwargs):
        """
        Return the onsite pairing <c_{i up} c_{i dn}> of every site, the
        same quantity as Spinful_Fermionic_Chain.get_onsite_pairing.
        self.Delta is half of this operator, so it is not what is measured.
        """
        # an exact zero in a conserved Nf sector (correlator.sector_part)
        from . import correlator
        return correlator.profile_vevs(self,[self.Cup[i]*self.Cdn[i]
                for i in range(len(self.Cup))],**kwargs)
    def get_density_fluctuation(self,**kwargs):
        """Return the electronic density fluctuations"""
        from . import correlator
        d = self.get_density(**kwargs) # total density
        d2 = correlator.profile_vevs(self,[Ni*Ni for Ni in self.Ntot],
                **kwargs) # one sweep on "python" and v3
        return correlator.real_averages(self,d2,**kwargs) - d**2 # return density fluctuations
    def get_ED_obj(self):
        """
        Return the many body fermion object, built on the 2*n flat
        fermionic modes (up,down per orbital, see
        jordanwigner_spinful.py's mode-ordering convention) that this
        chain's n native spinful sites represent -- unlike
        Fermionic_Chain.get_ED_obj(), self.ns is the number of *sites*
        (n), not the number of fermionic modes (2*n), so it cannot be
        used directly here.
        """
        if self.has_ED_obj: return self.ED_obj
        from .pyfermion import mbfermion
        MBf = mbfermion.MBFermion(2*len(self.Cup))
        MBf.modes_per_site = 2 # up and down
        MBf.levels_per_string = 2 # F of a site is the parity of both levels
        MBf.add_multioperator(self.hamiltonian)
        self._apply_sector_to_ed(MBf) # conserved sector, if any
        self.ED_obj = MBf
        self.has_ED_obj = True
        return self.ED_obj
    def get_sector_charge_operators(self):
        """A spinful chain conserves the particle number and the total
        spin projection independently -- Sz in 2*Sz units, so each
        electron contributes +-1 and Nf and Sz are both integers"""
        return {"Nf":sum(self.Ntot),
                "Sz":sum(self.Nup) + (-1)*sum(self.Ndn)}



def _one_per_site_form(H):
    """P H P on the space of one particle per orbital, P the product of the
    single-occupancy projectors, for a MultiOperator H of the interleaved
    chain (mode 2o is up, 2o+1 down). That space is a spin 1/2 per orbital,
    so every term is a sum of products of one 2x2 matrix per orbital, and
    the result is {((o,l),...): coefficient} with l = "z", "+" or "-" for
    Sz, S+ = c_up^dag c_dn and S-, and () for the constant.

    An orbital the term does not touch sees an even number of Jordan-Wigner
    strings, or the term moves a charge and its projection is zero, so only
    the orbitals of the term are followed."""
    import itertools
    one,a = np.eye(2),np.array([[0.,1.],[0.,0.]]) # a|1> = |0>
    f,nloc = np.diag([1.,-1.]),np.diag([0.,1.])
    mats = {"C":(np.kron(a,one),np.kron(f,a)),
            "Cdag":(np.kron(a.T,one),np.kron(f,a.T)),
            "N":(np.kron(nloc,one),np.kron(one,nloc)),
            "F":(np.kron(f,one),np.kron(one,f))}
    single = np.ix_([2,1],[2,1]) # up and down, of |n_up n_dn>
    out = {}
    for t in H.op:
        factors = [(name,)+divmod(int(i),2) for (name,i) in t[1:]
                   if name!="Id"]
        for (name,_,_) in factors:
            if name not in mats:
                raise NotImplementedError("Spinon_Chain projects a "
                        "Hamiltonian written with C, Cdag, N and F of its "
                        "modes (Sx, Sy, Sz, Cup, ... are made of them), "
                        "got %r" % (name,))
        local = {o:np.eye(4) for (_,o,_) in factors}
        for (name,o,s) in factors:
            if name in ("C","Cdag"):
                for k in local:
                    if k<o: local[k] = local[k]@np.kron(f,f)
            local[o] = local[o]@mats[name][s]
        parts = []
        for o in sorted(local):
            m = local[o][single]
            comps = (("",(m[0,0]+m[1,1])/2.),("z",m[0,0]-m[1,1]),
                     ("+",m[0,1]),("-",m[1,0]))
            parts.append([(o,l,v) for (l,v) in comps if v!=0.])
        for pick in itertools.product(*parts): # none if one orbital has none
            key = tuple((o,l) for (o,l,_) in pick if l!="")
            c = complex(t[0])
            for (_,_,v) in pick: c = c*v
            out[key] = out.get(key,0.) + c
    return out


def _spinon_hamiltonian(H,n):
    """H' = P H P + w sum_i (1-P_i) for n orbitals, as a MultiOperator whose
    ground state is that of P H P with one particle per site.

    P H P is taken as its spin form (_one_per_site_form), which keeps the
    occupation of every orbital and vanishes, constants aside, on an empty
    or double one. The energy of a state with defects is therefore the
    average over the free spins put on them, so without w it is never below
    the ground state; w > 0, the couplings of one site, puts it above."""
    from . import multioperator
    if multioperator.isnumber(H): H = multioperator.obj2MO(H)
    if type(H)!=multioperator.MultiOperator:
        raise NotImplementedError("Spinon_Chain projects a Hamiltonian "
                "given as a sum of operators, got a "+type(H).__name__)
    def op(*factors): return multioperator.obj2MO([list(f) for f in factors])
    terms = _one_per_site_form(H)
    big = max([abs(c) for c in terms.values()]+[0.])
    terms = {k:c for (k,c) in terms.items() if abs(c)>1e-15*big}
    site = np.zeros(n) # the couplings of each site
    out = 0.*multioperator.identity()
    for (key,c) in terms.items():
        term = None
        for (o,l) in key:
            if l=="z": s = 0.5*op(("N",2*o)) - 0.5*op(("N",2*o+1))
            elif l=="+": s = op(("Cdag",2*o),("C",2*o+1))
            else: s = op(("Cdag",2*o+1),("C",2*o))
            term = s if term is None else term*s
        if term is None: term = multioperator.identity()
        out = out + (c.real if c.imag==0. else c)*term
        size = abs(c)*0.5**sum([l=="z" for (o,l) in key]) # its norm
        for (o,l) in key: site[o] += size
    w = float(np.max(site)) # no spin coupling left: any scale of H
    if w==0.: w = max([abs(complex(t[0])) for t in H.op]+[0.]) or 1.
    return out + w*_spinon_defects(n)


def _spinon_defects(n):
    """sum_i (1-P_i), the number of empty and double sites of n orbitals"""
    from . import multioperator
    out = n*multioperator.identity()
    for i in range(n):
        up = multioperator.obj2MO([["N",2*i]])
        dn = multioperator.obj2MO([["N",2*i+1]])
        out = out + 2.*up*dn - up - dn
    return out


# At T>0 an empty or double site costs this many T more than the band.
THERMAL_PENALTY = 40.


def _keeps_one_per_site(X):
    """Whether every term of the operator X, of an interleaved chain, moves
    no particle from one orbital to another"""
    from .multioperatortk.staticoperator import symbolic
    X = symbolic(X)
    if X is None: return False
    for t in X.simplify().op:
        moved = {}
        for (name,i) in t[1:]:
            if name in ("N","Id","F"): continue
            if name not in ("C","Cdag"): return False
            o = int(i)//2
            moved[o] = moved.get(o,0) + (1 if name=="Cdag" else -1)
        if any(moved.values()): return False
    return True


def _spinon_thermal(name):
    """The method `name`, taken from the thermal chain at T>0"""
    from inspect import signature
    plain = signature(getattr(Spinful_Fermionic_Chain,name))
    def method(self,*args,**kwargs):
        given = plain.bind_partial(self,*args,**kwargs).arguments
        T = given.get("T",kwargs.get("T",0.)) # by position too
        if T>0.:
            return getattr(self._thermal_chain(T),name)(*args,**kwargs)
        return getattr(super(Spinon_Chain,self),name)(*args,**kwargs)
    method.__name__ = name
    method.__doc__ = getattr(Spinful_Fermionic_Chain,name).__doc__
    return method


DEFECT_TOL = 1e-4 # orbitals off one particle, above which gs_energy warns


class _SpinonDefects(ValueError):
    """A state of a sector outside the space of one particle per site"""


def _check_spinon_defects(x,sector):
    """Refuse or report a solve that left the space of one particle per
    site, x the number of empty and double sites in its state"""
    if x>0.5 and sector:
        raise _SpinonDefects("the conserved sector %s has no state with one "
                "particle per site, the space of a Spinon_Chain, or the "
                "solve did not reach it" % (sector,))
    if not x<=DEFECT_TOL:
        import warnings
        warnings.warn("Spinon_Chain: the ground state has %.2g empty or "
                "double sites, for 0 in the projected space; raise maxm "
                "or nsweeps" % x,RuntimeWarning,stacklevel=4)


class _SpinonED(mbfermion.MBFermion):
    """The ED object of a Spinon_Chain: its ground state and
    gs_energy() are those of P H P, solved on the first read, so an operator
    or an excited state costs no solve and needs no such state. The matrix,
    the spectrum and lowest_energy() are those of H."""
    def _solve_projected(self):
        """The projected ground state, its energy kept as e0"""
        n = self.n//2 # two modes per orbital
        (es,ws) = algebra.lowest_states(self.get_operator(
                _spinon_hamiltonian(self.hamiltonian,n)),n=1)
        v = np.asarray(ws[0]).ravel()
        _check_spinon_defects(float(np.real(np.vdot(v,
                self.get_operator(_spinon_defects(n))@v))),
                self.conserved_sector)
        self.e0 = es[0]
        return v
    def get_gs_array(self):
        if not self.computed_gs:
            self.wf0 = self._solved_wf = self._solve_projected()
            self.computed_gs = True
            self._injected_state = True
        return self.wf0
    def state_given(self):
        return self.get_gs_array() is not getattr(self,"_solved_wf",None)
    def level_matrix(self):
        """The matrix of P H P, whose lowest level is the ground state"""
        return self.get_operator(
                _spinon_hamiltonian(self.hamiltonian,self.n//2))
    def level_blocks(self):
        """The levels of P H P, whose ground level the average runs over"""
        if self.state_given():
            return None # a state given with set_gs()
        from .edtk.eigenblocks import matrix_pairs
        return matrix_pairs(self.level_matrix())
    def gs_energy(self):
        """The lowest eigenvalue of P H P, also after set_gs()"""
        if not self.computed_gs: self.get_gs_array()
        elif self.e0 is None: self._solve_projected()
        return self.e0
    def lowest_energy(self):
        """The bottom of H, for the windows built on it; e0 is above it"""
        e0,self.e0 = self.e0,None
        try: return super().lowest_energy()
        finally: self.e0 = e0


def _one_per_site_start(n,chi=8):
    """Site arrays (left, site, right) of a random state with one particle
    on every orbital of the interleaved chain"""
    out = []
    for k in range(n):
        l,r = (1 if k==0 else chi),(1 if k==n-1 else chi)
        R = np.random.normal(size=(l,2,r))
        up = np.zeros((l,2,2*r),dtype=complex)
        dn = np.zeros((2*r,2,r),dtype=complex)
        for m in range(r):
            for s in range(2):
                up[:,s,2*m+s] = R[:,s,m]
                dn[2*m+s,1-s,m] = 1.0
        out += [up,dn]
    return out


class Spinon_Chain(Spinful_Fermionic_Chain):
    """Chain of n spins 1/2 written with spinons, fermions with one particle
    per site. The ground state is that of P H P, with P the projector on one
    particle per site: gs_energy() is the lowest eigenvalue of P H P in that
    space and get_gs() its state, also for an H that does not commute with
    P (a hopping). Every other method reads that state and evolves it with
    H as it was given. A thermal average is that of P H P in the same space,
    and at T>0 too the states of it evolve with H, which can leave the
    space, as an operator of a correlator can."""
    def _projected_hamiltonian(self):
        """The H' of _spinon_hamiltonian, one object per Hamiltonian"""
        H = self.hamiltonian
        cache = getattr(self,"_spinon_cache",None)
        if cache is None or cache[0] is not H:
            cache = (H,_spinon_hamiltonian(H,len(self.Nup)))
            self._spinon_cache = cache
        return cache[1]
    def get_ED_obj(self):
        """The ED object, a _SpinonED: the ground state that its readers
        take is the projected one, whichever of them comes first"""
        ed = super().get_ED_obj()
        if type(ed) is not _SpinonED:
            ed.__class__ = _SpinonED
            # not the ground state of H: the readers measure it from its
            # own energy, as a state given with set_gs()
            ed._injected_state = True
        return ed
    def _sector_start(self):
        """A random state with one particle on each orbital for a solve in
        a sector, None where there is none or no solve would sweep it. H'
        conserves the occupation of every orbital, and a random state of
        the sector is mostly outside that space"""
        n = len(self.Nup)
        if (not self.conserved_sector or self.itensor_version not in
                (3,"python") or dict(self.conserved_sector).get("Nf")!=n
                or not self.is_hermitian(self._projected_hamiltonian())):
            return None
        from . import mpsinterop
        try: return mpsinterop.from_arrays(self,_one_per_site_start(n),
                                           project=True)
        except ValueError: return None # no such state in the sector
    def _solve_projected(self,mode,kwargs):
        """Solve H' and check that its state is in the space of P, a state
        given by the caller excepted; returns whether it was given"""
        H = self.hamiltonian
        self.hamiltonian = self._projected_hamiltonian()
        try: super().gs_energy(mode=mode,**kwargs)
        finally: self.hamiltonian = H
        # not the answer for H until gs_energy hands it over, which a
        # refused state never is
        self.computed_gs = False
        supplied = groundstate.state_supplied(self)
        if not supplied:
            x = self.wf0.aMb(_spinon_defects(len(self.Nup)),self.wf0)
            _check_spinon_defects(float(np.real(x)),self.conserved_sector)
        return supplied
    def _whole_space(self):
        """A copy of this chain with no projector"""
        out = self.clone()
        out.__class__ = Spinful_Fermionic_Chain
        out.restart() # the copied solve is the projected one
        return out
    def _thermal_chain(self,T):
        """The chain whose averages at temperature T are those of P H P:
        no projector, and a penalty of THERMAL_PENALTY*T on every empty and
        double site. Kept, since it keeps the thermal state."""
        n = len(self.Nup)
        q = dict(self.conserved_sector or {})
        if (q.get("Nf",n)!=n or (q.get("Sz",n)-n)%2
                or (q.get("Pf",n)-n)%2):
            raise _SpinonDefects("the conserved sector %s has no state with "
                    "one particle per site, the space of a Spinon_Chain"
                    % (q,))
        groundstate.require_hamiltonian(self)
        key = (T,groundstate.solver_key(self),self.itensor_version,
               self.compress_method,self.mode)
        kept = getattr(self,"_thermal_cache",None)
        if kept is None or kept[0] is not self.hamiltonian or kept[1]!=key:
            out = self._whole_space()
            out._thermal_cache = None
            out.set_hamiltonian(self._projected_hamiltonian()
                                + THERMAL_PENALTY*T*_spinon_defects(n))
            kept = self._thermal_cache = (self.hamiltonian,key,out)
        return kept[2]
    def _level_hamiltonian(self):
        """An operator with the energies of P H P on the space of P: H
        itself when it keeps that space"""
        if _keeps_one_per_site(self.hamiltonian): return self.hamiltonian
        return self._projected_hamiltonian()
    def _evolution_chain(self):
        """The whole space with H, in no conserved sector, that the states
        of a thermal average evolve in"""
        out = self._whole_space()
        out.set_conserved_sector()
        return out
    vev = _spinon_thermal("vev")
    get_distribution = _spinon_thermal("get_distribution")
    get_distribution_moments = _spinon_thermal("get_distribution_moments")
    get_correlation_matrix = _spinon_thermal("get_correlation_matrix")
    get_correlation_eigenvalues = _spinon_thermal(
            "get_correlation_eigenvalues")
    get_correlation_entropy = _spinon_thermal("get_correlation_entropy")
    get_correlated_orbitals = _spinon_thermal("get_correlated_orbitals")
    get_correlated_density = _spinon_thermal("get_correlated_density")
    get_two_particle_density_matrix = _spinon_thermal(
            "get_two_particle_density_matrix")
    get_rdm = _spinon_thermal("get_rdm")
    get_mutual_information = _spinon_thermal("get_mutual_information")
    get_bond_entropy = _spinon_thermal("get_bond_entropy")
    get_site_entropy = _spinon_thermal("get_site_entropy")
    get_pair_entropy = _spinon_thermal("get_pair_entropy")
    gs_energy_fluctuation = _spinon_thermal("gs_energy_fluctuation")
    # the averages of these two run over eigenstates of H, at T=0 too
    def get_kondo_spectrum(self,eV,*args,T=1.0,kB=8.617333262e-5,**kwargs):
        return self._thermal_chain(kB*T).get_kondo_spectrum(eV,*args,T=T,
                                                            kB=kB,**kwargs)
    @capabilities.experimental("esr.spectrum")
    def get_esr_spectrum(self,f,*args,T=1.0,kB=8.617333262e-5,**kwargs):
        return self._thermal_chain(kB*T).get_esr_spectrum(f,*args,T=T,kB=kB,
                                                          **kwargs)
    def _thermal_pair(self,name,i,j):
        """(name, inside) of a correlator at T>0: its operators, and whether
        they and H keep one particle per site, so that the final states are
        those of the thermal chain too"""
        from . import operatornames
        from .multioperatortk.staticoperator import symbolic
        name = [symbolic(X) for X in
                operatornames.str2MO(self,name,i=i,j=j)]
        return name,all(_keeps_one_per_site(X) for X in
                        [self.hamiltonian]+name)
    def get_dynamical_correlator(self,mode="DMRG",name=None,i=None,j=None,
                                 **kwargs):
        if kwargs.get("T",0.)>0. and name is not None:
            name,inside = self._thermal_pair(name,0 if i is None else i,
                                             0 if j is None else j)
            if inside: return self._thermal_chain(kwargs["T"]
                    ).get_dynamical_correlator(mode=mode,name=name,**kwargs)
            from . import cvm,kpmwindow,sectorpair
            kpmwindow.clear_certificate(self)
            if kwargs.get("submode")=="EX": raise NotImplementedError(
                    "submode=\"EX\" with T>0 on a Spinon_Chain takes an H "
                    "and operators that keep one particle per site; use "
                    "another submode")
            if self.get_mode(mode=mode)=="ED":
                from .edtk.thermaldynamics import check_submode
                full = self._evolution_chain()
                check_submode(kwargs.get("submode","ED"))
                if "delta" in kwargs: cvm.check_delta(kwargs["delta"])
                f = sectorpair.nh_thermal_ed
                if sectorpair.hermitian_beyond(full):
                    f = sectorpair.thermal_ed
                    kwargs.pop("rtol",None) # of the Krylov solve at T=0
                return f(self._thermal_chain(kwargs["T"]),name,full=full,
                         **kwargs)
            # with the states of the thermal chain (difference_chain)
            return super().get_dynamical_correlator(mode=mode,name=name,
                                                    **kwargs)
        return super().get_dynamical_correlator(mode=mode,name=name,i=i,j=j,
                                                **kwargs)
    def get_dynamical_correlator_moments(self,name=None,T=0.,i=0,j=0,
                                         **kwargs):
        if T>0. and name is not None:
            name,inside = self._thermal_pair(name,i,j)
            if inside: return self._thermal_chain(T
                    ).get_dynamical_correlator_moments(name=name,T=T,**kwargs)
            if self.get_mode(mode=kwargs.get("mode","DMRG"))=="ED":
                from . import sectorpair
                kwargs.pop("mode",None)
                return sectorpair.thermal_moments_ed(self._thermal_chain(T),
                        name,T,full=self._evolution_chain(),**kwargs)
            return super().get_dynamical_correlator_moments(name=name,T=T,
                                                            **kwargs)
        return super().get_dynamical_correlator_moments(name=name,T=T,i=i,
                                                        j=j,**kwargs)
    def _level_chain(self):
        """A chain whose ground level is that of P H P, the one get_gs() is
        a member of; get_gs_manifold() is that of H"""
        out = self._whole_space()
        out.set_hamiltonian(self._projected_hamiltonian())
        return out
    def bandwidth(self,h,**kwargs):
        """The bandwidth of h in the whole space, not the projected one"""
        return self._whole_space().bandwidth(h,**kwargs)
    def lowest_eigenvalue(self,X,**kwargs):
        """The lowest eigenvalue of X in the whole space"""
        return self._whole_space().lowest_eigenvalue(X,**kwargs)
    def gs_energy(self,mode="DMRG",**kwargs):
        """The lowest eigenvalue of P H P with one particle per site; the
        keywords are those of the other chains"""
        if mode=="DMRG" and self.mode!="ED":
            groundstate.check_dmrg_method(self)
        if self.get_mode(mode=mode)=="ED": # _SpinonED projects
            return super().gs_energy(mode=mode,**kwargs)
        if groundstate.stored_answer_holds(self,kwargs):
            return super().gs_energy(mode=mode,**kwargs)
        groundstate.require_hamiltonian(self)
        try: supplied = self._solve_projected(mode,kwargs)
        except _SpinonDefects:
            # a solve that started outside the space of P
            wf0 = None
            if kwargs.get("wf0") is None and kwargs.get("reconverge") is not False:
                wf0 = self._sector_start()
            if wf0 is None: raise
            supplied = self._solve_projected(mode,dict(kwargs,wf0=wf0))
        certificate = self.gs_certificate
        unconverged = getattr(self,"_gs_sweeps_unconverged",None)
        wf = self.wf0
        # the left state of a non-Hermitian P H P goes with it
        left = (self.nh_left_wf if not supplied
                and getattr(self,"_nh_left_for",None) is wf else None)
        # the state on the session next to H itself, which every correlator
        # evolves with, unswept and with its energy <wf|H|wf>
        groundstate.mark_injected(self,wf,supplied=supplied)
        e = super().gs_energy(mode=mode)
        if left is not None:
            self.nh_left_wf,self._nh_left_for = left,self.wf0
        self.gs_certificate = certificate
        self._gs_supplied = supplied
        if unconverged is not None and unconverged[0] is wf:
            # the mark follows the state, so that its reuse warns again
            self._gs_sweeps_unconverged = (self.wf0,unconverged[1])
        return e










Fermionic_Hamiltonian = Fermionic_Chain
Spinful_Fermionic_Hamiltonian = Spinful_Fermionic_Chain


def electron_modes(self):
    """(C, Cdag), the lists of single-electron operators that the
    correlation matrices of a chain take by default, None without electrons.
    On Mixed_Spin_Fermion_Chain and its ED object they are the up and the
    down mode of each fermion location."""
    if isfermion(self): return list(self.C),list(self.Cdag)
    return getattr(self,"_electron_modes",None)


def isfermion(self):
    """Whether the object is a fermionic chain with the lists C and Cdag, a
    subclass of one included, or the ED object of one"""
    from .pyfermion.mbfermion import MBFermion
    return isinstance(self,(Fermionic_Chain,Spinful_Fermionic_Chain_Native,
                            MBFermion))
    



class Spinful_F_Fermionic_Chain(SpinReadersMixin,Fermionic_Chain):
    """
    Class to deal with fermionic Hamiltonians with
    spin degree of freedom
    """
    def __init__(self,n,**kwargs):
        """ Rewrite the init method to take twice as many sites"""
        super().__init__(3*n,**kwargs) # initialize the Hamiltonian
        self.site_cells = (3,)*n # sites of every orbital (correlator.sweep_vevs)
        self.Sx = [0.5*self.Cdag[3*i]*self.C[3*i+1] +
                0.5*self.Cdag[3*i+1]*self.C[3*i] for i in range(n)]
        self.Sy = [-0.5*1j*self.Cdag[3*i]*self.C[3*i+1] +
                1j*0.5*self.Cdag[3*i+1]*self.C[3*i] for i in range(n)]
        self.Sz = [0.5*self.N[3*i] +
                (-1)*0.5*self.N[3*i+1] for i in range(n)]
        self.Cup = [self.C[3*i] for i in range(n)]
        self.Cdagup = [self.Cdag[3*i] for i in range(n)]
        self.Cdn = [self.C[3*i+1] for i in range(n)]
        self.Cdagdn = [self.Cdag[3*i+1] for i in range(n)]
        self.F = [self.C[3*i+2] for i in range(n)]
        self.Fdag = [self.Cdag[3*i+2] for i in range(n)]
        self.Nup = [self.N[3*i] for i in range(n)]
        self.Ndn = [self.N[3*i+1] for i in range(n)]
        self.NF = [self.N[3*i+2] for i in range(n)]
    get_onsite_pairing = Spinful_Fermionic_Chain_Native.get_onsite_pairing










