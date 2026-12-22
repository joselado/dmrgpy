from .manybodychain import Many_Body_Chain
import numpy as np
import scipy.linalg as lg
from .pyfermion import mbfermion
from .algebra import algebra
from .fermionchaintk import staticcorrelator
from . import funtk
from . import gap
from .kondospectrumtk.kondomethod import KondoSpectrumMixin
from .kondoscreening import KondoScreeningMixin
from .esrstm import ESRSpectrumMixin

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
            (default 1). It is doubled while the lowest state misses N0+d,
            up to 4 times the energy scale of H, where an error is raised.
        info: print each doubling of the penalty (default False).
        mode: "DMRG" or "ED"."""
        return gap.charge_gap(self,sum(self.N),len(self.N),**kwargs)
    def get_logdimension(self):
        """Return the logarithm of the Hilbert space dimension"""
        return len(self.C)*np.log(2) # log dimension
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
        Return the superfluid density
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
            MBf.add_multioperator(self.hamiltonian) # add the Hamiltonian
            self._apply_sector_to_ed(MBf) # conserved sector, if any
            self.ED_obj = MBf # store the object
            self.has_ED_obj = True # set to True
            return self.ED_obj # return the object






def get_gr(self,delta=0.002,es=np.linspace(-10.0,10.0,800),i=0,j=0,
           mode="DMRG"):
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
    itensor_version="python" and 3, with bond dimension chain.cvm_maxm,
    sweeps chain.inverse_nsweeps and tolerance chain.cvm_weight_tol; a
    frequency whose solve misses its certificate is returned with a
    RuntimeWarning naming the two keywords. itensor_version=2,
    "julia_live", a conserved sector (c_j^dag leaves it) and a
    non-Hermitian H raise NotImplementedError."""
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
    ns = len(self.C)
    for name,k in (("i",i),("j",j)):
        if isinstance(k,bool) or not isinstance(k,(int,np.integer)) or \
                not 0<=k<ns:
            raise ValueError("get_gr: %s must be a site index in [0,%d), "
                             "got %r" % (name,ns,k))
    groundstate.require_hamiltonian(self)
    if getattr(self,"conserved_sector",None):
        raise NotImplementedError(
            "get_gr: a conserved sector is set (%s), and c_j^dag|GS> and "
            "c_i|GS> are in other sectors; clear it with "
            "set_conserved_sector()" % (self.conserved_sector,))
    mode = self.get_mode(mode=mode)
    if not self.is_hermitian(self.hamiltonian):
        raise NotImplementedError("get_gr: the retarded Green's function "
                                  "is implemented for a Hermitian H only")
    if mode=="ED": G = _gr_ed(self,es,delta,int(i),int(j))
    else: G = _gr_dmrg(self,es,delta,int(i),int(j))
    return (es,G)


def _gr_ed(self,es,delta,i,j):
    """G^R of get_gr on mode="ED": the exact Lehmann sum of both resolvents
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
    emu,vs = edobj.get_diagonalized_hamiltonian()
    emu = np.real(np.asarray(emu))
    U = np.asarray(vs)
    Uh = np.conjugate(U.T)
    def resolvent(A,B,zs):
        a0 = edobj.get_operator(A)
        b0 = edobj.get_operator(B)
        ad = Uh@np.asarray(a0.conj().T@wf0).ravel() # <n|A^dag|GS>
        bv = Uh@np.asarray(b0@wf0).ravel() # <n|B|GS>
        m = np.conjugate(ad)*bv # <GS|A|n><n|B|GS>
        zs = np.asarray(zs,dtype=np.complex128)
        return np.sum(m[None,:]/(zs[:,None]+e_ref-emu[None,:]),axis=1)
    gp = resolvent(self.C[i],self.Cdag[j],es+1j*delta)
    gh = resolvent(self.Cdag[j],self.C[i],-es-1j*delta)
    return np.asarray(gp-gh,dtype=np.complex128)


def _gr_dmrg(self,es,delta,i,j):
    """G^R of get_gr on mode="DMRG": both resolvents by the direct sweeps
    of the session's resolvent_correlator, the solver of
    submode="CVM_explicit", with its certificate read per frequency."""
    if self.itensor_version not in ("python",3) or \
            getattr(self,"_session",None) is None:
        raise NotImplementedError(
            "get_gr: the retarded Green's function on DMRG needs the direct "
            "resolvent solve of itensor_version='python' or 3 (got %r); "
            "use mode='ED' at small size" % (self.itensor_version,))
    from . import cvm, cvmexplicit
    from .groundstate import ground_state_on_session
    from .multioperatortk import canonical
    from .pyitensor.resolvent import certified, DISCARDED_FACTOR
    tol = cvmexplicit.weight_tolerance(self)
    maxm = cvm.correction_vector_maxm(self)
    nsweeps = cvm.inverse_nsweeps(self)
    ground_state_on_session(self) # the chain's state, on the session too
    wf = self.get_gs()
    e0 = self.gs_energy()
    terms_h = self.hamiltonian.to_terms()
    def resolvent(A,B,zs):
        terms_a = (None if canonical.is_dagger_pair(A,B)
                   else A.get_dagger().to_terms())
        recs = self._session.resolvent_correlator(terms_h,B.to_terms(),
                terms_a,wf.cpp_handle,[complex(z) for z in zs],maxm,
                nsweeps,tol,True,"complex")
        from .pyitensor.gse import warn_session_rejections
        warn_session_rejections(self._session,"get_gr") # see cvmexplicit
        return [dict(r) for r in recs]
    rp = resolvent(self.C[i],self.Cdag[j],[e0+w+1j*delta for w in es])
    rh = resolvent(self.Cdag[j],self.C[i],[e0-w-1j*delta for w in es])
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
        self.G = [G[i] for i in range(n)] # sotre those operators
        del self.C  # clean
        del self.Cdag  # clean
        del self.N # clean





class Spinful_Fermionic_Chain(KondoSpectrumMixin,KondoScreeningMixin,ESRSpectrumMixin,
        Fermionic_Chain):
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
        contributes +-1.

        Note these are the *ED* backend's quantum numbers, which is the
        point: the DMRG side of this class is built on 2n spinless
        fermionic sites that know about Nf and nothing about spin, so
        mode="ED" is the only way to target an Sz sector on this chain."""
        return {"Nf":sum(self.Ntot),
                "Sz":sum(self.Nup) + (-1)*sum(self.Ndn)}
    def _ed_only_quantum_numbers(self):
        """Sz, for the reason spelled out above: the DMRG session of this
        class is built on spinless fermionic sites, which carry Nf and no
        notion of spin at all"""
        return {"Sz"}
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
        Many_Body_Chain):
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

    Measured (n=3,4,5,6,12 orbitals, same Hubbard-chain Hamiltonian):
    this class's ctmode="full" is the fastest option among all four
    combinations tried (native/interleaved x explicit/full) at every
    size, including n=12 (24 flat modes) -- e.g. n=6: ~13s (native
    full) vs ~17s (native explicit) vs ~23s (interleaved full) vs ~28s
    (interleaved explicit); n=12: ~620s (native full) vs ~890s
    (interleaved full), a ~30% win that held up even though absolute
    wall-clock numbers at this size are noisy (measured on a
    memory-pressured interactive machine, not a dedicated benchmark
    node -- the *ordering* between native and interleaved, measured in
    the same run under the same conditions, is what's meaningful here,
    not the absolute seconds). Before this C++-accelerated path
    existed, native's only option (ctmode="explicit") still beat
    interleaved's ctmode="full" at n=3..6 by a margin that grew with n
    there, but that growth did NOT continue to n=12, where the two
    ctmode="explicit" numbers alone came back to essentially tied
    (~700s each) -- adding ctmode="full" for this class is what
    restores and extends the win at n=12. See
    examples/four_correlation_tensor_spinful_native for the full
    picture across all four combinations and sizes. Prefer
    ctmode="full" for this class whenever it's available (it is on
    itensor_version=3, "python" and "julia_live").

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
    def get_charge_gap(self,**kwargs):
        """E0(N+d) - E0(N), the energy to add d electrons (d=1 by
        default) to the ground state, see gap.charge_gap: by a penalty on
        N, or in the shifted sector when the chain holds one.

        d: the integer number of particles added (default 1).
        lagrange: the starting weight of the penalty lagrange*(N-N0-d)^2
            (default 1). It is doubled while the lowest state misses N0+d,
            up to 4 times the energy scale of H, where an error is raised.
        info: print each doubling of the penalty (default False).
        mode: "DMRG" or "ED"."""
        return gap.charge_gap(self,sum(self.Ntot),2*len(self.Ntot),**kwargs)
    def get_density(self,**kwargs):
        """
        Return the density in each site, summing over spin channels
        """
        # one sweep on "python" and v3, one vev per site otherwise
        # (correlator.profile_vevs)
        from . import correlator
        return correlator.profile_vevs(self,self.Ntot,**kwargs).real
    def get_magnetization(self,**kwargs):
        """Return magnetization"""
        # in a conserved Sz sector <Sx> and <Sy> are exact zeros
        # (correlator.profile_vevs)
        from . import correlator
        n = len(self.Sz)
        m = correlator.profile_vevs(self,list(self.Sx[:n])+list(self.Sy[:n])
                +list(self.Sz[:n]),**kwargs).real
        return np.array([m[:n],m[n:2*n],m[2*n:]]).T # return magnetization
    def get_onsite_pairing(self,**kwargs):
        """
        Return the onsite pairing <c_{i up} c_{i dn}> of every site, the
        same quantity as Spinful_Fermionic_Chain.get_onsite_pairing.
        self.Delta is half of this operator, so it is not what is measured.
        """
        # an exact zero in a conserved Nf sector (correlator.sector_part)
        from . import correlator
        return correlator.sector_vevs(self,[self.Cup[i]*self.Cdn[i]
                for i in range(len(self.Cup))],**kwargs)
    def get_density_fluctuation(self,**kwargs):
        """Return the electronic density fluctuations"""
        from . import correlator
        d = self.get_density(**kwargs) # total density
        d2 = correlator.profile_vevs(self,[Ni*Ni for Ni in self.Ntot],
                **kwargs).real # one sweep on "python" and v3
        return d2 - d**2 # return density fluctuations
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



class Spinon_Chain(Spinful_Fermionic_Chain):
    """Class for spinon chains"""
    def get_gs(self,**kwargs):
        """Redefine the ground state method"""
        if self.computed_gs: return self.wf0 # return the wavefunction
        P = 1. # parton projector
        for i in range(len(self.Sx)):
            P = P*(-2*self.Nup[i]*self.Ndn[i] + self.Ndn[i] + self.Nup[i])
            #P = P*(1.- self.Nup[i]*self.Ndn[i]) #  Gutzwiller projection
        # kept on arnolditk: this bakes the projector P directly into the
        # Krylov operator (Op = M*(P*x)), a mode algebra/arpacktk.py's
        # IRAM does not support. Also confirmed independently broken
        # ("'NoneType' object has no attribute 'build_operator'", raised
        # before this call is even reached) -- pre-existing, unrelated to
        # the solver choice, not fixed here.
        from .mpsalgebra import mpsarnoldi
        super().gs_energy(**kwargs) # get the GS
        wf = self.wf0
#        wf = None # no initial guess
#        print("Projection",wf.dot(P*wf).real)
        # mpsarnoldi returns (energies, states); taking the pair as the
        # state made every Spinon_Chain call fail on wf.dot
        (es,wfs) = mpsarnoldi(self,self.hamiltonian,mode="GS",P=P,wf=wf)
        wf = wfs[0]
        print("Projection",wf.dot(P*wf).real)
        self.computed_gs = True # computed GS
        self.wf0 = wf # store ground state
        return wf
    def gs_energy(self,**kwargs):
        """Return the projected ground-state energy"""
        wf = self.get_gs(**kwargs) # ground state
        return wf.dot(self.hamiltonian*wf).real # return energy










Fermionic_Hamiltonian = Fermionic_Chain
Spinful_Fermionic_Hamiltonian = Spinful_Fermionic_Chain


def isfermion(self):
    """Function to determine if an object is a valid fermionic object"""
    from .pyfermion.mbfermion import MBFermion
    if type(self)==Fermionic_Chain: return True
    if type(self)==Spinful_Fermionic_Chain: return True
    if type(self)==Spinful_Fermionic_Chain_Native: return True
    if type(self)==Spinful_F_Fermionic_Chain: return True
    if type(self)==MBFermion: return True
    else: return False
    



class Spinful_F_Fermionic_Chain(Fermionic_Chain):
    """
    Class to deal with fermionic Hamiltonians with
    spin degree of freedom
    """
    def __init__(self,n,**kwargs):
        """ Rewrite the init method to take twice as many sites"""
        super().__init__(3*n,**kwargs) # initialize the Hamiltonian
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










