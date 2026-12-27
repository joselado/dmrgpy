from ..algebra import algebra
from .. import multioperator
import scipy.sparse.linalg as slg
from ..algebra import kpm
import numpy as np
from contextlib import contextmanager
from .edchain import EDOperator


is_hermitian = algebra.is_hermitian


def get_dynamical_correlator(self,name=None,submode="KPM",
        wf0=None,T=0.,**kwargs):
    """
    Compute the dynamical correlator
    """
    if name is None:
        raise ValueError("get_dynamical_correlator: name (the two-operator "
                          "tuple) must be given")
    # the broadening of every ED submode, also at T>0, before any
    # diagonalization: delta<=0 returned a curve on KPM, ED, EX, INV, CVM
    # and ROOTN and divided by zero on TD (2026-12-06 hole hunt, left
    # open). The DMRG submodes check it in dynamics.py.
    if "delta" in kwargs:
        from ..cvm import check_delta
        check_delta(kwargs["delta"])

    # `name` arrives already normalized to a MultiOperator pair by
    # Many_Body_Chain.get_dynamical_correlator (an EDchain has no
    # Sx/Sz/C attributes of its own to resolve a string against)
    A = EDOperator(name[0],self).SO # create first operator
    B = EDOperator(name[1],self).SO # create second operator
    h = self.get_hamiltonian() # Hamiltonian as matrix
    herm = is_hermitian(h) # decided once, read by every branch below

    # the resolvent of the DMRG solver of that name is the one of CVM here
    if submode=="CVM_explicit": submode = "CVM"
    # and those of the methods that an exact state leaves nothing to
    # truncate in: the continuation and the poles of the tangent space
    # converge to the Lorentzian sum, the complex contour to real time
    if T==0. and herm:
        if submode in ("CVMimag","TASK"): submode = "INV" # of one state
        elif submode=="TDZ":
            from .thermaldynamics import tdz_keywords
            submode,kwargs = "TD",tdz_keywords(kwargs)

    if T>0.: # finite-temperature Lehmann sum -- the exact reference used
        # to validate the finite-T MPS/METTS dynamical correlator (see
        # vevtk/mettsdynamicalcorrelator.py), the dynamical analog of
        # thermal_vev_ex's static Boltzmann sum in vevtk/thermalvev.py.
        from . import thermaldynamics
        thermaldynamics.check_submode(submode)
        if not herm: # the biorthogonal Lehmann sum
            from . import nhthermal
            return nhthermal.correlator(self,name,T,submode=submode,**kwargs)
        if submode=="EX":
            from .. import dcex
            return dcex.thermal_correlator(self,name,T,**kwargs)
        if submode in ("KPM","TD","TDZ","ROOTN"): # the kernels of T=0
            return thermaldynamics.correlator(
                    thermaldynamics.Ensemble(self,T),A,B,submode,self,**kwargs)
        kwargs.pop("rtol",None) # of the Krylov solve of CVM at T=0
        from . import eigenblocks
        be = eigenblocks.of_ed(self) # None when H is one block
        if be is not None: # block by block, no dense view of the vectors
            return dynamical_correlator_finite_T(h,A,B,T,blocks=be,**kwargs)
        emu,vs = self.get_diagonalized_hamiltonian()
        return dynamical_correlator_finite_T(h,A,B,T,emu=emu,vs=vs,**kwargs)

    if submode=="KPM" and herm:
        # The Hermitian KPM branch below is the one that reads
        # kpm_n_scale and the rescaling window, so its preconditions are
        # checked here, on its own predicate and before any ground-state
        # work; the non-Hermitian KPM reads neither (its count is n=, its
        # window E_max=) and is not held to them. The kpm_n_scale check
        # used to sit one frame up, in Many_Body_Chain.
        # get_dynamical_correlator's mode="ED" push, ahead of this branch,
        # so ED rejected kpm_n_scale=1.5 on a non-Hermitian chain where
        # DMRG accepted it (2026-09-24b audit, finding 5).
        check_kpm_settings(self)
    # A state set with set_gs(), or passed as wf0=, is measured from its
    # own energy <v|H|v>, the convention of EX here and of every DMRG
    # submode; the solved ground state from e0. The KPM window stays on
    # the lowest eigenvalue either way. After set_gs() of a state off the
    # ground manifold, KPM, CVM, INV, ROOTN and TD used to measure it from
    # the solved E_0, EX from its own energy and submode="ED" not at all
    # (2026-09-24c audit, findings 1 and 2).
    injected = wf0 is not None or getattr(self,"_injected_state",False)
    if submode=="ED" and herm and wf0 is None:
        # the full spectrum has the ground manifold in it, so no ground
        # state is solved for
        from .eigenblocks import all_pairs
        level = self.level_blocks() # None for a state given with set_gs()
        if level is not None: return dynamical_correlator_ED(h,A,B,
                blocks=all_pairs(self),level=level,**kwargs)
    if wf0 is None:  wf0 = self.get_gs_array() # compute ground state
    else:
        # the ray x/||x||, as set_gs() takes it: an explicit wf0=2x used to
        # come back 4 times the spectrum of x, while its origin <x|H|x>/<x|x>
        # did not move (2026-09-25b hole hunt, finding 1)
        from ..groundstate import unit_copy
        from .edchain import State
        # state_vector refuses a state of another conserved sector
        wf0 = unit_copy(State(self.state_vector(wf0,"wf0="),self)).v
    if not herm: # non Hermitian Hamiltonians
        # Per-submode, not wholesale -- see the same fix in dynamics.py.
        # This used to substitute the explicit resolvent for every submode
        # but "KPM", which was worst for submode="ED": the exact Lehmann
        # sum that exists precisely to be an independent reference became
        # the approximate resolvent, silently, and matched it bit for bit.
        if submode=="KPM": # non-Hermitian KPM
            if injected: raise RuntimeError("the non-Hermitian KPM "
                "correlator needs the left eigenvector that pairs with the "
                "right state, and a state given with set_gs() or wf0= has "
                "none. Use submode='CVM', whose bra is the conjugate of the "
                "right state, or the solved ground state")
            from ..nonhermitian.kpm import dynamical_correlator_nhkpm_ed
            return dynamical_correlator_nhkpm_ed(self,name=name,**kwargs)
        elif submode in ("CVM","INV"):
            # the non-Hermitian implementation of the same resolvent
            if injected: # that state, from its own complex energy
                from .edchain import State
                from ..nonhermitian.dynamics import \
                        dynamical_correlator_of_state
                e_state = np.vdot(wf0,h@wf0)/np.vdot(wf0,wf0)
                return dynamical_correlator_of_state(self,State(wf0,self),
                        e_state,name=name,**kwargs)
            from ..nonhermitian.dynamics import dynamical_correlator_non_hermitian
            return dynamical_correlator_non_hermitian(self,name=name,**kwargs)
        elif submode=="EX": # backend-agnostic, non-Hermitian-capable
            from .. import dcex
            with _holding(self,wf0): # EX reads the state from self
                return dcex.dynamical_correlator(self,name=name,**kwargs)
        else:
            raise NotImplementedError(
                "get_dynamical_correlator: submode=%r assumes a Hermitian "
                "Hamiltonian and has no non-Hermitian implementation "
                "(KPM/CVM/INV do, and EX is non-Hermitian-capable "
                "already). It used to return the CVM-explicit resolvent "
                "instead, silently -- including for submode='ED', whose "
                "whole purpose is to be an exact independent "
                "reference."%submode)
#    print(wf0)
#    print(np.round(wf0,2))
    # for Hermitian Hamiltonians, continue
    e_low = self.lowest_energy() # the window's bottom
    if injected: e_state = float(np.real(np.conjugate(wf0)@(h@wf0)
                                         /(np.conjugate(wf0)@wf0)))
    else: e_state = e_low
    if submode=="KPM":
        # the window is built on e_low, the origin moved to e_state
        es = np.asarray(kwargs.pop("es",np.linspace(-1.,10,400)))
        (_,y) = dynamical_correlator_kpm(h,e_low,wf0,A,B,chain=self,
                es=es+(e_state-e_low),**kwargs)
        return es,y
    elif submode=="ED": # of the state given, see above for the solved one
        from .eigenblocks import all_pairs
        return dynamical_correlator_ED_state(A,B,wf0,e_state,
                blocks=all_pairs(self),**kwargs)
    elif submode=="EX":
        from .. import dcex
        with _holding(self,wf0): # EX reads the state from self
            return dcex.dynamical_correlator(self,name=name,**kwargs)
    elif submode=="INV":
      return dynamical_correlator_inv(h,wf0,e_state,A,B,mode="full",**kwargs)
    elif submode=="CVM":
      return dynamical_correlator_inv(h,wf0,e_state,A,B,mode="cv",**kwargs)
    elif submode=="ROOTN":
      return dynamical_correlator_rootn(h,e_state,wf0,A,B,**kwargs)
    elif submode=="TD":
      from .. import timedependent
      # wf0 forwarded, so that both halves of a pair that takes two
      # evolutions are measured in the same state, and in the one every
      # other submode here uses (edtk/timedependent.evolution_DC)
      return timedependent.dynamical_correlator(self,mode="ED",
              name=name,wf0=wf0,e0=e_state,**kwargs)
    elif submode=="SECTOR":
        # Named explicitly rather than left to the generic message below,
        # because the two ways of arriving here look nothing alike to the
        # caller: an explicit mode="ED", or mode.py's *silent* DMRG->ED
        # fallback (extension not compiled, or itensor_version=3 on a
        # <3-site chain), which turns a perfectly well-formed DMRG call
        # into an ED one without anybody asking.
        raise NotImplementedError(
            "get_dynamical_correlator: submode='SECTOR' is DMRG-only -- it "
            "sums a Lehmann representation over the eigenstates of one "
            "conserved-quantum-number sector, and the ED backend has no "
            "sector support (restricting ED to a sector is a submatrix "
            "problem, not this method). This call reached ED either via "
            "mode='ED' or via mode.py's fallback (the compiled extension "
            "is missing, or itensor_version=3 on a chain with fewer than 3 "
            "sites). Use mode='DMRG' with itensor_version=3 or "
            "itensor_version='python'; compare against mode='ED', "
            "submode='ED', which is the exact full Lehmann sum.")
    else:
        # A bare `raise` here (no active exception to re-raise) used to
        # crash with a confusing "RuntimeError: No active exception to
        # reraise" instead of naming the actual problem -- confirmed
        # directly: reachable via mode.py's own silent DMRG->ED fallback
        # whenever the requested submode (e.g. "TDZ", a DMRG/TDVP-only
        # complex-time-evolution method with no ED counterpart at all)
        # isn't one of the ones implemented above.
        raise NotImplementedError(
            "get_dynamical_correlator: submode=%r has no ED implementation"
            % (submode,))


@contextmanager
def _holding(self,wf0):
    """The ED object self with the vector wf0 as its state inside the with
    block, for a reader that takes the state from get_gs() (submode="EX")"""
    old = getattr(self,"wf0",None),self.computed_gs # no wf0 before a solve
    self.wf0,self.computed_gs = wf0,True
    try: yield
    finally: self.wf0,self.computed_gs = old


def get_kpm_emax(chain,m,e0):
    """Return the KPM energy-scale estimate (top of the spectrum of the
    shifted Hamiltonian m=h-e0*Id), cached on the chain. This depends
    only on the Hamiltonian and its ground-state energy, not on the
    operators being correlated, so callers that sweep the same chain
    over several sites/operators (e.g. dynamicstk/spincorrelators.py)
    would otherwise repeat this ARPACK/dense eigenvalue solve on every
    single call."""
    if chain is not None and chain._kpm_emax_cache is not None:
        (cached_e0,cached_emax) = chain._kpm_emax_cache
        if cached_e0==e0: return cached_emax
    # n=1: only the top level is read. Asking for 3 made the deflated
    # ARPACK solve work through the top multiplet (the (N+1)-fold
    # ferromagnetic one of a Heisenberg chain) for nothing, about half of
    # the whole ED KPM correlator at 16 spins
    emax = -algebra.lowest_eigenvalues(-m,n=1)[0] # top of the spectrum
    if chain is not None: chain._kpm_emax_cache = (e0,emax)
    return emax


def dynamical_correlator_kpm(h,e0,wf0,A,B,chain=None,
        delta=1e-1,es=np.linspace(-1.,10,400),kernel="jackson",
        hodc_order=6,hodc_eta=None):
    """Chebyshev (KPM) dynamical correlator against the exact ED
    Hamiltonian.

    The rescaling and the moment count are the same ones the DMRG routes
    use (kpmdmrg.py and the backends' own kpm_dynamical_correlator): the
    spectrum is centred on the middle of the many-body bandwidth and
    rescaled so that it fills `kpm_scale` of the Chebyshev interval, and
    the number of moments comes from algebra/kpm.py's
    polynomials_for_broadening, so that `delta` is the broadening it is
    everywhere else, FWHM = 2*delta at the band centre.

    Both used to be this route's own: the window was
    3*max(|E_0|,|E_max-E_0|), three times wider than the bandwidth on a
    small chain, and the count was 4*int(2*window/delta). The two
    mistakes partly cancelled, leaving a line 0.90*delta wide against the
    DMRG route's 1.06*delta and the resolvent submodes' 2*delta, i.e. the
    same submode name computing a visibly different curve on the two
    solvers -- open item O2 of the 2026-09 audit, measured there at
    max|ED-DMRG| = 6.8e-01 against exact peaks of 0.61.

    kernel, hodc_order and hodc_eta are the reconstruction of the DMRG
    route (kpmdmrg.dynamical_correlator_from_moments), with the same
    width: hodc_eta in energy units, or else the delta the moments were
    computed for, rescaled onto the Chebyshev interval. They were not
    accepted here, so kernel="hodc" raised a TypeError on mode="ED"."""
    mus,width,half,npol,delta = kpm_moments(h,e0,wf0,A,B,chain,delta)
    if kernel=="hodc": # in the rescaled units of m/half, as on DMRG
        hodc_eta = (hodc_eta if hodc_eta is not None else delta)/half
    # es-width/2 is the centred grid, so the requested energies go back out
    return es,kpm.profile_of_moments(mus,scale=half,x=es-width/2.,
            kernel=kernel,hodc_order=hodc_order,hodc_eta=hodc_eta)[1]


def kpm_moments(h,e0,wf0,A,B,chain,delta):
    """(mus, width, half, n, delta) of dynamical_correlator_kpm: the
    moments <A^dag wf0|T_k|B wf0> of the band, of that width, centred and
    divided by half, their number n and the delta they are computed for"""
    A = np.conjugate(A.T)
    vi = B@wf0 # first wavefunction
    vj = A@wf0 # second wavefunction
    from scipy.sparse import identity
    idm = identity(h.shape[0])
    m = -idm*e0+h # shifted so the ground state sits at zero
    width = get_kpm_emax(chain,m,e0) # bandwidth E_max-E_0 (cached per chain)
    # Many_Body_Chain.get_dynamical_correlator pushes both of these onto
    # the ED object before dispatching here; the defaults are for an
    # EDchain driven directly, which no public entry point does.
    kpm_scale = getattr(chain,"kpm_scale",0.7)
    n_scale = getattr(chain,"kpm_n_scale",1)
    # kpm_extrapolate, as on DMRG (kpmdmrg.dynamical_correlator_moments):
    # the moments of a broadening kpm_extrapolate_factor times wider,
    # continued to that factor times more by kpm.extrapolate_moments
    extrapolate = getattr(chain,"kpm_extrapolate",False)
    if extrapolate: delta = delta*chain.kpm_extrapolate_factor
    # physical half-width of the rescaled interval. A band narrower than
    # 10*delta is scaled as one of that width about its own centre: the line
    # keeps the width delta, and one energy level is no division by zero
    half = max(width,10.*delta)*kpm_scale
    npol = kpm.polynomials_for_broadening(half,delta,n_scale=n_scale)
    mc = m - idm*(width/2.) # centre the band, as the DMRG route does
    mus = kpm.get_moments_vivj(mc/half,vi,vj,n=npol)
    if extrapolate: mus = extrapolate_moments(chain,mus,
            float(np.linalg.norm(vi)*np.linalg.norm(vj)))
    return mus,width,half,npol,delta


def extrapolate_moments(chain,mus,bound):
    """The moments continued with the kpm_extrapolate settings of the
    chain, bound the product of the norms of their two vectors"""
    from ..algebra.kpmextrapolate import extrapolate_bounded
    return np.asarray(extrapolate_bounded(mus,bound,
            lambda m: kpm.extrapolate_moments(m,
                fac=chain.kpm_extrapolate_factor,
                extrapolation_mode=chain.kpm_extrapolate_mode)))


def check_kpm_settings(self):
    """The settings that the Hermitian KPM route of ED reads, checked
    before any ground-state work"""
    if getattr(self,"kpm_energy_truncate",False):
        # Holzner's energy truncation and its ground-state-anchored
        # window exist on the v3 and "python" DMRG routes only. This
        # route always used the bandwidth-centred window, so under the
        # flag it returned the untruncated curve bit for bit while
        # v3/"python" computed a different one (2026-09-24b audit,
        # finding 4), and below kpm_scale=1/2 a diverging one.
        raise NotImplementedError(
            "kpm_energy_truncate is not implemented on the ED KPM "
            "route (it is implemented for itensor_version=3 and "
            "itensor_version='python' DMRG only); this route always "
            "uses the bandwidth-centred window. Set "
            "kpm_energy_truncate=False, or use "
            "submode='ED' for the exact spectrum. Note mode.py routes "
            "to ED on its own when the requested C++ extension is "
            "unavailable, or for itensor_version=3 on a chain with "
            "fewer than 3 sites.")
    kpm.validate_kpm_n_scale(getattr(self,"kpm_n_scale",1))
    if getattr(self,"kpm_extrapolate",False):
        from ..algebra import kpmextrapolate
        kpmextrapolate.check_extrapolation_mode(
            getattr(self,"kpm_extrapolate_mode","plain"))
        kpmextrapolate.require_statsmodels()


def dynamical_correlator_moments(self,name,T=0.,delta=1e-1):
    """(mus,emin,emax,scale,n,delta) of the ED KPM route, those of
    kpmdmrg.dynamical_correlator_moments: the moments <A^dag|T_k|B> that
    submode="KPM" reconstructs, of the ground state (or the one of
    set_gs()) or of the thermal state. emin carries the energy that
    frequencies are measured from (kpmdmrg.BandEdge)."""
    from ..cvm import check_delta
    from ..kpmdmrg import BandEdge
    check_delta(delta)
    h = self.get_hamiltonian()
    if not is_hermitian(h): raise NotImplementedError(
        "get_dynamical_correlator_moments needs a Hermitian Hamiltonian: the "
        "moments of the non-Hermitian KPM are different at every frequency")
    check_kpm_settings(self)
    A,B = [EDOperator(x,self).SO for x in name]
    if T>0.:
        from . import thermaldynamics as td
        return td.thermal_moments(td.Ensemble(self,T),A,B,self,delta)
    wf0 = self.get_gs_array()
    e0 = self.lowest_energy()
    mus,width,half,n,delta = kpm_moments(h,e0,wf0,A,B,self,delta)
    origin = e0
    if getattr(self,"_injected_state",False):
        origin = np.real(np.vdot(wf0,h@wf0)/np.vdot(wf0,wf0))
    return mus,BandEdge(e0,origin),e0+width,1./half,n,delta


def dynamical_correlator_rootn(h,e0,wf0,A,B,delta=1e-1,
        es=np.linspace(-1.,10,400),N=8,nkry=None):
    """Compute the dynamical correlator with the root-N Krylov-space
    correction-vector method (Nocera & Alvarez, arXiv:2204.03165), against
    the exact ED Hamiltonian -- see algebra/rootn.py for the algorithm.
    N is the number of root-N steps (N=1 recovers the "conventional"
    Krylov-space correction-vector method of Nocera, PRE 2016); nkry is
    the Lanczos subspace dimension used at every step (the ED analogue of
    the bond dimension m in the paper's MPS/DMRG setting). None grows it
    at each frequency until the resolvent is converged; a given value is
    kept, with a warning where it is too small.

    A is used as-is (no dagger), as in dynamical_correlator_ED /
    dynamical_correlator_inv above -- unlike dynamical_correlator_kpm,
    which conjugate-transposes A for its own vi/vj construction. The
    returned quantity is dynamics.py's house convention, the complex
    Lehmann density i*(G^R-G^A)/(2*pi), so it is directly comparable to
    submode="ED"/"CVM"/"INV"/"KPM"/"EX".

    That comparability claim used to be in this docstring while being
    measurably false in *both* directions: this submode returned
    -Im(G^R)/pi, submode="ED" returned the real part of the density, and
    only "CVM"/"INV" were on the density itself. All three now agree; see
    algebra/rootn.py::rootn_correlator for what changed and what
    it costs. (2026-09 audit, finding #5.)"""
    from ..algebra.rootn import rootn_correlator
    return es,rootn_correlator(h,wf0,e0,A,B,es,delta,N=N,nkry=nkry)


def lehmann_terms(initial,final,e0,a0,b0):
    """The matrix elements of sum_i p_i sum_n <i|a0|n><n|b0|i> f(E_n-E_i).

    initial is a list of (basis indices, vectors, energies, weights), the
    states |i> with their energies counted from e0 (BlockEigen.states), and
    final the BlockEigen that holds every |n>. One entry (E_i, p_i, E_n,
    <i|a0|n>, <n|b0|i>) comes per block of final that both operators reach.
    The products start from the vectors |i>, since at T=0 they are few."""
    from scipy.sparse import csc_matrix,csr_matrix
    def real(a): # real arithmetic where it is exact
        r = algebra._real_matrix(a)
        return a if r is None else r
    a0,b0 = csr_matrix(real(a0)),csc_matrix(real(b0))
    for idx,v,e,p in initial:
        bra = np.asarray(a0[idx].T@np.conjugate(v)).T # <i|a0
        ket = np.asarray(b0[:,idx]@v) # b0|i>
        reached = np.intersect1d(final.label[np.any(bra!=0,axis=0)],
                                 final.label[np.any(ket!=0,axis=1)])
        for c in reached:
            n,u = final.blocks[c],final.U[c]
            yield (e,p,final.e[final.levels[c]]-e0,bra[:,n]@u,
                   np.conjugate(u).T@ket[n])


def lehmann_density(initial,final,e0,a0,b0,es,delta):
    """The Lehmann density of the states of lehmann_terms,
    sum_i p_i sum_n <i|a0|n><n|b0|i> delta/(pi((w-E_n+E_i)^2+delta^2))"""
    from .polesum import PoleSum
    es = np.asarray(es,dtype=float)
    terms = list(lehmann_terms(initial,final,e0,a0,b0))
    if len(terms)==0: return np.zeros(len(es),dtype=np.complex128)
    s = PoleSum(es,delta,sum(A.size for _,_,_,A,_ in terms),
                min(np.min(ej)-np.max(ei) for ei,_,ej,_,_ in terms),
                max(np.max(ej)-np.min(ei) for ei,_,ej,_,_ in terms))
    for ei,p,ej,A,B in terms: _add_pairs(s,ei,ej,A,B,p)
    return delta*s.result()/np.pi


def ground_level(blocks,dex=1e-5,delta=None,cols=None):
    """The initial states of dynamical_correlator_ED, those of a BlockEigen
    with an excitation energy below dex, with equal weights: (the list for
    lehmann_terms, the lowest energy). With delta the cutoff is checked
    (check_dex_sensitivity). cols as in BlockEigen.states."""
    e0 = np.min(blocks.e)
    ex = blocks.e-e0
    if delta is not None: check_dex_sensitivity(ex,dex,delta=delta)
    p = np.where((ex<dex)|(ex==0.),1.,0.) # the lowest state at dex=0 too
    return blocks.states(ex,p/np.sum(p),cols=cols),e0


def check_dex_sensitivity(ex,dex,factor=3.,delta=None):
    """Warn when the equal-weight `dex` cutoff of dynamical_correlator_ED
    is doing real work: placed inside a cluster of levels rather than in a
    clean gap, or averaging over levels the broadening resolves.

    The cutoff is a step function of the excitation energy, so the answer
    only depends on its exact value when some eigenvalue sits close to it.
    "Close" here is within `factor` on either side, i.e. in
    [dex/factor, dex*factor]: a level just below is included with full
    weight and one just above is dropped entirely, and an infinitesimal
    change of the swept parameter can move one across. `ex` is the array
    of excitation energies (ascending, already relative to the ground
    state).

    That window cannot see a cutoff lying far above the levels it
    swallows, which is where the second test comes in, when the
    broadening `delta` is given: the equal-weight average is a
    degenerate-manifold average only while the manifold is unresolved,
    so it warns once the manifold's own width ex[nex-1] exceeds delta,
    the contract get_kondo_spectrum's n_gs already uses. Both tests are
    needed. With the absolute default dex=1e-5 and a Hamiltonian written
    in small units, every level can sit below dex/3: the first test is
    then silent while the call averages over the whole spectrum with
    equal weight, i.e. returns the infinite-temperature spectrum -- 0.738
    of the peak off the T=0 one on a 6-site Heisenberg chain written as
    s*H at s=1e-7, with no warning (2026-09-25b audit, finding 15). The
    width test is scale-free and can never fire on a genuine multiplet
    (its width is roundoff), nor whenever dex <= delta; nex=1 has width
    0, so a non-degenerate ground state is never reached by it."""
    import warnings
    nex = len(ex[ex<dex]) # size of the equal-weight initial manifold
    near = ex[(ex>=dex/factor) & (ex<=dex*factor)] # levels straddling it
    if len(near)>0:
        warnings.warn(
            "dynamical_correlator_ED: %d eigenvalue(s) lie within a factor "
            "%g of the dex=%g cutoff (lowest such level at %g), so the equally-weighted "
            "initial manifold (nex=%d) depends on exactly where dex was "
            "placed and can jump discontinuously as a swept parameter moves a "
            "level across it. Choose dex relative to the splittings being "
            "resolved, or pass a small T to get_dynamical_correlator for the "
            "Boltzmann-weighted finite-temperature sum instead."
            %(len(near),factor,dex,near[0],nex),
            RuntimeWarning,stacklevel=3)
    if delta is not None and nex>1:
        width = ex[nex-1] # ex is ascending, so this is the manifold's width
        if width>abs(delta):
            warnings.warn(
                "dynamical_correlator_ED: the dex=%g cutoff takes nex=%d "
                "of the %d eigenstates as the initial manifold and weights "
                "them equally, but that manifold is %g wide, %.3g times the "
                "broadening delta=%g: these are levels the requested "
                "resolution separates, not one degenerate ground state, so "
                "the result is not a ground-state correlator (with nex "
                "equal to the whole spectrum it is the infinite-temperature "
                "one). dex is an absolute energy: choose it relative to the "
                "splittings of this Hamiltonian, in its units, or pass a "
                "small T to get_dynamical_correlator for the "
                "Boltzmann-weighted sum."
                %(dex,nex,len(ex),width,width/abs(delta),delta),
                RuntimeWarning,stacklevel=3)


def dynamical_correlator_ED(h,a0,b0,delta=2e-2,
        emu=None,vs = None,
        dex = 1e-5, # this is a tolerancy to consider something a GS
        es=np.linspace(-1.0,10.0,600),blocks=None,level=None):
    """Compute a zero-temperature dynamical correlator, from the
    eigenpairs of h: an eigenblocks.BlockEigen in blocks, or emu and vs.
    level is the BlockEigen the ground level is read from, blocks itself
    when it is None (EDchain.level_blocks).

    `dex` is a *hard, equal-weight* cutoff: every eigenstate with an
    excitation energy below it is taken as part of the initial manifold
    and given the same weight 1/nex (see ground_level above). That is
    only physical when the manifold is genuinely degenerate. When it is
    split by an amount comparable to `dex` -- e.g. a Zeeman-field sweep
    whose splitting grows through the cutoff -- the result jumps
    discontinuously as states cross the threshold: a state at 0.99*dex
    counts fully, one at 1.01*dex not at all, and the sweep partially
    averages over the very splitting it is meant to resolve. `dex` has to
    be chosen relative to the splittings being resolved, and no single
    value works for both ends of such a sweep.

    For that regime use the finite-temperature route instead: pass a
    small `T` to get_dynamical_correlator, which dispatches to
    dynamical_correlator_finite_T and populates the manifold with exact
    Boltzmann weights, reproducing this function's degenerate-manifold
    average smoothly as T->0 rather than through a step. The equal-weight
    cutoff is kept as the T=0 default so existing callers' results are
    unchanged; check_dex_sensitivity above warns when the answer depends
    on where the cutoff was placed, and when the manifold it takes is
    wider than the broadening `delta`, i.e. not a degenerate manifold at
    all (which, `dex` being absolute, is what a Hamiltonian written in
    small units runs into: below a spectral width of about dex/3 every
    eigenstate is averaged in)."""
    if blocks is None:
        if emu is None or vs is None: # if not provided
            emu,vs = algebra.eigh(h) # compute them
        from .eigenblocks import BlockEigen
        blocks = BlockEigen.whole(emu,vs)
    initial,e0 = ground_level(blocks if level is None else level,dex,delta)
    # The final-state sum runs over the FULL spectrum. It used to be cropped
    # to `emu<np.max(es)`, an absolute eigenvalue against a frequency
    # measured from the ground state, so a constant in H changed the answer
    # and H+10*Id cropped the whole spectrum away. A crop on the excitation
    # energy is not the fix either: on the 5-orbital atom of
    # tests/test_atom_iets.py (delta=1e-3, es to 0.1) the tails of the
    # dropped states are 8.2e-3 of the peak. lehmann_terms contracts the
    # few initial states first, so the full sum costs little.
    #
    # The return is the complex Lehmann density, dynamics.py's house
    # convention. It used to be the sum over Re(M_n) alone, up to 68% of
    # the peak off on <Cdag_i ... C_j> with complex hoppings (2026-09
    # audit, finding #5).
    return (es,lehmann_density(initial,blocks,e0,a0,b0,es,delta))

def dynamical_correlator_ED_state(a0,b0,wf,e_state,blocks,delta=2e-2,
        es=np.linspace(-1.0,10.0,600),dex=None):
    """The exact Lehmann density of one given state rather than of the dex
    manifold: sum_n M_n delta/(pi((w - (E_n - e_state))^2 + delta^2)) with
    M_n = <wf|a0|n><n|b0|wf>, over the full spectrum in blocks, an
    eigenblocks.BlockEigen, wf normalized here.
    dynamical_correlator_ED's equal-weight manifold average reads no state
    at all, so after set_gs() of a non-degenerate excited eigenstate, or
    with an explicit wf0=, it returned the ground state's spectrum, 2.834
    off the set state's on a 2.835 peak (2026-09-24c audit, finding 2).
    For wf the ground state this is dynamical_correlator_ED at nex=1.
    dex, the width of dynamical_correlator_ED's ground manifold, is taken
    and has no effect: the initial state here is the one state given. It
    used to raise TypeError, so a call that works on the solved ground
    state failed after set_gs()."""
    wf = np.asarray(wf).reshape(-1,1)
    wf = wf/np.linalg.norm(wf)
    initial = [(np.arange(len(wf)),wf,np.zeros(1),np.ones(1))]
    return es,lehmann_density(initial,blocks,e_state,a0,b0,es,delta)


def dynamical_correlator_finite_T(h,a0,b0,T,delta=2e-2,
        emu=None,vs=None,
        es=np.linspace(-1.0,10.0,600),blocks=None):
    """Finite-temperature dynamical correlator via the exact Lehmann sum
    (arXiv:2405.18484, Eq. before Sec. II.D):

        C_AB(omega) = (1/Z) sum_{n,m} exp(-beta*E_n) <n|A|m><m|B|n>
                      * [same +-i*delta kernel dynamical_sum_thermal uses at
                         omega = E_m - E_n]

    the finite-T generalization of dynamical_correlator_ED's T=0 sum
    (the equal-weight average over the levels below dex)
    to a full thermal average over every eigenstate weighted by its
    exact Boltzmann factor. Unlike thermal_vev_ex (vevtk/thermalvev.py),
    which sums over a possibly-truncated set of excited states obtained
    from sparse/partial diagonalization and must therefore check the
    left-out Boltzmann weight is negligible, emu/vs here always come from
    a full dense diagonalization (get_diagonalized_hamiltonian ->
    algebra.eigh), so the Boltzmann weight is exact and no truncation
    safety check is needed -- the only limit is algebra.maxsize's
    existing hard cap on how large a Hilbert space can be fully
    diagonalized at all.

    With blocks, an eigenblocks.BlockEigen of h, the sum runs over the
    pairs of symmetry blocks that both operators connect, each pair with
    the same kernel: the same terms, every other one an exact zero, and
    the dense eigenvectors are never formed."""
    if blocks is not None:
        return _finite_T_blocks(blocks,a0,b0,T,delta,es)
    if emu is None or vs is None: # if not provided
        emu,vs = algebra.eigh(h) # compute them
    ex = emu-np.min(emu) # excitations, ascending

    beta = 1./T
    weights = np.exp(-beta*ex)
    weights = weights/weights.sum() # exact Boltzmann weight, full spectrum

    # Both index spaces run over the FULL spectrum. The final-state (j)
    # axis used to be cropped to `emu<np.max(es)` -- the same
    # absolute-vs-ground-state-relative confusion dynamical_correlator_ED
    # carried, and removed there for the same three reasons (a constant
    # added to H changed the answer, a high-lying spectrum cropped itself
    # away entirely, and the surviving count depended on the width of the
    # es window; see that function's comment). Unlike the T=0 case there
    # is no slicing shortcut available here -- dynamical_sum_thermal sums
    # over *every* initial state i with its own Boltzmann weight, so every
    # row and column of A and B is genuinely read -- and these products
    # are therefore O(dim*n^2), the same order as the dense eigh this
    # function already performs unconditionally. That is the price of the
    # exactness this routine exists to provide: it is the reference the
    # METTS finite-temperature correlator is validated against, and its
    # own docstring promises an exact Boltzmann weight over the full
    # spectrum. Cropping i's axis specifically must never come back: the
    # numerator would lose thermally-populated states above emax while
    # `weights` (computed from the full spectrum above) still counted them
    # in the normalization, a silent under-count at any T large enough for
    # those states to matter.
    from .eigenblocks import in_basis
    U = np.asarray(vs) # (dim, n) -- every eigenstate, both axes
    if not np.any(np.imag(U)): U = np.ascontiguousarray(np.real(U))
    A = in_basis(U,a0,U) # (n,n): <i|A|j>
    if _is_adjoint(a0,b0): B = np.conjugate(A).T
    else: B = in_basis(U,b0,U) # (n,n): <j|B|i>
    if thermal_pole_sum: # the poles binned, see edtk/polesum.py
        out = dynamical_sum_thermal_closed(ex,ex,es,delta,A,B,weights)
    else:
        out = dynamical_sum_thermal(ex,ex,es,delta,A,B,weights) # perform the summation
    # Same kernel, same convention fix as dynamical_correlator_ED above:
    # i*out/(2*pi) is the (thermally weighted) complex Lehmann density,
    # dynamics.py's house convention; -out.imag/(2*pi) dropped Im of the
    # matrix element. Unchanged whenever that element is real.
    return (es,1j*out/(2*np.pi)) # return correlator


def _finite_T_blocks(be,a0,b0,T,delta,es):
    """dynamical_correlator_finite_T over the block pairs (b,c) with
    <b|a0|c> and <c|b0|b> both nonzero, see there"""
    es = np.asarray(es,dtype=float)
    ex = be.e-np.min(be.e) # excitations from the global ground state
    weights = np.exp(-ex/T)
    weights = weights/weights.sum() # exact Boltzmann weight, full spectrum
    Ab = be.operator_blocks(a0) # <i|A|j>, i in b and j in c
    if _is_adjoint(a0,b0):
        Bb = {(c,b):np.conjugate(m).T for (b,c),m in Ab.items()}
    else: Bb = be.operator_blocks(b0) # <j|B|i>
    # no path b -> c -> b, no term
    pairs = [(b,c) for (b,c) in Ab if (c,b) in Bb]
    if not thermal_pole_sum:
        out = np.zeros(len(es),dtype=np.complex128)
        for (b,c) in pairs:
            li,lj = be.levels[b],be.levels[c]
            out += dynamical_sum_thermal(ex[li],ex[lj],es,delta,
                    Ab[(b,c)],Bb[(c,b)],weights[li])
        return (es,1j*out/(2*np.pi))
    from .polesum import PoleSum
    width = np.max(ex)
    s = PoleSum(es,delta,sum(Ab[p].size for p in pairs),-width,width)
    for (b,c) in pairs:
        li,lj = be.levels[b],be.levels[c]
        _add_pairs(s,ex[li],ex[lj],Ab[(b,c)],Bb[(c,b)],weights[li])
    return (es,delta*s.result()/np.pi)


def _is_adjoint(a,b):
    """Whether the matrix b is a^dagger entry by entry, with no tolerance"""
    from scipy.sparse import csr_matrix
    d = csr_matrix(b)-csr_matrix(np.conjugate(a).T)
    return d.nnz==0 or not np.any(d.data)


def _add_pairs(s,ex_i,ex_j,A,B,weights):
    """The poles E_j-E_i with weights p_i A_ij B_ji, given to the PoleSum s
    a group of initial states at a time"""
    from .polesum import CHUNK
    step = max(1,CHUNK//max(1,len(ex_j)))
    for i in range(0,len(ex_i),step):
        k = slice(i,i+step)
        s.add(ex_j[None,:]-ex_i[k,None],weights[k,None]*A[k]*B[:,k].T)


def dynamical_sum_thermal(ex_i,ex_j,ws,delta,A,B,weights):
    """The thermal Lehmann sum term by term, over *every* initial state i,
    weighting each by its own Boltzmann factor `weights[i]` (already
    normalized to sum to 1 over the full spectrum). A is (n_i,n_j) =
    <i|A|j>, B is (n_j,n_i) = <j|B|i>; ex_i/ex_j are already expressed relative to the same shared zero (the global
    ground-state energy, both derived from the same `ex` in the caller)
    -- deliberately *not* independently re-zeroed against their own
    separate minima here, since ex_i and ex_j only agree on their zero
    point because both were shifted the same way before being split."""
    out = np.zeros(len(ws),dtype=np.complex128) # initialize
    AB = weights[:,None]*A*B.T
    x = ex_i[:,None]-ex_j[None,:]
    for iw,w in enumerate(ws): # loop over frequencies
        out[iw] = np.sum(AB*(1./(w+1j*delta+x)-1./(w-1j*delta+x)))
    return out # return dynamical correlator


# dynamical_correlator_finite_T sums the poles in bins (edtk/polesum.py). A
# switch only so that the term by term sum can be measured against it.
thermal_pole_sum = True


def dynamical_sum_thermal_closed(ex_i,ex_j,ws,delta,A,B,weights):
    """dynamical_sum_thermal with its kernel in closed form,

        1/(x+i*delta) - 1/(x-i*delta) = -2i*delta/(x^2+delta^2),

    x = w+E_i-E_j, and the sum over the pairs (i,j) done by
    polesum.PoleSum, which agrees with the sum term by term to rounding."""
    from .polesum import PoleSum
    ex_i,ex_j = np.asarray(ex_i),np.asarray(ex_j)
    if len(ex_i)==0 or len(ex_j)==0: return np.zeros(len(ws),dtype=np.complex128)
    s = PoleSum(ws,delta,len(ex_i)*len(ex_j),np.min(ex_j)-np.max(ex_i),
                np.max(ex_j)-np.min(ex_i))
    _add_pairs(s,ex_i,ex_j,np.asarray(A),np.asarray(B),np.asarray(weights))
    return s.result()*(-2j*delta) # return dynamical correlator


def dynamical_correlator_inv(h0,wf0,e0,A,B,es=np.linspace(-1,10,600),
        delta=3e-2,mode="cv",**kwargs):
  """Calculate a correlation function AB in a frequency window"""
  ## default method
  if mode=="cv": # every frequency from one Krylov space
      return es,cv_spectrum(h0,wf0,A,B,np.asarray(es)+e0,delta,**kwargs)/np.pi
  from ..distribution import refuse_unknown_keywords
  kwargs.pop("rtol",None) # of the Krylov solve
  refuse_unknown_keywords("submode='INV'",kwargs)
#  iden = np.identity(h0.shape[0],dtype=np.complex128) # identity
  from scipy.sparse import identity
  iden = identity(h0.shape[0],dtype=np.complex128) # matrix to use
  out = []
  for e in es: # loop over energies
      if mode=="full": # using exact inversion
          g1 = algebra.inv(iden*(e+e0+1j*delta)-h0)
          g2 = algebra.inv(iden*(e+e0-1j*delta)-h0)
          g = 1j*(g1-g2)/2.
          op = A@g@B # operator
          o = algebra.braket_wAw(wf0,op) # correlator
      else: raise ValueError("dynamical_correlator_inv: unknown mode %r, "
                             "use \"full\" or \"cv\"" % (mode,))
      out.append(o)
  return es,np.array(out)/np.pi # return result



# the largest Krylov space of cv_spectrum
CV_MAX_KRYLOV = 20000


def cv_spectrum(h0,wf0,si,sj,ws,delta,rtol=1e-9):
    """<wf0|si delta/((w-h0)^2+delta^2) sj|wf0> at every w of ws, for a
    Hermitian h0: the correction vector (h0-w-i*delta)^-1 sj|wf0>, whose
    imaginary part this is, solved for all the frequencies at once.

    The Krylov space of h0 from sj|wf0> is the same for every shift
    w+i*delta, so one Lanczos run serves them all. The residual of each
    shifted system follows from the last entry of (T-z)^-1 e_1, T the
    tridiagonal projection of h0, by a recurrence that costs a few
    operations per step; the run ends when the largest one, relative to the
    right-hand side, is at most rtol. The vectors are not kept: only their
    scalar products with si^dagger|wf0> enter. They lose their
    orthogonality, as those of conjugate gradients do, which adds copies of
    converged levels to T and leaves the sum as it is."""
    from scipy.linalg import eigh_tridiagonal
    from scipy.sparse import csr_matrix
    b = np.asarray(sj@wf0).reshape(-1)
    a = np.asarray(np.conjugate(si).T@wf0).reshape(-1)
    z = np.asarray(ws,dtype=float).reshape(-1)+1j*delta
    norm = np.linalg.norm(b)
    if norm==0. or len(z)==0: return np.zeros(len(z),dtype=np.complex128)
    h = algebra._real_matrix(h0)
    if h is None: h = h0
    elif not np.any(np.imag(b)): b = np.ascontiguousarray(np.real(b))
    h = csr_matrix(h)
    q,qold,beta = b/norm,0.,0.
    al,be,c = [],[],[] # diagonal and off-diagonal of T, <a|q_j>
    g,d = 1.,np.inf # |last entry| of (T-z)^-1 e_1, last pivot of T-z
    scale = 0.
    while True:
        c.append(np.vdot(a,q))
        r = h@q-beta*qold
        x = float(np.real(np.vdot(q,r)))
        r = r-x*q
        d = x-z-beta**2/d
        g = g*(beta if al else 1.)/np.abs(d)
        al.append(x)
        beta = float(np.linalg.norm(r))
        scale = max(scale,abs(x)+beta)
        if beta<=1e-14*scale or beta*np.max(g)<=rtol: break
        if len(al)==CV_MAX_KRYLOV:
            import warnings
            warnings.warn("CVM on ED: the relative residual is still %.1e "
                    "after %d products with H; take a larger delta"
                    % (beta*np.max(g),len(al)),RuntimeWarning,stacklevel=4)
            break
        be.append(beta)
        q,qold = r/beta,q
    t,Y = eigh_tridiagonal(np.array(al),np.array(be))
    from .polesum import PoleSum
    s = PoleSum(z.real,delta,len(t),t[0],t[-1])
    s.add(t,norm*Y[0]*(np.array(c)@Y))
    return delta*s.result()


# dimension from which solve_cv_pair applies H twice and does not square it
CV_APPLY_TWICE = 2000


def solve_cv_pair(h0,wf0,si,sj,w,delta=0.0,rtol=1e-6):
    """solve_cv at +delta and at -delta from one conjugate gradient solve.
    The two systems have the same matrix, since (h0-w)^2 + delta^2 is even
    in delta, and right-hand sides of opposite sign, and CG from the zero
    start is odd in b step by step (r, p, q and x change sign, rho, alpha,
    beta and the residual norm do not), so the -delta solve is exactly
    minus the +delta one, and (h0-w)(-x)/(-delta) is exactly the +delta
    term. The two values are those of two solve_cv calls, at half the
    cost. A real H with a real right-hand side is solved in float64, and
    from CV_APPLY_TWICE states on H is applied twice in place of its
    square, which has several times its entries."""
    from scipy.sparse import identity,csr_matrix
    b = np.asarray(-delta*(sj@wf0)).reshape(-1) # create the b vector
    h = algebra._real_matrix(h0)
    if h is None or np.any(np.imag(b)) or np.imag(w)!=0: h = h0
    else: b,w = np.ascontiguousarray(b.real),float(np.real(w))
    h = csr_matrix(h)
    n = h.shape[0]
    dtype = np.result_type(h.dtype,b.dtype)
    if n<CV_APPLY_TWICE:
        hw = h - w*identity(n,dtype=dtype,format="csr")
        A = hw@hw + identity(n,dtype=dtype,format="csr")*delta*delta
    else:
        def square(x):
            y = h@x - w*x
            return h@y - w*y + delta*delta*x
        A = slg.LinearOperator((n,n),matvec=square,dtype=dtype)
    x,info = slg.cg(A,b,rtol=rtol) # solve the equation
    y = (h@x - w*x)/delta # the same at -delta, with -x
    o1 = np.dot(np.conjugate(wf0),si@(1j*x + y)) # +delta
    o2 = np.dot(np.conjugate(wf0),si@(1j*(-x) + y)) # -delta
    return o1,o2


def solve_cv(h0,wf0,si,sj,w,delta=0.0,rtol=1e-6):
    """Solve the dynamical correlator using conjugate gradient method"""
    ## This function may need some benchmarking
    from scipy.sparse import identity
    iden = identity(h0.shape[0],dtype=np.complex128) # matrix to use
    b = -delta*sj@wf0 # create the b vector
    A = (h0 - w*iden)@(h0-w*iden) + iden*delta*delta # define A matrix
    x,info = slg.cg(A,b,rtol=rtol) # solve the equation
    x = 1j*x + (h0 - w*iden)@x/delta # full correction vector
    x = si@x # apply second operator
    o = np.dot(np.conjugate(wf0),x) # compute the braket
    return o





