from __future__ import print_function
from . import operatornames
import warnings
import functools
import numpy as np
from .multioperatortk.staticoperator import symbolic
from . import multioperator
from .edtk import timedependent as tded



# The exact substring both bond_hamiltonians() implementations raise on a
# term spanning 3+ sites (pyitensor/tebd.py's NotImplementedError,
# mpscpp3/tebd.h's ITError -- surfaced to Python as a RuntimeError since
# ITError derives from std::runtime_error and pybind11 translates that
# automatically). tevol_method="AUTO" matches on this specific text so it
# only swallows the "not nearest-neighbor" condition it exists to handle,
# not an unrelated bug that happens to also raise NotImplementedError/
# RuntimeError from somewhere inside the TEBD call.
_TEBD_NN_ERROR_MARKER = "nearest-neighbor"


TEVOL_METHODS = ("TDVP","TDVP_GSE","TDVP_CBE","TEBD","AUTO","MPO")


def check_tevol_method(self):
    """Reject an unrecognized self.tevol_method instead of silently
    running a different integrator.

    Every dispatch below tests `itensor_version in (3,"python") and
    tevol_method=="<literal>"` and ends in a bare `else` that runs the
    legacy MPO-Taylor path. That else-branch is doing two jobs at once:
    it is the documented, intended fallback for a backend that cannot
    honor the request (itensor_version=2 has no TDVP/ module at all, see
    docs/user_guide.md), and it was also catching every misspelling. So
    tevol_method="tdvp" (wrong case), "TVDP", "TEBD " or any typo ran
    MPO-Taylor without a word: measured against ED on a 6-site chain,
    5.9e-5 error for the TDVP that was asked for versus 3.5e-2 for what
    was actually run, bit-identical to an explicit "MPO".

    Only the name is checked here. A recognized method that this backend
    cannot run still falls back exactly as documented -- that case is a
    property of the backend, the typo is a property of the caller."""
    if self.tevol_method not in TEVOL_METHODS:
        raise ValueError(
            "Unrecognized tevol_method "+repr(self.tevol_method)+"; expected "
            +", ".join(repr(m) for m in TEVOL_METHODS)
            +". (An unrecognized method used to run the legacy MPO-Taylor "
            "integrator silently.)")
    # "TDVP_CBE" exists on itensor_version="python", 3 and julia_live
    # (mpsjulialive/cbe.jl) only. Every dispatch below ends in the
    # MPO-Taylor else-branch, which v2 would reach with this name, so the
    # request is refused here, ahead of every branch, rather than answered
    # by a different integrator.
    from .groundstate import TDVP_CBE_BACKENDS
    if self.tevol_method=="TDVP_CBE" and self.itensor_version not in TDVP_CBE_BACKENDS:
        raise NotImplementedError(
            "tevol_method='TDVP_CBE' (one-site TDVP with controlled bond "
            "expansion) is implemented on itensor_version=\"python\", 3 and "
            "\"julia_live\" only, and this chain uses itensor_version=%r. "
            "Switch the chain with setup_python() or setup_cpp(version=3), "
            "or use "
            "tevol_method=\"TDVP\" or \"TDVP_GSE\"."
            %(self.itensor_version,))
    if self.tevol_method=="TDVP_CBE":
        from .groundstate import require_cbe_session
        require_cbe_session(self,"tevol_method='TDVP_CBE'")
        if self.itensor_version==3 and self.conserved_sector:
            # cbe.h has dense indices only; the session takes this step too
            warnings.warn("tevol_method=\"TDVP_CBE\" of itensor_version=3 "
                "has no version with quantum numbers: two-site TDVP evolves "
                "the state in the sector %s (tevol_method=\"TDVP\")"
                %(dict(self.conserved_sector),),RuntimeWarning,stacklevel=3)


def without_cbe_in_a_sector(evolve):
    """evolve(self,...) with "TDVP" in place of "TDVP_CBE", and a warning, in
    a conserved sector of itensor_version=3, whose bond expansion has no
    quantum numbers"""
    @functools.wraps(evolve)
    def out(self,*args,**kwargs):
        if not (getattr(self,"itensor_version",None)==3 # not an ED object
                and self.conserved_sector
                and self.tevol_method=="TDVP_CBE"):
            return evolve(self,*args,**kwargs)
        from .taskdmrg import _caller_stacklevel
        warnings.warn("tevol_method='TDVP_CBE' has no steps in a conserved "
                "sector on itensor_version=3, so the evolution takes "
                "tevol_method='TDVP'",RuntimeWarning,
                stacklevel=_caller_stacklevel())
        self.tevol_method = "TDVP"
        try: return evolve(self,*args,**kwargs)
        finally: self.tevol_method = "TDVP_CBE"
    return out


def _is_tebd_nn_error(exc):
    """True if `exc` is TEBD's own rejection of a non-nearest-neighbor
    Hamiltonian, as opposed to some other failure raised while attempting
    it."""
    return _TEBD_NN_ERROR_MARKER in str(exc)


def _tebd_or_tdvp(self,tebd_call,tdvp_call):
    """Backs tevol_method="AUTO" and "TEBD": `tebd_call` (cheaper, no per-step
    Krylov/Lanczos, see tevol_method's docstring in manybodychain.py), and
    `tdvp_call` if the Hamiltonian turns out not to be strictly
    nearest-neighbor. Both backends already do this
    check once, up front, before touching the wavefunction (see
    bond_hamiltonians() in pyitensor/tebd.py / mpscpp3/tebd.h), so retrying
    with TDVP here costs at most one discarded MPO build, not a discarded
    partial time evolution. The TEBD of itensor_version=3 has no gates on
    quantum-number indices, so a conserved sector goes to TDVP there.
    "AUTO" switches silently and "TEBD", asked for by name, with a warning."""
    if self.itensor_version==3 and self.conserved_sector:
        _warn_tebd_switch(self,"in a conserved sector on itensor_version=3")
        return tdvp_call()
    try:
        return tebd_call()
    except (NotImplementedError,RuntimeError) as exc:
        if not _is_tebd_nn_error(exc): raise
        _warn_tebd_switch(self,"with a coupling beyond first neighbors")
        return tdvp_call()


def _warn_tebd_switch(self,reason):
    if self.tevol_method!="TEBD": return
    import warnings
    warnings.warn("tevol_method='TEBD' has no gates %s, so the evolution "
            "takes tevol_method='TDVP'" % reason,RuntimeWarning,stacklevel=6)


def _solver(self,mode,wf=None):
    """The mode that answers a time evolution: ED too on a chain pinned to
    it, and where mode.py sends DMRG to ED (two sites on v3, no compiled
    extension), whose ground state is not an MPS. An MPS given as wf is
    evolved as one on a pinned chain; on two sites of v3 it is refused by
    ED, since the two-site TDVP of v3 aborts the process there. An ED object, which edtk/dynamics.py passes, has no
    choice to make."""
    from .entropy import _is_ed_state
    if getattr(self,"mode",None)=="ED" and not (wf is None
            or _is_ed_state(wf) or isinstance(wf,np.ndarray)): return mode
    return self.get_mode(mode=mode) if hasattr(self,"get_mode") else mode


def _real_step(dt):
    """dt, refused when it is complex: the bra and the ket evolve by the same
    real time in these functions, and each backend made something else of a
    complex one"""
    if np.iscomplexobj(dt) and np.imag(dt)!=0.:
        raise ValueError("the time step dt must be real, got %r. For "
                "imaginary time use evolve_imaginary_time(), and "
                "submode='TDZ' for a correlator along a complex contour"
                % (dt,))
    return np.real(dt)


def evolution_DC(self,mode="DMRG",name="XX",i=0,j=0,T=0.,nt=1000,dt=1e-2,
        _check=True,**kwargs):
    """(ts, C): C(t) = <GS|A e^{i(H-E0)t} B|GS> for name=(A,B), or a string
    name with its sites i and j. In a conserved sector the pair may change the
    charge, as in evolution_ABA. nt and dt are forwarded to both modes, as in
    evolve_and_measure. Except on v2 the state B|GS> at the last time is
    checked as there, with the same warnings (_check_evolution).

    T>0 gives <A e^{iHt} B e^{-iHt}> in the thermal state of the chain
    (thermalmps.evolution_DC), what metts_dynamical_correlator() samples with
    the opposite sign of t. For a non-Hermitian H the bras are then the left
    states, and at T=0 the conjugate of |GS>, so the two do not join."""
    mode = _solver(self,mode)
    kwargs = dict(kwargs,nt=nt,dt=_real_step(dt))
    name = operatornames.str2MO(self,name,i=i,j=j)
    if T!=0.:
        from . import thermalmps
        return thermalmps.evolution_DC(self,name,T,mode=mode,**kwargs)
    from . import sectorpair
    # submode="TD" calls this with the ED object too, after
    # get_dynamical_correlator() took the chain out of the sector
    if hasattr(self,"sites") and sectorpair.changes_charge(self,name):
        self = sectorpair.without_sector(self,mode)
    if mode=="DMRG":
        # asks for the first and the last state of the run. They do not stay
        # on the chain, since those of v3 cannot be copied
        self._quench_ends = ()
        try: out = evolution_dmrg_DC(self,name=name,**kwargs)
        finally: ends,self._quench_ends = self._quench_ends,None
        if ends and _check:
            _check_evolution(self,symbolic(self.hamiltonian),ends[0],ends[1],
                             kwargs["nt"],kwargs["dt"],"evolution_DC")
        return out
    if mode=="ED": 
        kwargs.pop("restart",None) # evolution_dmrg_DC, no effect there either
        unknown = sorted(set(kwargs)-{"nt","dt","wf0","e0"})
        if unknown: raise TypeError("evolution_DC() got unexpected keyword "
                "argument(s) "+", ".join(unknown))
        edobj = self.get_ED_obj() # get the ED object
        if kwargs.get("wf0") is None and kwargs.get("e0") is None:
            # of a state set with set_gs(), its own energy, as on DMRG
            v = np.asarray(edobj.get_gs_array()).reshape(-1)
            e0 = np.vdot(v,edobj.MO2matrix(self.hamiltonian)@v)/np.vdot(v,v)
            kwargs["e0"] = e0.real if self.is_hermitian(self.hamiltonian) else e0
        return tded.evolution_DC(edobj,h=self.hamiltonian,name=name,**kwargs)



@without_cbe_in_a_sector
def evolution_dmrg_DC(self,name="XX",nt=10000,dt=0.1,restart=True,**kwargs):
    """
    Real-time quench dynamical correlator via the in-process pybind11
    extension.

    **Measure before evolving.** Every backend's evolution loop
    (Chain::quench*/evolve_and_measure* in mpscpp2/mpscpp3, the same
    methods in pyitensor/chain.py, mpsjulialive/{tdvp,tebd}.jl, and
    edtk/timedependent.py) records its observable at the *top* of the
    step loop, so `correlator[k]` is the value at `t = k*dt` and lines up
    with the `ts = [0, dt, ..., (nt-1)*dt]` grid returned just below.

    This used to be the other way round -- evolve first, measure after --
    which made `correlator[k]` the value at `(k+1)*dt` while still
    labelling it `k*dt`. That was not cosmetic. It put a spurious
    `exp(i*omega*dt)` phase on the Fourier transform, and, worse, it
    dropped `C(0)` -- the single largest sample -- from the Riemann sum in
    `_fourier_transform_correlator` entirely, leaving an O(dt*C(0)) error
    in every submode="TD" spectrum that did *not* vanish as `nt` grew at
    fixed total time. Confirmed directly on an L=10 Heisenberg chain:
    `correlator[0]` came back as 0.2409/0.2477/0.2494 for dt=0.2/0.1/0.05
    against an exact C(0)=<A B>=0.25 (the imaginary part halving exactly
    with dt), and the resulting spectral weight moved 75% across
    dt=0.1/0.05/0.025 (-0.105/-0.159/-0.184) for a C(t) that is itself
    dt-independent to 5e-5. With the measurement moved to the top of the
    loop the same sweep gives -0.2047/-0.2061/-0.2065, i.e. converging
    rather than drifting, and `correlator[0]` reproduces C(0) to 1e-13 on
    all of itensor_version 2, 3, "python" and mode="ED".

    Because the ED path uses the identical convention, every
    DMRG-vs-ED cross-check in tests/ and examples/ compares like with
    like; the fix changes both sides together.

    Defaults to TDVP (mpscpp3/chain_session.h's Chain::quench_tdvp(), see
    TDVP/ and self.tevol_method) for itensor_version=3 or "python" (the
    pure-Python backend has its own TDVP, see pyitensor/tdvp.py); falls
    back to the legacy MPO-Taylor Chain::quench() otherwise
    (itensor_version=2, or self.tevol_method="MPO" explicitly).
    self.tevol_method="TDVP_GSE" instead runs one-site TDVP with Krylov
    global subspace expansion (Chain::quench_tdvp_gse(), arXiv:2005.06104)
    for the first self.tdvp_gse_sweeps steps -- same itensor_version
    support as "TDVP" (3 or "python" only). A v2-API port
    (mpscpp2/TDVP/) was attempted and briefly landed here but was removed:
    it was numerically correct (verified against ED and against v3/
    "python") but had a severe, unresolved performance regression at
    n>~10 sites (the dynamical-correlator step didn't finish in 25
    minutes at n=12, versus under a second for the same computation on
    v3/"python") that couldn't be root-caused in the time available.

    self.tevol_method="TDVP_CBE" runs one-site TDVP with controlled bond
    expansion before every local step (pyitensor/cbe.py, Li, Gleis, von
    Delft, arXiv:2208.10972), so the bond keeps growing up to maxm at every
    step; itensor_version="python" and 3 (mpscpp3/cbe.h) only, every
    other backend raises (check_tevol_method). Both take Arnoldi local
    steps for a non-Hermitian H and Lanczos ones otherwise.

    self.tevol_method="TEBD" instead runs 2nd-order-Trotter TEBD (gates
    built once from the bare nearest-neighbor bond Hamiltonians, reused
    unchanged every step, no per-step Krylov/Lanczos at all) --
    itensor_version=3 or "python" only (itensor_version="python" via
    pyitensor/tebd.py's TEBDEvolver, itensor_version=3 via
    mpscpp3/tebd.h's bond_hamiltonians()/build_tebd_gates()/tebd_step(),
    a C++ port onto ITensor's own BondGate primitive), and only for a
    strictly nearest-neighbor self.hamiltonian (both sessions raise --
    NotImplementedError in Python, ITError in C++ -- for any term
    spanning 3+ distinct sites). There, and in a conserved sector on
    itensor_version=3, _tebd_or_tdvp() above takes "TDVP": with a warning
    for "TEBD", silently for self.tevol_method="AUTO", which asks for it.

    fit_td is hardcoded False in the MPO fallback, not read from
    self.fit_td: the removed file-based backend wrote it to tasks.in under
    the key "tevol_fit", but time_evolution.h actually read
    "tevol_fit_td" (a pre-existing, unrelated key-name mismatch) -- so the
    fitApplyMPO branch there was unreachable regardless of self.fit_td,
    and False reproduces that actual behavior rather than the
    intended-but-never-taken one.

    "restart" has no effect: quench()'s C++ implementation always starts
    from get_gs() regardless of its value.
    """
    check_tevol_method(self) # reject a typo instead of running MPO-Taylor
    # The sessions start from their own Hermitian ground state, shift by a
    # real energy and restore the norm at each step
    if not self.is_hermitian(self.hamiltonian):
        return _evolution_dmrg_DC_nh(self,name,nt,dt,**kwargs)
    if self.itensor_version=="julia_live":
        from .mpsjulialive import timedependent as tdjl
        return tdjl.evolution_dmrg_DC(self,name=name,nt=nt,dt=dt,**kwargs)
    name = operatornames.str2MO(self,name,
            require_symbolic_for="submode='TD'",**kwargs)
    name[0] = name[0].get_dagger()
    A,B = name[0],name[1]
    h_terms = symbolic(self.hamiltonian).to_terms()
    from .groundstate import send_hamiltonian
    send_hamiltonian(self) # quench*/evolve_and_measure* start from the
    # session's own get_gs(), which aborts the process if set_hamiltonian
    # was never called -- reachable from a freshly built chain, see
    # groundstate.send_hamiltonian's docstring.
    if _starts_from_zero(self,(A,B)):
        return dt*np.arange(int(nt)),np.zeros(int(nt),dtype=np.complex128)
    self._session.set_sweep_params(self.maxm,self.nsweeps,self.cutoff,self.noise)
    self._session.set_verbose(self.verbose)
    self._session.set_mpomaxm(max(self.maxm,self.mpomaxm))
    correlator = _quench_expanding(self,A,B,int(nt),dt)
    if correlator is not None:
        return dt*np.arange(int(nt)),np.conjugate(correlator)
    # quench_tdvp and quench_tdvp_cbe expand their start A|GS> before
    # each of the first two steps when a term of H skips a site and a
    # bond of the start is below full (the rule of _skips_a_site); v3
    # counts an expansion its certificate refused, "python" warns itself
    from .pyitensor.gse import warn_session_rejections
    if self.itensor_version in (3,"python") and self.tevol_method=="TDVP":
        correlator,_wf = self._session.quench_tdvp(
                h_terms,A.to_terms(),B.to_terms(),
                int(nt),dt)
        warn_session_rejections(self._session,"TDVP")
    elif self.itensor_version in (3,"python") and \
            self.tevol_method in ("AUTO","TEBD"):
        correlator,_wf = _tebd_or_tdvp(self,
                lambda: self._session.quench_tebd(
                    h_terms,A.to_terms(),B.to_terms(),
                    int(nt),dt),
                lambda: self._session.quench_tdvp(
                    h_terms,A.to_terms(),B.to_terms(),
                    int(nt),dt))
        warn_session_rejections(self._session,"TDVP")
    elif self.itensor_version in (3,"python") and self.tevol_method=="TDVP_CBE":
        correlator,_wf = self._session.quench_tdvp_cbe(
                h_terms,A.to_terms(),B.to_terms(),
                int(nt),dt)
        warn_session_rejections(self._session,"TDVP_CBE")
    elif self.itensor_version in (3,"python") and self.tevol_method=="TDVP_GSE":
        correlator,_wf = self._session.quench_tdvp_gse(
                h_terms,A.to_terms(),B.to_terms(),
                int(nt),dt,self.tdvp_gse_sweeps,self.tdvp_gse_krylov_order,
                self.tdvp_gse_cutoff)
        # v3 counts the expansions its certificate refused; "python" warns
        # inside the expansion (pyitensor/gse.py)
        warn_session_rejections(self._session,"TDVP_GSE")
    else:
        correlator,_wf = self._session.quench(
                h_terms,A.to_terms(),B.to_terms(),
                int(nt),dt,False)
        if self.is_hermitian(self.hamiltonian):
            _check_taylor_drift(self,
                    int(nt)*_taylor_step_drift(self,_wf,dt),dt)
    if (self.itensor_version in (3,"python")
            and getattr(self,"_quench_ends",None) is not None):
        self._quench_ends = (self._session.apply_operator(A.to_terms(),
                self.get_gs().cpp_handle),_wf)
    cs = np.array(correlator)
    ts = np.array([dt*ii for ii in range(nt)])
    return ts,cs.real-1j*cs.imag



def _evolution_dmrg_DC_nh(self,name,nt,dt,**kwargs):
    """evolution_dmrg_DC for a non-Hermitian H,

        <GS|A e^{i(H-E0)t} B|GS>,

    with the conjugate of the right ground state as the bra and the complex
    E0, the series of mode="ED" and of the non-Hermitian resolvents
    (nonhermitian/dynamics.py). The levels have complex energies, so the
    series can grow, and the norm of the state is kept."""
    if self.itensor_version not in (3,"python","julia_live"):
        raise NotImplementedError("evolution_DC: a non-Hermitian Hamiltonian "
            "needs itensor_version=3, \"python\" or \"julia_live\", or "
            "mode=\"ED\"")
    from .biorthogonalevolution import mps_stepper
    A,B = operatornames.str2MO(self,name,
            require_symbolic_for="submode='TD'",**kwargs)
    gs = self.get_gs()
    gs = gs*(1./gs.norm())
    H = symbolic(self.hamiltonian)
    return nh_series(self,A.get_dagger()*gs,H - complex(gs.aMb(H,gs)),B*gs,
                     nt,dt)



def nh_series(self,bra,H,ket,nt,dt):
    """(ts, <bra|e^{iHt}|ket>) on DMRG for a non-Hermitian H"""
    from .biorthogonalevolution import mps_stepper
    nt = int(nt)
    out = np.zeros(nt,dtype=np.complex128)
    log = 0.0
    if bra.norm()>0. and ket.norm()>0.:
        h = -1*H
        step = mps_stepper(self,self.toMPO(h),h,dt,ket,[bra],
                route="evolution_DC")
        for k in range(nt):
            n = ket.norm() # of unit norm, the factor in log
            log += np.log(n)
            ket = ket*(1./n)
            out[k] = np.exp(log)*bra.dot(ket)
            if k+1<nt: ket = step(ket)
    return dt*np.arange(nt),out



def evolve_and_measure(self,mode="DMRG",nt=1000,dt=1e-2,h=None,T=0.,**kwargs):
    """Evolve and measure <psi(t)|operator|psi(t)>, psi(t) = e^{-iht}|wf>,
    with h the chain's Hamiltonian unless given. For a non-Hermitian h the
    state keeps the norm of wf (not on itensor_version=2).

    h may be a function h(t) that returns the Hamiltonian at the time t, for
    a drive or a ramp. Every step then takes h in the middle of the step, on
    DMRG (_evolve_driven); mode="ED" converges its steps.

    T>0 starts from the thermal state of the chain's Hamiltonian instead of
    wf (its ground state by default) and returns Tr[rho(0) O(t)]. The quench
    is then h=, since a chain in the thermal state of its own Hamiltonian
    does not evolve, for a Hermitian one (thermalmps.evolve_and_measure). A
    non-Hermitian H moves it, since e^{-iHt} rho e^{iH^dagger t} is not rho.
    For a non-Hermitian h
    the trace of the density matrix is kept at its first value.

    nt, dt and h are named here and forwarded to both modes, so one call
    gives the same time grid and the same Hamiltonian on DMRG and on ED:
    the ED route used to default to nt=100 against DMRG's 1000, and to
    raise "got multiple values for argument 'h'" on an h= that DMRG
    honours (2026-09-24c audit, finding 16).

    operator may be a list of operators, for a profile along the chain: they
    are all measured along one evolution, and the values have the shape
    (nt, number of operators), as in evolve_imaginary_time_and_measure().

    info=True also returns, last, the certificate of the evolution on DMRG:
    estimates of how far the state at the last time is from the exact one
    because of dt ("step_error") and of maxm ("truncation_error"), and
    "converged". A call that is not converged warns (_check_evolution).

    On DMRG the chain setting tevol_method picks the integrator ("TDVP",
    the default, "TDVP_GSE", "TDVP_CBE", "TEBD", "AUTO" or "MPO", see
    evolve_and_measure_dmrg), and these settings tune two of them:
    tdvp_gse_sweeps: "TDVP_GSE" expands the bond basis by a global
        subspace expansion before each of its first tdvp_gse_sweeps steps
        (default 3), and runs plain one-site TDVP after, with another
        expansion when a bond has no state of small weight left.
    tdvp_gse_krylov_order: the dimension of the Krylov space
        {psi, H psi, ...} of each expansion (default 3).
    tdvp_gse_cutoff: the truncation cutoff of the Krylov vectors and of
        the expanded basis (default 1e-8).
    cbe_delta: "TDVP_CBE" expands each bond to (1+cbe_delta)*maxm states
        before a local step and trims it back to maxm (default 0.1)."""
    dt = _real_step(dt)
    if T!=0.:
        if kwargs.pop("wf",None) is not None:
            raise ValueError("evolve_and_measure: wf= and T>0 exclude each "
                    "other")
        from . import thermalmps
        if h is None: h = self.hamiltonian
        if T>0. and hasattr(self,"_thermal_chain"): # a Spinon_Chain
            self = self._thermal_chain(T)
        return thermalmps.evolve_and_measure(self,T=T,nt=nt,dt=dt,h=h,
                mode=self.get_mode(mode=mode),**kwargs)
    mode = _solver(self,mode,kwargs.get("wf"))
    if mode=="DMRG": return evolve_and_measure_dmrg(self,nt=nt,dt=dt,h=h,**kwargs)
    elif mode=="ED": 
        edobj = self.get_ED_obj() # get the ED object
        if h is None: h = self.hamiltonian
        info = kwargs.pop("info",False)
        out = tded.evolve_and_measure(edobj,h,nt=nt,dt=dt,**kwargs)
        return out + (dict(EXACT_EVOLUTION),) if info else out



# The change of <psi|psi> above which an evolution by Taylor steps warns. A
# step 1 - ix - x^2/2 with x = E dt changes <psi|psi> by x^4/4 and the phase
# by x^3/6, so at this drift the phase is off by 2/(3x) times as much, about
# 1e-2 at x = 0.1. It is the bound of the biorthogonal evolution too.
TAYLOR_DRIFT = 1e-3


def _check_taylor_drift(self,drift,dt,stacklevel=4):
    """Warn when <psi|psi>, which a Hermitian H conserves, moves by more
    than TAYLOR_DRIFT under the MPO-Taylor steps"""
    if abs(drift) <= TAYLOR_DRIFT: return
    import warnings
    other = "" if self.itensor_version==2 else ", tevol_method='TDVP'"
    warnings.warn("tevol_method='MPO': <psi|psi>, which the evolution "
            "conserves, changes by %.1e of its value over the run (warned "
            "above %.0e), so the result is off by about that much; use a "
            "smaller dt (now %.3g)%s, or raise maxm (now %s)"
            %(drift,TAYLOR_DRIFT,dt,other,self.maxm),
            RuntimeWarning,stacklevel=stacklevel)


def _taylor_step_drift(self,psi,dt):
    """The relative change of <psi|psi> in one more Taylor step from psi.
    The loop of the correlator rescales its state after every step, so
    its final state does not show the drift."""
    s = self._session
    n0 = _mps_norm(s,psi)
    if not n0 > 0.0: return 0.0
    gs,h = s.gs_wavefunction(),symbolic(self.hamiltonian) # of the quench
    e0 = (s.overlap_aMb(gs,h.to_terms(),gs)/s.overlap(gs,gs)).real
    out = s.evolve_taylor_step(s.build_operator((h-e0).to_terms()),psi,dt)
    return (_mps_norm(s,out)/n0)**2 - 1.0


START_GSE_STEPS = 2 # leading steps preceded by an expansion, as METTS does
START_GSE_CUTOFF = 1e-8 # its cutoff, the tdvp_gse_cutoff default


def _skips_a_site(h):
    """Whether a term of h acts on sites further apart than two
    neighbours: the predicate of the METTS expansion
    (vevtk/mettsvev.expansion_order), read off h rather than off the
    chain's own Hamiltonian, since evolve_and_measure takes h=.

    The same start rule holds wherever a two-site update starts from a
    state it builds itself (2026-12-18b audit): the quench of
    submode="TD" (the sessions' quench_tdvp and quench_tdvp_cbe), the
    "python" loop of evolve_and_measure_tdvp_cbe after its strip, TDZ
    (tdz.py), and the resolvent and linear-solve sweeps of
    CVM_explicit, CVMimag, get_gr and applyinverse. b = Cdag_0|GS> on an
    interleaved Hubbard chain is an eigenstate of n_0, every term that
    changes n_0 skips a site, and no two-site sweep or step ever opens
    its first bond: <n_0> stayed 1."""
    import types
    from .vevtk.mettsvev import expansion_order
    return expansion_order(types.SimpleNamespace(hamiltonian=h)) > 0


def terms_skip_a_site(terms):
    """_skips_a_site on a list of terms, as MultiOperator.to_terms() gives
    them and a session receives them: the same predicate,
    mettsvev.expansion_order. The sessions' own loops read it
    (pyitensor/chain.py's _start_takes_expansion, and its port
    Chain::terms_skip_a_site in mpscpp3/chain_session.h)."""
    import types
    return _skips_a_site(types.SimpleNamespace(to_terms=lambda: terms))


def bonds_below_full(site_dims,link_dims,cap):
    """Whether some bond is below its full dimension, min(cap, product of
    the local dimensions on either side). link_dims[b-1] is the bond
    between sites b and b+1."""
    for b in range(1,len(site_dims)):
        full = cap
        for side in (site_dims[:b],site_dims[b:]):
            prod = 1
            for d in side:
                prod *= d
                if prod >= full: break
            full = min(full,prod)
        if int(link_dims[b-1]) < full: return True
    return False


def _below_full_bonds(self,wf):
    """Whether some bond of the MPS wf is below its full dimension,
    min(maxm, product of the local dimensions on either side). Bonds
    padded to a fixed width on "python" (backend.set_pad_bonds) do not show
    their rank, and count as below full."""
    if self.itensor_version=="python":
        from .pyitensor import backend
        if backend.pad_bonds(): return True
    arrays = self._session.mps_site_arrays(wf)
    return bonds_below_full([int(np.shape(a)[1]) for a in arrays],
                            _link_dims(self,arrays),self.maxm)


# dt times the largest coefficient of h between two looks at the closed
# bonds: an expansion opens two applications of h, and the third one has an
# amplitude of about 0.2**3/6 by then
START_REACH_PHASE = 0.2
# time times the largest coefficient of h up to which a start is expanded
# while its bonds have room. The process of n hoppings has the amplitude
# (ht)^n/n!, so at shorter times the truncation still drops the processes
# that carry two or three particles over a bond
START_OPEN_PHASE = 1.0
# a bond with fewer states than this counts as closed later on. Each number
# of up and of down electrons that crossed a bond of an interleaved chain
# is a channel that only an expansion opens; 16 is up to three of each
START_OPEN_STATES = 16


# relative weight from which a Schmidt state counts as one of the bond, where
# the cutoff of the chain is below it: rounding is at 1e-30
START_RANK_WEIGHT = 1e-24

# dt times the largest coefficient of h between two looks at the bonds of an
# evolution by one-site steps, which open none
GROW_PHASE = 0.5

def _link_dims(self,arrays):
    """The states of every bond of the site arrays. At a cutoff of zero the
    splits fill the bonds with states of zero weight, which do not count"""
    if self.cutoff < START_RANK_WEIGHT: return _schmidt_ranks(arrays)
    return [int(np.shape(a)[2]) for a in arrays[:-1]]


def _schmidt_ranks(arrays,weight=START_RANK_WEIGHT):
    """The number of Schmidt states of every bond with a relative weight above
    `weight`, from the site arrays (left link, site, right link)"""
    return [max(1,int(np.sum(w > weight))) for w in _schmidt_weights(arrays)]


def _schmidt_weights(arrays):
    """The Schmidt weights of every bond, largest first and with sum one,
    from the site arrays (left link, site, right link)"""
    arrays = [np.asarray(a) for a in arrays]
    R,rest = np.eye(arrays[-1].shape[2]),[]
    for a in arrays[:0:-1]: # right-canonical but for the first site
        x = np.tensordot(a,R,1)
        q,r = np.linalg.qr(x.reshape(x.shape[0],-1).T)
        rest.append(q.T.reshape((-1,)+x.shape[1:]))
        R = r.T
    C,out = np.tensordot(arrays[0],R,1),[]
    for b in rest[::-1]:
        s,vh = np.linalg.svd(C.reshape(-1,C.shape[2]),full_matrices=False)[1:]
        out.append(s**2/np.sum(s**2))
        C = np.tensordot(s[:,None]*vh,b,1)
    return out


def _is_thin(self,wf):
    """Whether no bond of the session state wf has START_OPEN_STATES states
    with a weight above the cutoff of an expansion. One particle on an empty
    chain stays so at every time"""
    arrays = self._session.mps_site_arrays(wf)
    return max(_schmidt_ranks(arrays,START_GSE_CUTOFF)) < \
            min(START_OPEN_STATES,self.maxm)


def _wants_room(self,wf):
    """Whether a bond of the session state wf is used up: below its full
    dimension, with every state above the cutoff of an expansion. One-site
    steps cannot give it more states"""
    arrays = [np.asarray(a) for a in self._session.mps_site_arrays(wf)]
    dims = [a.shape[1] for a in arrays]
    for b,w in enumerate(_schmidt_weights(arrays),1):
        links = [d.shape[2] for d in arrays[:-1]]
        links = [links[k] if k==b-1 else self.maxm for k in range(len(links))]
        if w[-1] > self.tdvp_gse_cutoff and len(w) >= links[b-1] and \
                bonds_below_full(dims,links,self.maxm): return True
    return False


def _takes_start_expansion(self,h):
    """Whether the integrator of self.tevol_method sees a term of h from a
    closed bond only through an expansion: two-site and CBE steps when the
    term skips a site, and the one-site steps of TDVP_GSE, which never open
    a bond, for every term"""
    if self.tevol_method in ("TDVP","AUTO","TDVP_CBE"): return _skips_a_site(h)
    return self.tevol_method=="TDVP_GSE" and self.tdvp_gse_sweeps > 0


class StartExpansion(object):
    """When an evolution by two-site steps under h takes a global subspace
    expansion, for a start that the gate let in (_skips_a_site(h) and
    _below_full_bonds): before each of the first START_GSE_STEPS steps, then
    later while a bond that a skipping term crosses is closed, with fewer
    than START_OPEN_STATES states where it can hold more, and, for a start
    with a closed bond, up to START_OPEN_PHASE of evolution while a bond is
    below full. One expansion
    reaches two applications of h, and no two-site update carries one more
    particle over a bond than the channels of the state allow, so without
    the later ones the evolution stops where the first two expansions end.
    The bonds are looked at every START_REACH_PHASE of evolution; dt=None
    looks before every step (the logarithmic grid of the imaginary time),
    and stride() then takes the time of the step. An h given as an MPO has
    no terms to read: every bond counts as crossed, and there is no unit
    for START_OPEN_PHASE. The one-site steps of TDVP_GSE open no bond at
    all, so there every bond that a term crosses counts."""
    def __init__(self,chain,h,dt,route,hint=""):
        self.chain,self.route,self.hint = chain,route,hint
        self.failed = False
        self.next = 0 # the step of the next look at the bonds, see due()
        self.low = False # whether the start has a closed bond
        self.bonds,unit = set(),0.0 # bond b is between sites b and b+1
        try: terms = h.to_terms()
        except AttributeError: terms,self.bonds = [],set(range(1,chain.ns))
        for c,factors in terms:
            sites = [i for name,i in factors if name!="Id"]
            if not sites: continue
            unit = max(unit,abs(c))
            if max(sites) - min(sites) > (chain.tevol_method!="TDVP_GSE"):
                self.bonds.update(range(min(sites),max(sites)))
        self.unit,self.dt = unit,dt
        phase = 0.0 if dt is None else abs(dt)*unit
        self.every = max(1,int(START_REACH_PHASE/phase)) if phase > 0 else 1
        self.grow = max(1,int(GROW_PHASE/phase)) if phase > 0 else 1

    def closed(self,wf):
        """Whether a bond that a skipping term crosses is closed. A bond
        padded to a fixed width on "python" counts as closed, since its
        dimension does not show its rank"""
        if self.chain.itensor_version=="python" and self.bonds:
            from .pyitensor import backend
            if backend.pad_bonds(): return True
        arrays = self.chain._session.mps_site_arrays(wf)
        cap = min(START_OPEN_STATES,self.chain.maxm)
        links = [d if b in self.bonds else cap
                for b,d in enumerate(_link_dims(self.chain,arrays),1)]
        return bonds_below_full([int(np.shape(a)[1]) for a in arrays],
                links,cap)

    def early(self,t):
        """Whether the time t is below START_OPEN_PHASE in units of h, for
        a start with a closed bond"""
        return self.low and 0.0 < self.unit*abs(t) < START_OPEN_PHASE

    def thin(self,k,wf):
        """Whether step k is better a one-site step after an expansion: a
        start with a closed bond whose bonds are small (_is_thin). The
        two-site update sees a term that skips a site
        only on a part of its sites, and the error of that stays when the
        bonds never fill: 1 to 4 percent for an electron on an empty chain
        at dt=0.1, and 1e-3 for the first steps alone on the thermal state of
        4 fermions at T = 0.02. The one-site steps cost little on such a
        state."""
        if k==0: self.low = self.closed(wf)
        return (not self.failed and self.low and self.dt is not None
                and _is_thin(self.chain,wf))

    def one_site_steps(self,k):
        """The number of one-site steps that one expansion before step k
        serves: one up to START_OPEN_PHASE, where a particle on an empty chain
        reaches a new site in every step"""
        early = self.unit*abs(k*self.dt) < START_OPEN_PHASE
        return 1 if early else self.every

    def stride(self,k,wf,t=None):
        """None when step k and the later ones need no expansion. Otherwise
        step k takes one, and this is the number of steps to the next look.
        t is the time at which step k starts, k*dt by default"""
        if self.failed: return None
        if k==0: self.low = self.closed(wf)
        if k < START_GSE_STEPS: return 1
        if t is None: t = k*self.dt
        if self.early(t) and _below_full_bonds(self.chain,wf):
            return self.every
        return self.every if self.closed(wf) else None

    def due(self,k,wf):
        """stride() for a loop that takes one step at a time: whether step k
        takes an expansion"""
        if self.next is None or k < self.next: return False
        n = self.stride(k,wf)
        self.next = None if n is None else k + n
        return n is not None

    def expand(self,H,wf,stacklevel=4):
        """wf after one expansion with the MPO H (both are session
        handles): the same state, with larger bonds"""
        from .vevtk.mettsvev import GSE_ORDER
        from .pyitensor.gse import warn_session_rejections
        s = self.chain._session
        # "python" names the route in its own ExpansionWarning; v3 counts
        kw = {}
        if self.chain.itensor_version=="python":
            kw["route"] = self.route
            if self.chain.cutoff < START_RANK_WEIGHT:
                # states of zero weight leave the expansion no room
                wf = wf.copy()
                wf.position(wf.length())
                wf.position(1,cutoff=START_RANK_WEIGHT)
        try:
            wf = s.global_subspace_expand(H,wf,GSE_ORDER,START_GSE_CUTOFF,
                    self.chain.maxm,**kw)
        except (RuntimeError,ValueError,NotImplementedError) as exc:
            import warnings
            self.failed = True
            warnings.warn(self.route+": a term of H skips a site and the "
                    "start could not be expanded ("+str(exc)+"), so the "
                    "evolution may stay close to the start"+self.hint,
                    RuntimeWarning,stacklevel=stacklevel)
            return wf
        warn_session_rejections(s,self.route,stacklevel=stacklevel)
        return wf


def _without_average(self,h,wf):
    """(MPO of h - <h>, <h>) on the session state wf"""
    from . import mps
    state = mps.MPS(self,cpp_handle=wf)
    norm2 = state.dot(state).real
    if not norm2>0.0: return self.toMPO(h).cpp_handle,0.0
    e = complex(self.toMPO(h).aMb(state,state))/norm2
    return self.toMPO(h - e).cpp_handle,e


def expansion_operator(self,h,wf):
    """h - <h> on the session state wf, as the MPO of an expansion: a large
    constant in h hides the new directions of h|wf> below the cutoff"""
    return _without_average(self,h,wf)[0]


def _evolve_with_start_expansion(self,h,wf,nt,dt,run,route,one_site=None):
    """run(wf,n) -> (correlator,final wf): n steps of a two-site TDVP
    evolution on the session, measuring before each step. (The CBE loops
    expand their start inside the session, since the "python" one strips
    its start at entry, which removed an expansion made here.) When a
    term of h skips a site and some bond of the start is below full,
    each of the first START_GSE_STEPS steps is preceded by a global
    subspace expansion of Krylov order GSE_ORDER, which leaves the state
    unchanged, as a METTS sample does (.claude/rules/thermal.md), and so
    are later steps while a bond that needs it is closed
    (StartExpansion). The update of TDVP sees a term only through the
    sites it updates, so on a product start a term that skips a site acts
    as a mean field and never opens the bonds it crosses: on an
    interleaved spinful Hubbard
    chain of 3 orbitals from a Neel start <O(t)> stayed frozen, 0.40 off
    expm, with no warning, while a nearest-neighbour chain was 4e-6
    off. A chain with only one-site and neighbour terms runs the plain
    loop, bit for bit. The expanded steps are run one at a time by the
    same session method, so their measurement, step and norm restoration
    are those of the plain loop. one_site(wf,n,k,least) is the loop of
    TDVP_GSE, for the steps where StartExpansion.thin asks for it."""
    nt = int(nt)
    if nt < 1 or not _skips_a_site(h) or not _below_full_bonds(self,wf):
        return run(wf,nt)
    H = expansion_operator(self,h,wf)
    start = StartExpansion(self,h,dt,route,
            hint="; use tevol_method='TDVP_GSE'")
    correlator,k = [],0
    while k < nt:
        if one_site is not None and start.thin(k,wf):
            n = min(start.one_site_steps(k),nt-k)
            c,wf = one_site(wf,n,k+self.tdvp_gse_sweeps,1)
            correlator += list(c)
            k += n
            start.next = k
            continue
        n = start.stride(k,wf) # the steps up to the next look at the bonds
        if n is None: n = nt - k # and no expansion from here on
        else: wf = start.expand(H,wf,stacklevel=6)
        n = min(n,nt-k)
        c,wf = run(wf,n)
        correlator += list(c)
        k += n
    return correlator,wf


def _evolve_expanding_inside(self,h,wf,nt,dt,run):
    """run(wf,n,k,least) -> (correlator,final wf) for TDVP_GSE, whose session
    loop expands its own start: n steps from step k of the evolution on, the
    first `least` of them with an expansion at any k. The loop expands in its
    first steps only, so an electron on an empty chain stopped after a few
    hoppings, without a warning (0.85 off a signal of 0.85 on 8 spinful
    orbitals). While a bond of the start is closed the run is cut where
    StartExpansion asks for the next expansion. Every GROW_PHASE another
    expansion comes when a bond is used up (_wants_room): the bonds of a Neel
    start stayed at 62 states from the third step on, 2e-3 off at t = 8 on 16
    spins, without a warning."""
    nt = int(nt)
    if nt < 1 or not _takes_start_expansion(self,h): return run(wf,nt,0,0)
    start = StartExpansion(self,h,dt,self.tevol_method)
    closed = start.closed(wf)
    correlator,k = [],0
    while k < nt:
        n = start.stride(k,wf) if closed else None
        if n is None:
            closed,n = False,start.grow
            least = int(k >= self.tdvp_gse_sweeps and _wants_room(self,wf))
        else: least = 1
        n = min(n,nt-k)
        c,wf = run(wf,n,k,least)
        correlator += list(c)
        k += n
    return correlator,wf


def _reader(self,ops):
    """read(handle) -> the array of <psi|O|psi> for every O of ops, on a
    session state as it is (not normalized): one sweep for the operators that
    correlator.sweep_vevs serves, and one MPO for each of the others"""
    from . import correlator
    from . import mps as mpsmod
    split = [] # the operators of the sweep, and the MPOs of the others
    def read(handle):
        wf = mpsmod.MPS(self,cpp_handle=handle)
        norm2 = wf.dot(wf).real
        out = np.zeros(len(ops),dtype=np.complex128)
        if not norm2>0.0: return out
        if not split:
            swept = [k for k,O in enumerate(ops)
                     if correlator.sweep_vevs(self,[O],wf=wf) is not None]
            split.append(swept)
            split.append({k:self.toMPO(O) for k,O in enumerate(ops)
                          if k not in swept})
        swept,mpos = split
        if swept: out[swept] = norm2*np.array(correlator.sweep_vevs(self,
                [ops[k] for k in swept],wf=wf))
        for k,O in mpos.items(): out[k] = O.aMb(wf,wf)
        return out
    return read


def _stepwise(run,read):
    """run(wf,n) -> (values,final wf), a loop of a session that measures one
    operator before each of its n steps, taken one step at a time, with
    read(wf) measured before each step instead. k is the first step, and
    what follows it goes to that step only"""
    def loop(wf,n,k=0,*first):
        values = []
        for m in range(int(n)):
            values.append(read(wf))
            wf = run(wf,1,k+m,*(first if m==0 else ()))[1]
        return values,wf
    return loop


def _python_tdvp_stepwise(self,h,dt,read):
    """_stepwise() of the two-site TDVP of "python", whose steps hand their
    environments to the next one"""
    from .pyitensor.mpsalgebra import mpo_is_hermitian
    s = self._session
    H = s.build_operator(h.to_terms())
    herm = mpo_is_hermitian(H)
    def loop(wf,n):
        values,envs,norm0 = [],{},_mps_norm(s,wf)
        for _ in range(int(n)):
            values.append(read(wf))
            wf = s.tdvp_step(H,wf,dt,hermitian=herm,env_cache=envs)
            wf = s.scale_mps(wf,norm0/_mps_norm(s,wf))
        return values,wf
    return loop


def _evolve_session(self,h,wf,nt,dt,operator,read=None,return_wf=False,
        check_norm=True):
    """(values, final wf) of nt steps of the integrator of self.tevol_method
    under h from the session state wf, with the operator measured before each
    step, or read(wf) in its place. check_norm=False leaves the check of the
    norm after Taylor steps to the caller"""
    if self.itensor_version=="julia_live": # no read, no return_wf
        from .mpsjulialive import timedependent as tdjl
        return tdjl.evolve_session(self,h,wf,nt,dt,operator)
    # two-site TDVP takes an expansion of the start when a term of h skips
    # a site, see _evolve_with_start_expansion; the CBE loops of both
    # sessions expand their own start by the same rule, since the "python"
    # one strips its start at entry, and with it the zero-weight
    # directions of an expansion made before the call (2026-12-18b audit)
    kw_h = {} # v3 takes Arnoldi local steps for a non-Hermitian h, as
    # "python" does; a proof on the terms saves it the test on the MPO
    if self.itensor_version==3 and hasattr(h,"is_hermitian") \
            and h.is_hermitian():
        kw_h = {"hermitian":1}
    def tdvp_run(start,n,k=0):
        kw = dict(kw_h)
        if self.itensor_version=="python": kw["keep_state"] = return_wf
        return self._session.evolve_and_measure_tdvp(
                h.to_terms(),operator.to_terms(),start,int(n),dt,**kw)
    def cbe_run(start,n,k=0):
        return self._session.evolve_and_measure_tdvp_cbe(
                h.to_terms(),operator.to_terms(),start,int(n),dt)
    Hop = []
    def cbe_plain_step(start,n,k=0): # one step, with no expansion of the start
        s = self._session
        if not Hop: Hop.append(s.build_operator(h.to_terms()))
        psi = s.tdvp_cbe_step(Hop[0],start,dt)
        return None,s.scale_mps(psi,_mps_norm(s,start)/_mps_norm(s,psi))
    def tebd_run(start,n,k=0):
        return self._session.evolve_and_measure_tebd(
                h.to_terms(),operator.to_terms(),start,int(n),dt)
    # the step k of the whole run comes first
    def gse_run(start,n,k=0,least=0):
        return self._session.evolve_and_measure_tdvp_gse(
                h.to_terms(),operator.to_terms(),start,int(n),dt,
                max(self.tdvp_gse_sweeps-k,least),self.tdvp_gse_krylov_order,
                self.tdvp_gse_cutoff,**kw_h)
    def taylor_run(start,n,k=0):
        return self._session.evolve_and_measure(
                h.to_terms(),operator.to_terms(),start,int(n),dt,False)
    many = read is not None
    if many:
        if self.itensor_version=="python":
            tdvp_run = _python_tdvp_stepwise(self,h,dt,read)
        else: tdvp_run = _stepwise(tdvp_run,read)
        # the loop of CBE expands its own start, over START_GSE_STEPS steps
        cbe_start = cbe_run
        def cbe_step(start,n,k):
            if k < START_GSE_STEPS: return cbe_start(start,n)
            return cbe_plain_step(start,n)
        cbe_run = _stepwise(cbe_step,read)
        tebd_run = _stepwise(tebd_run,read)
        gse_run = _stepwise(gse_run,read)
        taylor_run = _stepwise(taylor_run,read)
    if self.itensor_version in (3,"python") and self.tevol_method=="TDVP":
        correlator,_wf = _evolve_with_start_expansion(self,h,wf,
                nt,dt,tdvp_run,"TDVP",gse_run)
    elif self.itensor_version in (3,"python") and \
            self.tevol_method in ("AUTO","TEBD"):
        correlator,_wf = _tebd_or_tdvp(self,
                lambda: tebd_run(wf,nt),
                lambda: _evolve_with_start_expansion(self,h,wf,
                    nt,dt,tdvp_run,"TDVP",gse_run))
    elif self.itensor_version in (3,"python") and self.tevol_method=="TDVP_CBE":
        psi = wf
        if _takes_start_expansion(self,h) and int(nt) > 0 and \
                StartExpansion(self,h,dt,"TDVP_CBE").closed(psi):
            # step by step, since the loop of the session expands its start
            # twice in every call and no more
            if self.itensor_version=="python":
                from .pyitensor.chain import _strip_bond_padding
                psi = _strip_bond_padding(psi.copy())
            sweep = read if many else _reader(self,[operator])
            correlator,_wf = _evolve_with_start_expansion(self,h,psi,nt,dt,
                    _stepwise(cbe_plain_step,sweep if many
                              else lambda x: sweep(x)[0]),"TDVP_CBE",gse_run)
        else: correlator,_wf = cbe_run(psi,nt)
        from .pyitensor.gse import warn_session_rejections
        warn_session_rejections(self._session,"TDVP_CBE")
    elif self.itensor_version in (3,"python") and self.tevol_method=="TDVP_GSE":
        correlator,_wf = _evolve_expanding_inside(self,h,wf,nt,dt,
                gse_run)
        from .pyitensor.gse import warn_session_rejections
        warn_session_rejections(self._session,"TDVP_GSE")
    else:
        correlator,_wf = taylor_run(wf,nt)
        # nothing restores the norm in this loop, so it can be read off
        n0 = _mps_norm(self._session,wf) if check_norm else 0.0
        if n0 > 0.0 and self.is_hermitian(h):
            _check_taylor_drift(self,
                    (_mps_norm(self._session,_wf)/n0)**2-1.0,dt,5)
    return correlator,_wf


# The certificate of a real-time evolution (evolution_errors). The distance
# between one step and two half steps is 3/4 of the error of the step for an
# integrator of second order, and half of it for one of first order
STEP_FACTOR = 2.
# maxm of the step that shows what the truncation drops, over maxm
WIDE_BOND = 1.25
# The estimates above which an evolution warns. On random quenches of 8 sites
# against ED a local observable was off by about 1e-2 there. The step one is
# far above the error of the observables, since it adds the steps in phase
STEP_TOL,TRUNCATION_TOL = 0.4,0.08
# The one of the midpoint rule under an h(t). On 630 pulses, ramps, periodic
# drives and jumps of 4 sites the estimate was 2 to 27 times the largest error
# of the state during the run, and at 0.15 a local observable was off by 1e-3
# to 4e-2
DRIVE_TOL = 0.15
# The estimate of _marked_truncation above which submode="TD" warns: on 30
# chains of 8 and 10 sites against ED the curve was off by 0.7e-2 to 0.4 of its
# peak above it, and by 1e-2 or less below but in one case (2.7e-2)
SERIES_TRUNCATION_TOL = 0.02


def _distance(session,a,b):
    """|a - b| of two states of the session, normalized and at the best phase"""
    n = _mps_norm(session,a)*_mps_norm(session,b)
    if not n>0.: return 0.
    return float(np.sqrt(2.*max(0.,1.-abs(session.overlap(a,b))/n)))


def _truncation_step(self,evolve,psi,dt,one=None):
    """What the truncation to maxm takes off the session state psi in one
    step, from a step at WIDE_BOND*maxm, and 0 when no bond is full"""
    s = self._session
    if one is None: one = evolve(psi,1,dt)
    if max([np.shape(a)[2] for a in s.mps_site_arrays(one)[:-1]],
           default=1) < self.maxm: return 0.
    maxm = self.maxm
    try:
        self.maxm = int(np.ceil(WIDE_BOND*maxm))
        s.set_sweep_params(self.maxm,self.nsweeps,self.cutoff,self.noise)
        return _distance(s,one,evolve(psi,1,dt))
    finally:
        self.maxm = maxm
        s.set_sweep_params(self.maxm,self.nsweeps,self.cutoff,self.noise)


def _marked_truncation(self,states,dt):
    """The error of the states of a correlator after the time that the damping
    leaves, from the truncation of the step taken at their mark"""
    one = multioperator.identity()
    def evolve(psi,n,d):
        return _evolve_session(self,self.hamiltonian,psi,n,d,one)[1]
    import warnings
    with warnings.catch_warnings(): # those of the run were given already
        warnings.simplefilter("ignore")
        return max([np.sqrt(st.mark)*_truncation_step(self,evolve,st.seen,
                        st.sign*dt) for st in states if st.seen is not None],
                   default=0.)


def _warn_series_truncation(self):
    """Warn when _marked_truncation is above SERIES_TRUNCATION_TOL"""
    cut = self._series_truncation
    if not cut > SERIES_TRUNCATION_TOL: return
    import warnings
    from .taskdmrg import _caller_stacklevel
    warnings.warn("submode='TD': the bond dimension maxm=%s cuts the evolved "
            "states, by about %.1g before the broadening delta damps them, "
            "and the curve can be off by as much of its peak. Raise maxm, or "
            "take a larger delta"%(self.maxm,cut),RuntimeWarning,
            stacklevel=_caller_stacklevel())


# Where the certificate looks at h(t) inside a step, as parts of dt from the
# middle, which is the third one, and the weights (Gauss-Legendre)
DRIVE_NODES,DRIVE_WEIGHTS = [x/2. for x in np.polynomial.legendre.leggauss(5)]
# The last nodes are dt/21 from the ends of the step. Where h(t) at an end, this
# part of dt inside of it, is not that of the last node, the jump in between is
# looked for (_jump_nodes). A jump between two steps is no error
DRIVE_ENDS = 1e-6-0.5,0.5-1e-6
# the most states that a run under h(t) keeps for its certificate
DRIVE_STATES = 3


class _DriveScan(object):
    """How h(t) changes in each of nt steps, from its coefficients alone,
    before the run. For step k

    size[k] is |c|^2 dt^2, with c the coefficients of h in the middle of the
        step, without the constants: a scale of the error of the integrator
    drive[k] is a scale of what the midpoint rule leaves out: the integral of
        h(t) over the step minus dt h(middle), and the commutator of this
        integral with the first moment of h(t), the next term of the Magnus
        series. Only terms that share a site count in the commutator.

    keep is a dictionary for the states before the steps that evolution_errors
    needs. The run is cut in at most DRIVE_STATES pieces of equal weight, and
    each one gives its heaviest step. An h(t) that does not change needs none.

    grid[k] are the (nodes, weights) of a step with a jump close to one of its
    ends, where the nodes of all the others do not see it."""
    def __init__(self,h,nt,dt):
        nt = int(nt)
        self.size,self.drive,self.keep = np.zeros(nt),np.zeros(nt),{}
        self.grid = {}
        index,where = {},([],[]) # the terms met so far, and their sites
        def read(t):
            ht,c = symbolic(h(t)),{}
            if multioperator.isnumber(ht): return c
            for term in ht.op:
                ops = tuple([tuple(f) for f in term[1:] if f[0]!="Id"])
                if not ops: continue
                if ops not in index:
                    for i in {f[1] for f in ops}:
                        where[0].append(len(index))
                        where[1].append(i)
                    index[ops] = len(index)
                c[index[ops]] = c.get(index[ops],0.) + complex(term[0])
            return c
        for k in range(nt):
            def coefficients(x): # at the parts x of step k, one row for each
                cs = [read((k+0.5+d)*dt) for d in x]
                c = np.zeros((len(cs),len(index)),dtype=np.complex128)
                for row,ci in zip(c,cs): row[list(ci)] = list(ci.values())
                return c
            c = coefficients((*DRIVE_NODES,*DRIVE_ENDS))
            middle,grid = c[2],_jump_nodes(coefficients,c)
            if grid is None: c = c[:-2]
            else:
                self.grid[k] = grid
                c = coefficients((0.,*grid[0]))
                middle,c = c[0],c[1:]
            x,w = self.nodes(k)
            mean,first = w@c,(w*x)@c
            self.size[k] = (dt*np.linalg.norm(middle))**2
            if not np.max(np.abs(c-middle),initial=0.) \
                    > 1e-12*np.linalg.norm(c): continue
            term,site = np.array(where[0]),np.array(where[1])
            def on_sites(v): return np.bincount(site,weights=v[term])
            cross = np.conjugate(mean)*first
            com = (on_sites(np.abs(mean)**2)*on_sites(np.abs(first)**2)
                   - on_sites(cross.real)**2 - on_sites(cross.imag)**2)
            self.drive[k] = (abs(dt)*np.linalg.norm(mean-middle)
                             + dt**2*np.sqrt(np.sum(np.maximum(com,0.))))
        weight = sum([v/np.sum(v) for v in (self.size,self.drive)
                      if np.sum(v) > 0.],np.zeros(nt))
        if not np.any(self.drive) and \
                np.ptp(self.size) <= 1e-9*np.max(self.size,initial=0.): return
        n = min(DRIVE_STATES,1 + (nt >= 10) + (nt >= 40))
        part = np.cumsum(weight) - 0.5*weight
        part = np.minimum((n*part/np.sum(weight)).astype(int),n-1)
        for p in set(part):
            ks = np.nonzero(part==p)[0]
            ks = ks[weight[ks] >= 0.99*np.max(weight[ks])]
            self.keep[int(ks[len(ks)//2])] = None

    def nodes(self,k):
        """The (nodes, weights) of step k"""
        return self.grid.get(k,(DRIVE_NODES,DRIVE_WEIGHTS))


def _jump_nodes(coefficients,c):
    """The (nodes, weights) of a step where h(t) jumps between an end of the
    step and the node next to it, one set of nodes on each side of the jump, and
    None for the other steps. coefficients(x) are those of h(t) at the parts x
    of the step, one row for each, and c those at DRIVE_NODES and DRIVE_ENDS"""
    far = np.max(np.linalg.norm(c[:-2]-c[2],axis=1))
    cuts = []
    for a,b,node,end in zip(DRIVE_NODES[[0,-1]],DRIVE_ENDS,c[[0,4]],c[5:]):
        size = np.linalg.norm(end-node)
        if not size > max(0.5*far,1e-12*np.linalg.norm(c)): continue
        for _ in range(20): # the jump is between a and b
            x = 0.5*(a+b)
            at_a,at_x,at_b = coefficients((a,x,b))
            if np.linalg.norm(at_x-at_a) < np.linalg.norm(at_x-at_b): a = x
            else: b = x
        cuts.append(x)
    if not cuts: return None
    edges = [-0.5,*cuts,0.5]
    parts = [(0.5*(a+b),b-a) for a,b in zip(edges,edges[1:])]
    return (np.concatenate([m+d*DRIVE_NODES for m,d in parts]),
            np.concatenate([d*DRIVE_WEIGHTS for m,d in parts]))


def evolution_errors(self,h,start,final,nt,dt,scan=None):
    """(step, drive, truncation): estimates of the distance of the state after
    nt steps of dt under h to the exact one, from the time step of the
    integrator, from the midpoint rule for an h(t), and from the bond
    dimension. The rate of each is read on the session states `start` and
    `final`, the first and the last one, from the distance of one step to two
    of dt/2 and to one at WIDE_BOND*maxm (_truncation_step), and the errors of
    the steps add up. Both are needed: on a product state a step of TDVP is off
    since its bonds are closed, and once the bonds of a short chain hold the
    whole space a step is exact. It takes three to five steps more for each
    state.

    For an h(t) scan is the _DriveScan of the run, with the states in its
    keep, and the rates are read on these too. There the midpoint rule is
    compared with the two exponentials of h(t) that are right to the next
    order (Blanes and Moan, Appl. Numer. Math. 56, 1519 (2006)), which see all
    of the step. In between the rates follow scan.size and scan.drive."""
    if self.itensor_version=="julia_live": # it has no session of its own
        from .mpsjulialive.timedependent import with_session
        self = with_session(self)
    one = multioperator.identity()
    nt = int(nt)
    states = {0:start,nt-1:final}
    if scan is not None: states.update({k:psi for k,psi in scan.keep.items()
                                        if k > 0 and psi is not None})
    def evolve(g,psi,n,d): # g is an operator or a function of the time
        if driven_hamiltonian(g):
            return _evolve_driven(self,g,psi,n,d,lambda psi: None)[1]
        return _evolve_session(self,g,psi,n,d,one)[1]
    def inside(k): # the two exponentials for step k
        nodes,weights = scan.nodes(k)
        hs = [symbolic(h((k+0.5+x)*dt)) for x in nodes]
        a,b = [multioperator.obj2MO(sum(w*(1.+s*4.*x)*g for w,x,g in
                    zip(weights,nodes,hs))).simplify()
               for s in (-1.,1.)]
        return lambda t: a if abs(t) < abs(dt)/2. else b
    step,drive,cut = {},{},{}
    import warnings
    with warnings.catch_warnings(): # those of the run were given already
        warnings.simplefilter("ignore")
        for k,psi in states.items():
            g = h
            if scan is not None:
                hk = h((k+0.5)*dt)
                g = lambda t: hk
            full,half = evolve(g,psi,1,dt),evolve(g,psi,2,dt/2)
            step[k] = _distance(self._session,full,half)
            cut[k] = _truncation_step(self,lambda *a: evolve(g,*a),psi,dt,
                                      full)**2
            if scan is not None and k in scan.keep and scan.drive[k] > 0.:
                drive[k] = _distance(self._session,half,
                                     evolve(inside(k),psi,2,dt/2))
    def total(rate,weight): # over the steps, linear in between per weight
        ks = [k for k in sorted(rate) if weight[k] > 0.]
        if not ks: return 0.
        return float(np.sum(weight*np.interp(np.arange(nt),ks,
                                    [rate[k]/weight[k] for k in ks])))
    ones = np.ones(nt)
    return (STEP_FACTOR*total(step,ones if scan is None else scan.size),
            STEP_FACTOR*total(drive,scan.drive) if drive else 0.,
            np.sqrt(total(cut,ones)))


# the certificate of an evolution with no error of these two kinds
EXACT_EVOLUTION = {"step_error":0.,"truncation_error":0.,"converged":True}


def _check_evolution(self,h,start,final,nt,dt,caller,scan=None,grown=0.):
    """The certificate of an evolution of nt steps, evolution_errors as a dict
    {"step_error","truncation_error","converged"}, with a warning that names
    dt or maxm when one is above STEP_TOL, DRIVE_TOL or TRUNCATION_TOL. The
    step error is the one of the integrator plus the one of the midpoint rule
    under an h(t). grown is the error of _evolve_with_loss, a part of the
    truncation error."""
    if int(nt) < 2 or dt==0: step,drive,cut = 0.,0.,0.
    else: step,drive,cut = evolution_errors(self,h,start,final,nt,dt,scan)
    info = {"step_error":step+drive,"truncation_error":max(cut,grown),
            "converged":bool(step <= STEP_TOL and drive <= DRIVE_TOL
                             and max(cut,grown) <= TRUNCATION_TOL)}
    parts = []
    # the steps of "MPO" have their own warning, _check_taylor_drift
    if drive > DRIVE_TOL or step > STEP_TOL and self.tevol_method!="MPO":
        parts.append("the time step dt=%.3g by about %.1g at most, which a "
                "smaller dt reduces"%(dt,step+drive))
    if cut > TRUNCATION_TOL:
        parts.append("the bond dimension maxm=%s by about %.1g, which a "
                "larger maxm reduces"%(self.maxm,cut))
    if grown > TRUNCATION_TOL:
        parts.append("the truncations by about %.1g, which grows since the "
                "loss in h takes the norm of the state away, and which a "
                "larger maxm (now %s), a smaller cutoff (now %.0e) or a "
                "shorter time reduces, or set_conserved_sector when h "
                "conserves a charge. A start given by the caller has to be "
                "computed at the smaller cutoff too"%(grown,self.maxm,self.cutoff))
    if parts:
        import warnings
        from .taskdmrg import _caller_stacklevel
        warnings.warn("%s: the state at the last time is off by the error of "
                "%s"%(caller,", and by the one of ".join(parts)),
                RuntimeWarning,stacklevel=_caller_stacklevel())
    return info


# An evolution under a non-Hermitian h keeps the norm of the state, so where the
# exact norm falls, what a truncation dropped can grow against the state by the
# same factor. A run where the growth times the square root of the cutoff is
# above AMPLIFIED_TOL is done again at the cutoff that takes it to
# AMPLIFIED_GOAL, down to AMPLIFIED_CUTOFF, where rounding takes over
AMPLIFIED_TOL,AMPLIFIED_GOAL,AMPLIFIED_CUTOFF = 1e-4,1e-6,1e-30


class _NormLoss(object):
    """How much a part of the state can grow against the state in an evolution
    under a non-Hermitian h, a sum of operators or a function of the time. With
    G = (h - h^dagger)/2i, for steps back in time minus this, the exact norm
    goes as the exponential of the integral of <G>, and no state grows faster
    than with the largest eigenvalue of G, so growth() is a bound and not an
    error."""
    def __init__(self,chain,h,dt):
        self.chain,self.h,self.dt = chain,h,dt
        self.driven = driven_hamiltonian(h)
        self.kept = None # (G, its reader, its extreme eigenvalues by sign)
        self.start()

    def start(self):
        self.seen = [] # (the largest eigenvalue of G, <G>) at each step

    def at(self,k):
        """h in step k"""
        return symbolic(self.h((k+0.5)*self.dt)) if self.driven else self.h

    def all(self):
        """The different h of the steps"""
        return [self.at(k) for k in range(len(self.seen)-1 if self.driven
                                          else 1)]

    def leak(self,first,last):
        """The amplitude of the last state outside of the sector of the first"""
        return _charges(self.chain,self.all(),first,last)[1]

    def part(self,h):
        """G of h"""
        return (np.sign(self.dt)*-0.5j*(h-h.get_dagger())).simplify()

    def operator(self,k):
        """(reader of G in step k, its largest eigenvalue), None when h is
        Hermitian. A loss that only changes its strength is solved once"""
        h = self.at(k)
        if multioperator.isnumber(h): return None
        G = self.part(h)
        from .groundstate import coefficient_scale
        if coefficient_scale(G)[0]==0.: return None # none, or a number
        r = None if self.kept is None else _multiple(G,self.kept[0])
        if r is None: self.kept,r = (G,_reader(self.chain,[G]),{}),1.
        G,read,ends = self.kept
        s = np.sign(r)
        if s not in ends:
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                ends[s] = -float(np.real(self.chain.lowest_eigenvalue(-s*G)))
        return (lambda handle: r*read(handle)[0].real),abs(r)*ends[s]

    def read(self,handle):
        """Take <G> before a step"""
        op = self.operator(len(self.seen))
        if op is None: return self.seen.append((0.,0.))
        n = _mps_norm(self.chain._session,handle)
        self.seen.append((op[1],op[0](handle)/n**2))

    def growth(self,*handles):
        """The exponent of the largest growth, over the run. With the first and
        the last state it is the one inside of their charge sector, None where
        that is not known: nothing grows under the same loss on every site of a
        chain with a fixed number of particles"""
        tops,means = np.array(self.seen[:-1]).reshape(-1,2).T
        if handles:
            hs = self.all()
            charges = _charges(self.chain,hs,*handles)[0]
            if not charges: return None
            # a step without a loss, or with a constant one, has seen (0,0)
            tops = [0. if seen==(0.,0.) else
                    _largest_in_sector(self.chain,self.part(h),charges)
                    for h,seen in zip(hs,self.seen)]
            if None in tops: return None
        return abs(self.dt)*float(np.sum(np.maximum(0.,tops-means)))


def _multiple(A,B):
    """The real number r with A = r B, None when there is none"""
    def coefficients(x):
        return {repr(t[1:]):complex(t[0]) for t in
                multioperator.obj2MO(x).simplify().op}
    A,B = coefficients(A),coefficients(B)
    if set(A)!=set(B) or not B: return None
    k = max(B,key=lambda k: abs(B[k]))
    r = A[k]/B[k]
    small = 1e-12*abs(A[k])
    if not small>0. or abs(r.imag)>1e-12*abs(r): return None
    return r.real if all(abs(A[k]-r*B[k])<=small for k in B) else None


def _sector_keeper(self,h,wf):
    """keep(handle), which projects a state on the conserved sector of the state
    wf, in place, for the steps under h. The tensors of itensor_version="python"
    are dense in a sector, and the rounding outside of it grows under a loss
    (e^45 on 6 spins). The identity where the sector is held exactly, and where
    h or wf has several charges"""
    from .multioperatortk.charge import conserved_qn_names
    session = self._session
    same = lambda handle: handle
    if self.itensor_version!="python" or not session.sector: return same
    if not driven_hamiltonian(h): # an h(t) is refused before when it leaves it
        names = conserved_qn_names(self,h)
        if any(name not in names for name,_ in session.sector): return same
    sector = session._sector_of(wf)
    if sector is None: return same
    grading = session._grading_for(sector)
    return lambda handle: grading.project(handle)


def _charges(self,hs,first,last):
    """({name: value}, leak): the charges that every h of hs conserves and that
    have one and the same value in both states, and the amplitude of the last
    state outside of the sector of the first one. The truncation, or rounding,
    can leave the sector where two Schmidt values are equal, and a loss makes
    that part grow, so the value of a state counts when the others have a weight
    below AMPLIFIED_TOL**2"""
    from .imaginarytime import _sector_weights
    from .mpsinterop import in_sector_storage
    from .mps import MPS
    from .multioperatortk.charge import conserved_qn_names
    names,out,leak = None,{},0.
    for h in hs: names = conserved_qn_names(self,h,names)
    first,last = [MPS(self,cpp_handle=x) for x in (first,last)]
    if in_sector_storage(first): # both stay in the sector of the chain
        if self.itensor_version=="python": # or are projected on it
            session = self._session
            sector = session._sector_of(first.cpp_handle)
            if sector is None: return {},0.
            grading = session._grading_for(sector)
            grading.project(last.cpp_handle.copy())
            leak = float(np.sqrt(grading.last_loss))
        return {k:v for k,v in self.conserved_sector.items() if k in names},leak
    for name in names or ():
        weights = _sector_weights(self,first,name)
        q = max(weights,key=weights.get)
        if not 1.-weights[q] < AMPLIFIED_TOL**2: continue
        outside = sum(w for p,w in _sector_weights(self,last,name).items()
                      if p!=q)
        leak = max(leak,float(np.sqrt(outside)))
        if outside < AMPLIFIED_TOL**2: out[name] = q
    return out,leak


def _largest_in_sector(self,G,charges):
    """The largest eigenvalue of a sum G of diagonal one-site operators, a loss
    on the sites, among the states with these charges, None for another G"""
    from .multioperatortk.charge import chain_sites
    sites,names = chain_sites(self),tuple(charges)
    levels = [np.zeros(sites.dim(i+1)) for i in range(self.ns)]
    number = 0.
    for coef,ops in multioperator.obj2MO(G).to_terms():
        ops = [(name,i) for name,i in ops if name!="Id"]
        if not ops:
            number += complex(coef).real
            continue
        i,x = ops[0][1],complex(coef)
        if any(j!=i for _,j in ops): return None
        for name,_ in ops: # the matrices are [in,out]
            x = np.dot(sites.site_type(i).matrix(name),x)
        d = np.diag(x)
        if np.any(x!=np.diag(d)) or np.any(np.abs(d.imag)>1e-12*np.abs(d)):
            return None
        levels[i-1] = levels[i-1] + d.real
    best = {(0,)*len(names):number} # charges of the sites so far: largest G
    for i,d in enumerate(levels):
        new = {}
        for st,g in enumerate(d):
            c = sites.state_charge(i+1,st+1,names)
            for q,x in best.items():
                q = tuple(int(a+b) for a,b in zip(q,c))
                new[q] = max(new.get(q,-np.inf),x+g)
        best = new
    return best.get(tuple(int(charges[name]) for name in names))


def _is_ground_state(self,wf):
    """Whether wf is the ground state that the chain keeps, as get_gs() gives"""
    from . import mpsinterop
    if self.wf0 is None or mpsinterop.kind(self.wf0) is None: return False
    return _same_state(mpsinterop.native(self,self.wf0),wf,1e-10)


def _same_state(a,b,tol):
    """Whether the states are one but for a number, to a weight of tol"""
    n = abs(a.dot(a))*abs(b.dot(b))
    return bool(n>0. and abs(a.dot(b))**2 > (1.-tol)*n)


def _finer_ground_state(self):
    """The ground state of the chain by sweeps from the one it has, at the
    present maxm and cutoff, with the chain left as it is"""
    from . import mpsinterop
    out = self.clone()
    out.set_initial_wf_guess(mpsinterop.native(out,self.wf0))
    return mpsinterop.native(self,out.get_gs())


# the smallest Schmidt weight above which a start is not taken for a truncated
# state, and the noise of the probe on each site, in units of the amplitude that
# the truncation of the start took. With 10 the certificate can be a little below
# the error of the averages of four bosons with a loss.
# It is at most PROBE_LARGEST, to stay in the linear response of the state. The
# error of the start is that of the state given, so it counts only when the loss
# makes it larger, by more than AMPLIFIES
CUT_WEIGHT,PROBE_NOISE,PROBE_LARGEST,AMPLIFIES = 1e-3,10.,1e-4,2.


def _dropped(wf):
    """The relative amplitude that truncations took from the state wf, None when
    it is not known (groundstate.note_dropped)"""
    d = getattr(wf,"dropped",None)
    n = 0. if d is None else np.sqrt(abs(wf.dot(wf)))
    out = max(d[0]/n,d[1]) if n>0. else 1.
    return out if out<1. else None # a bound that says nothing


def _start_error(self,wf,maxm,dropped=None):
    """The amplitude that a truncation took from the state wf. dropped is that of
    the solve that gave the state (groundstate.note_dropped). It was 0.3 to 1 times
    the error of the state on chains of 4 to 20 sites, down to 1e-6, where the
    convergence of the solve itself is the error. So 1e-6 is the least it gives.

    Without it the Schmidt weights give a bound. A cutoff drops no more than the
    smallest weight kept, on any bond that does not hold every state of its smaller
    side, so the lowest of these weights bounds it. It can be 100 times too large,
    where the weights fall by orders of magnitude from one to the next. A bond
    dimension drops about the smallest weight on the bonds that are full. Two bonds
    at the largest width of the state count as full too, since it can come from a
    smaller maxm. A smallest weight above CUT_WEIGHT is taken for a state with few
    Schmidt values, as a product state, so a state that was truncated at a cutoff
    above that is not noticed."""
    arrays = self._session.mps_site_arrays(wf)
    dims = np.array([float(np.shape(a)[1]) for a in arrays])
    cut = [(len(w),float(np.min(w)))
           for i,w in enumerate(_schmidt_weights(arrays))
           if len(w) < min(np.prod(dims[:i+1]),np.prod(dims[i+1:]))]
    widths = [k for k,_ in cut]
    full = [x for k,x in cut if k>=maxm or dropped is None and x<CUT_WEIGHT
            and k==max(widths) and widths.count(k)>1]
    out = np.sqrt(max(full,default=0.))
    least = min([x for _,x in cut],default=1.)
    if least>=CUT_WEIGHT: least = 0.
    if dropped is not None: return max(out,dropped,np.sqrt(min(least,1e-12)))
    return max(out,np.sqrt(least))


def _noisy(self,wf,size):
    """wf with a random change of the relative size on every site, inside of its
    bonds and on the nonzero entries, which keeps the charge of the state"""
    from . import mpsinterop
    from .mps import MPS
    rng,out = np.random.default_rng(0),[]
    for a in mpsinterop.export_arrays(MPS(self,cpp_handle=wf)):
        x = rng.normal(size=a.shape)+1j*rng.normal(size=a.shape)
        x = x*(np.abs(a)>1e-13*np.max(np.abs(a)))
        out.append(a+(size*np.linalg.norm(a)/np.linalg.norm(x))*x)
    return mpsinterop.from_arrays(self,out,project=True).cpp_handle


def _evolve_with_loss(self,loss,run,wf,ground,floor=0.,dropped=None):
    """run(before,wf) -> (values, final wf) under a non-Hermitian h, before(wf)
    being called before each step, and the certificate of what the truncations
    grow to, zero where that is small. The run is repeated at a lower cutoff
    when it is not, and the change of the state tells the error of the first
    one: it falls as the square root of the cutoff, unless the bonds are full.
    A run at a larger cutoff costs less and does not tell it, since both drop
    the same weak states.
    The second run then takes WIDE_BOND*maxm, and otherwise at most twice the
    bonds of the first one, which bounds its cost. A cutoff that is that small
    already is compared with a larger one, and the first run is returned. What
    the truncation dropped from the start grows too: when that is made of the
    ground state of the chain, ground() gives a better one for the second
    run. No better start is known for another one, of which _start_error tells
    what was dropped, dropped when its solve is known. A run from the start with a
    small noise then shows how much that grows, where the growth, a bound, allows
    it."""
    session = self._session
    values,last = run(loss.read,wf)
    error = np.sqrt(max(self.cutoff,floor))
    growth = np.exp(min(loss.growth(),300.))
    lost = 0. if ground else _start_error(self,wf,self.maxm,dropped)
    if ground and dropped: error = max(error,dropped)
    if max(error,lost)*growth > AMPLIFIED_TOL: # a sharper bound, in the
        inside = loss.growth(wf,last)          # sector of the state
        if inside is not None: growth = np.exp(min(inside,300.))
    maxm,cutoff = self.maxm,self.cutoff
    def sure(values,last,moved,wf):
        """The result with the error of the start wf, at the maxm and the cutoff
        of the run that gave it"""
        if lost*growth > AMPLIFIED_TOL and growth > AMPLIFIES:
            session.set_sweep_params(self.maxm,self.nsweeps,self.cutoff,
                                     self.noise)
            size = min(PROBE_NOISE*lost,PROBE_LARGEST)
            near = _noisy(self,wf,size)
            end = _distance(session,last,run(lambda handle: None,near)[1])
            if end > AMPLIFIES*_distance(session,wf,near):
                moved = max(moved,min(1.,end*PROBE_NOISE*lost/size))
        return values,last,moved
    grown = error*growth
    if not grown > AMPLIFIED_TOL: return sure(values,last,0.,wf)
    if self.cutoff<=floor: # nothing to gain
        return sure(values,last,min(1.,grown),wf)
    def bond(*states):
        return max([np.shape(a)[2] for psi in states
                    for a in session.mps_site_arrays(psi)[:-1]],default=1)
    most = bond(wf,last)
    full = most >= maxm
    low = min(cutoff,max(AMPLIFIED_CUTOFF,cutoff*(AMPLIFIED_GOAL/grown)**2))
    lower = low < 1e-2*cutoff
    try:
        self.cutoff = low if lower or full else 1e4*cutoff
        self.maxm = int(np.ceil(WIDE_BOND*maxm)) if full else \
            min(maxm,max(32,2*most))
        session.set_sweep_params(self.maxm,self.nsweeps,self.cutoff,self.noise)
        loss.start()
        if ground:
            better = ground()
            if better is None: lost = _start_error(self,wf,maxm,dropped)
            else: wf = better
            session.set_sweep_params(self.maxm,self.nsweeps,self.cutoff,
                                     self.noise)
        other,final = run(loss.read,wf)
        moved = _distance(session,last,final)
        if lower or full: values,last = other,final
        if not full and bond(wf,final) < self.maxm:
            small,large = sorted((max(cutoff,floor),max(self.cutoff,floor)))
            # a run at the large cutoff that is all wrong shows that the bound
            # is reached. Rounding does not fall with the cutoff: of its part the
            # two runs tell no more than their distance
            moved = (min(1.,np.sqrt(small)*growth) if moved > 0.3
                     else max(moved*np.sqrt(small/large),
                              min(moved,np.sqrt(AMPLIFIED_CUTOFF)*growth)))
        moved = max(moved,loss.leak(wf,last))
        if not (lower or full): self.maxm,self.cutoff = maxm,cutoff
        return sure(values,last,moved,wf)
    finally:
        self.maxm,self.cutoff = maxm,cutoff
        session.set_sweep_params(maxm,self.nsweeps,cutoff,self.noise)


def driven_hamiltonian(h):
    """Whether h= is a function of the time, h(t)"""
    return callable(h) and not isinstance(h,multioperator.MultiOperator)


def _evolve_driven(self,h,wf,nt,dt,read,keep={}):
    """(values, final wf) of nt steps under a Hamiltonian h(t) from the
    session state wf, with read(wf) before each step. Step k is one step of
    the integrator of self.tevol_method under h((k+1/2)dt), the midpoint rule,
    whose error is of order dt^2 as that of the integrators. The numbers that
    are taken out of h(t), <h> before a TDVP step and an h(t) that is a
    constant, are a phase of the final state. keep gets the states before the
    steps that it has as keys (_DriveScan)."""
    from .groundstate import coefficient_scale
    values,norm0 = [],_mps_norm(self._session,wf)
    phase = 0.0 # the time integral of these numbers
    st = _SplitState(wf,norm0,+1,None,[])
    one = multioperator.identity()
    # whether the steps are Taylor steps of Hermitian operators, whose loss of
    # norm is that of the run and not of one step
    taylor = self.itensor_version==2 or self.tevol_method=="MPO"
    for k in range(int(nt)):
        values.append(read(st.psi))
        if k in keep: keep[k] = st.psi
        hk = symbolic(h((k+0.5)*dt))
        if multioperator.isnumber(hk): size,const = 0.,complex(hk)
        else: size,const = coefficient_scale(hk)
        if size==0.: # a constant changes the phase only
            phase += dt*const.real
            st.k += 1
            continue
        if self.itensor_version in (3,"python") and \
                self.tevol_method not in ("TEBD","MPO") \
                and not (self.tevol_method=="AUTO" and not _skips_a_site(hk)) \
                and self.is_hermitian(hk):
            if _takes_start_expansion(self,hk):
                start = _quench_expansion(self,hk,dt)
                if st.start is None: # the first h that needs it
                    start.low,start.next = start.closed(st.psi),k
                else:
                    start.low,start.next = st.start.low,st.start.next
                    start.failed = st.start.failed
                st.start = start
            K,e = _without_average(self,hk,st.psi)
            phase += dt*complex(e).real
            _split_stepper(self,K,dt,hk)(st)
        else:
            st.psi = _evolve_session(self,hk,st.psi,1,dt,one,
                    check_norm=False)[1]
            st.k += 1
            taylor = taylor and self.is_hermitian(hk)
    from .pyitensor.gse import warn_session_rejections
    if self.itensor_version in (3,"python"):
        warn_session_rejections(self._session,self.tevol_method)
    if taylor and norm0 > 0.0:
        _check_taylor_drift(self,
                (_mps_norm(self._session,st.psi)/norm0)**2-1.0,dt,5)
    if phase!=0.0:
        st.psi = self._session.scale_mps(st.psi,complex(np.exp(-1j*phase)))
    return values,st.psi


@without_cbe_in_a_sector
def evolve_and_measure_dmrg(self,operator=None,nt=1000,h=None,
        dt=1e-2,wf=None,return_wf=False,info=False,start=None):
    """
    Real-time evolution + measurement via the in-process pybind11
    extension.

    Defaults to TDVP (mpscpp3/chain_session.h's
    Chain::evolve_and_measure_tdvp(), see TDVP/ and self.tevol_method) for
    itensor_version=3 or "python"; falls back to the legacy MPO-Taylor
    Chain::evolve_and_measure() otherwise (itensor_version=2, or
    self.tevol_method="MPO" explicitly). self.tevol_method="TDVP_GSE"
    instead runs one-site TDVP with Krylov global subspace expansion
    (Chain::evolve_and_measure_tdvp_gse(), arXiv:2005.06104) for the first
    self.tdvp_gse_sweeps steps -- see evolution_dmrg_DC's docstring.
    self.tevol_method="TEBD"/"AUTO" behave exactly as documented there too.

    fit_td is hardcoded False in the MPO fallback, for the same reason as
    evolution_dmrg_DC (see its docstring): the "tevol_fit"/"tevol_fit_td"
    key-name mismatch meant the old file-based backend's fitApplyMPO
    branch was unreachable regardless of self.fit_td.

    return_wf=True additionally returns the final wavefunction (wrapped as
    an mps.MPS, see mpsalgebra.py's exponential_dmrg() for the same
    cpp_handle-wrapping pattern) as a third element -- e.g. to chain a
    forward evolution into a subsequent backward one for a round-trip
    fidelity check where ED isn't feasible (see
    examples/tdvp_VS_ED_time_evolution/benchmark_scaling.py).

    What comes back is <psi(t)|O|psi(t)>, psi(t) = e^{-iHt}|wf>, exactly
    the list the session measures (every session method takes
    <psi|O|psi>), so at t=0 it is vev(O) on the same state, and for a
    non-Hermitian O it keeps the sign of its imaginary part. It used to
    be returned conjugated, a line copied from evolution_dmrg_DC above,
    which made this <psi(t)|O^dagger|psi(t)>: invisible on a Hermitian O,
    whose imaginary part is roundoff, and exactly minus the imaginary part
    otherwise, -0.5i at t=0 for O = Sz_0 + i*Sx_0 on the +x state where
    vev(O) is +0.5i, on every backend and integrator (2026-09-24b audit,
    finding 10). evolution_dmrg_DC keeps its conjugation, and for a
    different reason: it returns a time correlator, not an expectation
    value, and conjugating the session's <GS|B^dagger e^{-i(H-E_0)t}
    A^dagger|GS> is what gives sum_n M_n e^{+i D_n t}, the series whose
    one-sided transform puts the lines of dynamics.py's house convention
    at omega = +D_n.

    A list of operators is measured along one evolution. A session loop
    measures one operator, so the list takes the same loops one step at a
    time and reads the state between the steps (_stepwise()); julia_live
    takes one evolution per operator.

    start= is an operator applied to the ground state (evolution_ABA), when
    wf= is not given.

    There is no **kwargs: it used to take one that nothing read, so a
    misspelled keyword (DT=0.2) ran silently at the defaults, dt=1e-2
    (2026-09-24c audit, finding 15), where mode="ED" raises.
    """
    check_tevol_method(self) # reject a typo instead of running MPO-Taylor
    if wf is not None: # a state of another backend, session or storage
        from . import mpsinterop
        dropped = _dropped(wf) # by the solve that gave it
        wf = mpsinterop.native(self,wf) # on this chain, its norm kept
    many = isinstance(operator,(list,tuple))
    if many and len(operator)==0:
        raise ValueError("evolve_and_measure: give at least one operator")
    if self.itensor_version=="julia_live":
        from .mpsjulialive import timedependent as tdjl
        return tdjl.evolve_and_measure(self,operator=operator,nt=nt,h=h,
                dt=dt,wf=wf,return_wf=return_wf,info=info)
    if h is None: h = self.hamiltonian # Hamiltonian
    driven = driven_hamiltonian(h)
    if not driven: h = symbolic(h)
    # an h(t) is looked at in every step. In a sector is_hermitian(h) is a
    # statement on that sector, and the dense states of "python" leave it by
    # rounding, which a loss outside of it amplifies (_sector_keeper)
    loss = _NormLoss(self,h,dt) if (self.itensor_version in (3,"python")
            and (driven or not self.is_hermitian(h)
                 or self.itensor_version=="python" and self._session.sector
                 and not (hasattr(h,"is_hermitian") and h.is_hermitian()))
            ) else None
    if many or loss is not None:
        # the session loops measure the identity, and read() the operators
        names = list(operator) if many else [operator]
        read = _reader(self,[multioperator.obj2MO(symbolic(O))
                             for O in names])
        operator = multioperator.identity()
    operator = symbolic(operator)
    # the chain's ground state, solved if needed, as evolution_ABA does;
    # self.wf0 was None on a chain never solved (or just after
    # set_hamiltonian), and the session then failed with AttributeError
    from .groundstate import send_hamiltonian,state_supplied
    ground = not state_supplied(self) and (wf is None
            or loss is not None and _is_ground_state(self,wf))
    given = wf
    if wf is None:
        wf = self.get_gs()
        if start is not None: wf = start*wf
        dropped = _dropped(wf)
    send_hamiltonian(self) # quench*/evolve_and_measure* start from the
    # session's own get_gs(), which aborts the process if set_hamiltonian
    # was never called -- reachable from a freshly built chain, see
    # groundstate.send_hamiltonian's docstring.
    self._session.set_sweep_params(self.maxm,self.nsweeps,self.cutoff,self.noise)
    self._session.set_verbose(self.verbose)
    self._session.set_mpomaxm(max(self.maxm,self.mpomaxm))
    if (self.itensor_version in (3,"python")
            and _mps_norm(self._session,wf.cpp_handle) == 0.0):
        # a zero state stays zero, see _starts_from_zero
        out = dt*np.arange(int(nt)),np.zeros(
                (int(nt),)+((len(names),) if many else ()),
                dtype=np.complex128)
        if return_wf: out += (wf.copy(),)
        if info: out += (dict(EXACT_EVOLUTION),)
        return out
    scan = None
    if driven:
        if self.itensor_version in (3,"python"): scan = _DriveScan(h,nt,dt)
        if loss is None: read = _reader(self,[operator]) if not many else read
        def run(read,psi):
            return _evolve_driven(self,h,psi,nt,dt,read,
                    {} if scan is None else scan.keep)
    else:
        def run(read,psi):
            return _evolve_session(self,h,psi,nt,dt,operator,read,return_wf)
    grown = 0.
    if loss is None:
        correlator,_wf = run(read if many or driven else None,wf.cpp_handle)
    else:
        keep = _sector_keeper(self,h,wf.cpp_handle)
        def with_norm(before,psi):
            def reader(handle):
                handle = keep(handle)
                before(handle)
                return read(handle)
            values,final = run(reader,psi)
            return values,keep(final)
        def finer():
            gs = _finer_ground_state(self)
            if given is not None:
                # a rotation in a degenerate level is far above what the
                # truncation of the solve can change
                if not _same_state(gs,given,max(1e-4,100.*(dropped or 0.)**2)):
                    return None
                gs = gs*(gs.dot(given)/gs.dot(gs)) # its norm and phase
            elif start is not None: gs = start*gs
            return gs.cpp_handle
        correlator,_wf,grown = _evolve_with_loss(self,loss,with_norm,
                                wf.cpp_handle,finer if ground else None,
                                dropped=dropped)
    if not many and (driven or loss is not None):
        correlator = [x[0] for x in correlator]
    # <psi(t)|O|psi(t)> as measured, not conjugated: see the docstring for
    # why evolution_dmrg_DC conjugates and this does not
    cs = np.array(correlator)
    ts = np.array([dt*ii for ii in range(int(nt))])
    out = (ts,cs)
    if return_wf:
        from . import mps as mpsmod
        out += (mpsmod.MPS(self,cpp_handle=_wf).copy(),)
    if self.itensor_version in (3,"python"):
        check = _check_evolution(self,h,wf.cpp_handle,_wf,nt,dt,
                                 "real-time evolution",scan,grown)
        if info: out += (check,)
    elif info: raise NotImplementedError("evolve_and_measure: info=True needs "
            "itensor_version=3 or \"python\", or mode=\"ED\"")
    return out


def _in_sector(self,h,what):
    """h, refused when it leaves the conserved sector of the chain; an h(t)
    is checked at every time"""
    from . import sectorpair
    if not driven_hamiltonian(h):
        sectorpair.require_conserved(self,(h,),what)
        return h
    def checked(t):
        ht = h(t)
        sectorpair.require_conserved(self,(ht,),what)
        return ht
    return checked


def _norm_of_state(wf):
    """||wf|| of an MPS, an ED state or its vector"""
    if isinstance(wf,np.ndarray): return float(np.linalg.norm(wf))
    return float(np.sqrt(abs(complex(wf.dot(wf)))))


def evolution_ABA(self,A=None,B=None,mode="DMRG",wf=None,nt=1000,dt=1e-2,
        h=None,T=0.,**kwargs):
    """Apply A, evolve and measure: <wf|A^dagger e^{iht} B e^{-iht} A|wf>.
    nt, dt and h are forwarded to both modes, and B may be a list, as in
    evolve_and_measure.

    T>0 takes the thermal state of the chain's Hamiltonian instead of wf (its
    ground state by default) and returns Tr[rho A^dagger e^{iht} B e^{-iht} A]
    (thermalmps.evolve_and_measure).

    In a conserved sector A and B may change the charge, as a pair of
    get_dynamical_correlator does: wf, or the thermal state, is that of the
    sector, and h has to conserve it."""
    if A is None: A = multioperator.identity()
    if B is None: B = multioperator.identity()
    dt = _real_step(dt)
    if multioperator.isnumber(B): B = multioperator.obj2MO(B)
    if multioperator.isnumber(A): A = multioperator.obj2MO(A)
    if T!=0.:
        if wf is not None:
            raise ValueError("evolution_ABA: wf= and T>0 exclude each other")
        from . import thermalmps
        if h is None: h = self.hamiltonian
        if T>0. and hasattr(self,"_thermal_chain"): # a Spinon_Chain
            self = self._thermal_chain(T)
        return thermalmps.evolve_and_measure(self,operator=B,T=T,nt=nt,dt=dt,
                h=h,start=A,mode=self.get_mode(mode=mode),**kwargs)
    mode = _solver(self,mode,wf)
    from . import sectorpair
    Bs = tuple(B) if isinstance(B,(list,tuple)) else (B,)
    if sectorpair.changes_charge(self,(A,)+Bs):
        # the same state on a copy without the sector
        if h is None: h = self.hamiltonian
        h = _in_sector(self,h,"evolution_ABA: h=")
        norm = 1. if wf is None else _norm_of_state(wf)
        self = sectorpair.without_sector(self,mode,wf0=wf)
        # the copy holds the unit vector, and the result has the norm of wf
        if wf is not None: wf = norm*self.get_gs(mode=mode)
    if mode=="DMRG":
        start = A if wf is None else None
        if self.itensor_version=="julia_live" and wf is None:
            wf,start = self.get_gs(),None
        return evolve_and_measure_dmrg(self,wf=None if wf is None else A*wf,
                operator=B,nt=nt,dt=dt,h=h,start=start,**kwargs)
    elif mode=="ED":
        edobj = self.get_ED_obj() # get the ED object
        if h is None: h = self.hamiltonian
        info = kwargs.pop("info",False)
        out = tded.evolution_ABA(edobj,h=h,A=A,B=B,wf=wf,nt=nt,dt=dt,
                **kwargs)
        return out + (dict(EXACT_EVOLUTION),) if info else out






def lehmann_density_from_one_sided(self,name,transform,i=0,j=0):
    """Assemble the house dynamical correlator from one-sided real-time
    transforms, for the two submodes that are built on one.

    `transform(pair)` must return `(es,y)` for the operator pair it is
    given, where `y` is the one-sided Fourier transform
    `(1/pi) int_0^inf dt e^{-i w t} C(t)` that
    `_fourier_transform_correlator` produces; `name` is the pair the
    caller asked for, in any form `operatornames.str2MO` understands,
    with `i`/`j` the sites of a string name. Both are resolved here, so
    the two have to reach this function: they used not to, and
    get_dynamical_correlator_MB(name="ZZ",i=1,j=1) returned C[Sz_0,Sz_0]
    bit for bit on both submodes (2026-09-24 audit, finding 10).

    What this is for. The house quantity (see dynamics.py's module
    docstring) is the complex Lehmann density
    `C_AB(w) = sum_n M_n L_delta(w-D_n)`, which is the *two*-sided
    transform of the time correlator `C(t) = sum_n M_n e^{-i D_n t}`,
    damped by `e^{-delta|t|}`. A real-time run only ever produces the
    `t>=0` half, and that half alone is a resolvent: its real part is
    `C_AB` when every `M_n` is real, while its imaginary part is the
    dispersive term `C_AB` does not have, measured at 70% of the
    correlator's own peak even on a Hermitian pair. That is what made
    submode="TD"/"TDZ" the two routes off the convention, recorded as
    open item O1 of the 2026-09 audit.

    The missing half is not a second simulation backwards in time. For
    `t>0`,

        C(-t) = <GS|B e^{+i(H-E_0)t} A|GS>
              = conj( <GS|A^dagger e^{-i(H-E_0)t} B^dagger|GS> ),

    so the backward half of the pair `(A,B)` is the conjugate of the
    *forward* half of the pair `(B^dagger, A^dagger)`, which the same
    machinery computes with no change at all. With the transform kernel
    satisfying `K(-t) = conj(K(t))` for real w, the two halves combine as

        C_AB = ( F[(A,B)] + conj(F[(B^dagger,A^dagger)]) ) / 2,

    and the 1/pi the one-sided transform already carries turns into the
    1/(2*pi) the two-sided one needs. When `A` is provably `B^dagger`
    the adjoint pair *is* the original pair and the formula collapses to
    `Re F`, so that case costs one evolution rather than two; this is
    every example in the documentation. `canonical.is_dagger_pair` is
    the test, and it refuses rather than guesses when an operator name
    has no known adjoint (a parafermionic `Sig`, a caller's own name),
    which costs a second evolution. That second evolution is built from
    `get_dagger()`, so it is right exactly when `get_dagger()` knows the
    name's adjoint: a name it leaves untouched is treated as Hermitian,
    which for an anti-Hermitian one (the raw backend name `ISy`, i*Sy,
    while get_dagger() passed it through unchanged) returns exactly minus
    the correlator (2026-09-24 audit, finding 2). Refusing the proof
    protects the one-run shortcut, not the adjoint the second run is
    built on.

    Measured on the 2026-09 audit's own seeded 4-site complex-hopping
    chain (`A = Cdag_0`, `B = C_2`, `max|Im M_n| = 0.27`, exact peak
    0.2313, delta=0.4, dt=0.1), against an exact Lehmann sum built by
    dense diagonalization outside dmrgpy:

        raw one-sided transform (what this replaced)  1.16e-01
        its real part alone                           2.15e-01
        this combination                              2.57e-04

    i.e. the real part alone is not a partial fix on a complex-weight
    pair, it is worse than leaving the transform whole, while the
    combination lands at the TD method's own discretization error. These
    three are submode="TD" at its default predict=True, with the
    frequency stage of the time; since that stage evaluates the sum at
    each requested frequency instead of interpolating an FFT grid (see
    _fourier_transform_correlator), the combination is at 3.2e-05, with
    TD at predict=False and TDZ both at 5.4e-04."""
    # No require_symbolic_for here, deliberately: mode="ED" consumes the
    # already-built operators toMPO(mode="ED") returns, and always has.
    # The DMRG side rebuilds its operators from to_terms() inside the
    # backend and rejects a compiled one in evolution_dmrg_DC, which is
    # where that restriction belongs and where it is pinned.
    pair = operatornames.str2MO(self,name,i=i,j=j)
    (xs,ys) = transform([pair[0],pair[1]])
    if _pair_is_self_adjoint(pair):
        # the adjoint pair is this pair, so the second run would return
        # the same array and the combination below is exactly its real part
        return xs,np.asarray(ys).real+0.0j
    (_xs,ys2) = transform(_adjoint_pair(pair))
    return xs,(np.asarray(ys)+np.conjugate(ys2))/2.0


def _dagger_operator(o):
    """The adjoint of whatever `name=` was given, symbolic or compiled."""
    if hasattr(o,"get_dagger"): return o.get_dagger()
    so = getattr(o,"SO",None) # a compiled ED operator carries its matrix
    if so is not None:
        out = o.copy(); out.SO = so.conj().transpose(); return out
    raise TypeError(
        "submode='TD'/'TDZ': cannot take the adjoint of an operator of "
        "type "+type(o).__name__+", which the correlator needs for a pair "
        "that is not its own adjoint (see "
        "lehmann_density_from_one_sided). Pass the MultiOperators "
        "themselves rather than a compiled operator.")


def _adjoint_pair(pair):
    """(B^dagger, A^dagger): the pair whose forward-time correlator is the
    conjugate of this pair's backward-time one."""
    return [_dagger_operator(pair[1]),_dagger_operator(pair[0])]


def _pair_is_self_adjoint(pair):
    """True when A is provably B^dagger, so that the two-term combination
    collapses to a real part and one evolution suffices. False is "not
    proven" and costs a second evolution, which is built from
    get_dagger() and so is right exactly when get_dagger() knows the
    adjoint of every name in the pair (see
    lehmann_density_from_one_sided).

    Symbolically this is canonical.is_dagger_pair, which refuses rather
    than guesses for a name with no known adjoint. A compiled operator
    has no canonical form but does carry its own matrix, so there the
    same question is a numerical one and is answered exactly."""
    from .multioperatortk import canonical
    from .multioperator import MultiOperator
    A,B = pair[0],pair[1]
    if isinstance(A,MultiOperator) and isinstance(B,MultiOperator):
        return canonical.is_dagger_pair(A,B)
    sa,sb = getattr(A,"SO",None),getattr(B,"SO",None)
    if sa is not None and sb is not None:
        try: return abs(sa-sb.conj().transpose()).max()<1e-12
        except Exception: return False
    return False


# The integrators the split runs, by their per-step forms on both
# sessions. TEBD has none, and the per-step form of MPO, evolve_taylor_step,
# builds the Taylor operator again at every step, 7 to 12 times slower than
# the one-run loop on 8 sites; both keep the one-run route and warn
# (split_applies).
SPLIT_METHODS = ("TDVP","AUTO","TDVP_CBE","TDVP_GSE")
# A start psi is taken as real up to a phase when 1 - |<K psi|psi>|/<psi|psi>
# is at most this, K the complex conjugation in the site basis. The defect
# is about twice the squared relative weight of the imaginary part of psi
# after its best phase, so 1e-12 admits an imaginary part of 7e-7 of the
# state, and a real state reads 1e-16 to 1e-15.
CONJUGATION_DEFECT = 1e-12


class _SplitState(object):
    """One state of the split evolution: its MPS handle, the norm the
    steps restore, the sign of its steps (+1 for e^{-i(H-E0)dt}, -1 for
    e^{+i(H-E0)dt}), the steps done, the StartExpansion that says which
    steps take an expansion (None for none), and the environments one
    "python" step hands the next, with the states it is overlapped with
    (pyitensor/qntdvp.py)."""
    def __init__(self,psi,norm0,sign,start,bras):
        self.psi,self.norm0,self.sign,self.start = psi,norm0,sign,start
        self.k = 0
        self.thin = False # whether its steps are one-site ones now
        self.mark,self.seen = None,None # the step whose state is kept, and it
        self.keep = None # _sector_keeper, where the steps can leave the sector
        self.bras = bras
        self.envs = {"bras":bras}


def _mps_norm(session,psi):
    return float(np.sqrt(abs(session.overlap(psi,psi))))


def _starts_from_zero(self,ops):
    """Whether one of the operators ops annihilates the ground state
    exactly, as C on an empty chain or Cdag on a full one. The correlator is
    then zero at every time, and the evolution loops of the sessions cannot
    restore the norm of such a state: v3 aborted the process."""
    if self.itensor_version not in (3,"python"): return False
    gs = self.get_gs().cpp_handle
    s = self._session
    return any(_mps_norm(s,s.apply_operator(O.to_terms(),gs)) == 0.0
               for O in ops)


def _conjugation_phase(session,psi):
    """e^{2ia} when psi = e^{ia} r with r real in the site basis (within
    CONJUGATION_DEFECT), else None. <K psi|psi> = psi^T psi = e^{2ia} r^T r
    and <psi|psi> = r^T r."""
    nn = abs(session.overlap(psi,psi))
    if not nn > 0.0: return None
    tt = complex(session.overlap(session.conjugate(psi),psi))
    if 1.0 - abs(tt)/nn > CONJUGATION_DEFECT: return None
    return tt/abs(tt)


def split_applies(self,split=None,mode="DMRG"):
    """Whether submode="TD" takes the split evolution (split_series) on
    this chain. split=None, the default, takes it where it applies, and
    split=True asks for it; split=False is the one-run route. It applies
    on mode="DMRG" with itensor_version=3 or "python", the Hamiltonian a
    MultiOperator and Hermitian, and an integrator of the TDVP family
    (SPLIT_METHODS), whose per-step forms are not slower than the one-run
    loop. TEBD has no per-step form on the sessions, and MPO's rebuilds
    its Taylor operator at every step. Where it does not apply the
    one-run route runs: silently under the default, since the caller did
    not ask for the split, and with a warning naming the reason under
    split=True. A typo of tevol_method raises in check_tevol_method, and a
    non-Hermitian H is refused by dynamics.py before it gets here."""
    if split is False or mode!="DMRG": return False
    h = getattr(self,"hamiltonian",None)
    version = getattr(self,"itensor_version",None)
    if version not in (3,"python"):
        reason = "itensor_version=%r has no per-step evolution"%(version,)
    elif not hasattr(h,"to_terms"):
        reason = "the Hamiltonian is set as an operator without terms"
    elif self.tevol_method not in SPLIT_METHODS:
        if self.tevol_method not in ("TEBD","MPO"): return False
        reason = ("tevol_method=%r has no per-step form that reuses its "
                  "operator"%(self.tevol_method,))
    elif not self.is_hermitian(h):
        reason = "the Hamiltonian is not Hermitian"
    else:
        return True
    if split is True:
        import warnings
        warnings.warn("submode='TD' with split=True: "+reason+", so one "
                "state is evolved to the full time instead (the route of "
                "split=False); use tevol_method='TDVP' on "
                "itensor_version=3 or \"python\" for the split",UserWarning,
                stacklevel=5) # the caller of the chain method
    return False


def _split_stepper(self,Hop,dt,h):
    """advance(state): one step of state.sign*dt of the integrator of
    self.tevol_method, preceded by an expansion where state.start asks for
    one, with the norm put back to state.norm0 after it.
    The steps are the per-step forms of the sessions' quench loops:
    two-site tdvp_step for TDVP and AUTO, tdvp_cbe_step for TDVP_CBE, and
    a global subspace expansion on the first tdvp_gse_sweeps steps, and
    later when a bond is used up (_wants_room), and one-site tdvp_step for
    TDVP_GSE. A state that stays thin (StartExpansion.thin) takes these
    one-site steps with every method."""
    s = self._session
    method = self.tevol_method
    grow = StartExpansion(self,h,dt,method).grow
    python = self.itensor_version=="python"
    if python:
        # decided once, and the right environments handed between steps,
        # as quench_tdvp does (v3's tdvp_step builds its own each time)
        from .pyitensor.mpsalgebra import mpo_is_hermitian
        herm = mpo_is_hermitian(Hop)
    def expand(psi,order,cutoff,maxdim,name):
        kw = {"route":name} if python else {}
        return s.global_subspace_expand(Hop,psi,order,cutoff,maxdim,**kw)
    def advance(st):
        psi = st.psi
        if st.k==st.mark: st.seen = psi
        d = st.sign*dt
        gse = method=="TDVP_GSE"
        if st.start is not None and not gse:
            look = st.k%st.start.one_site_steps(st.k)==0
            if look: st.thin = st.start.thin(st.k,psi)
            gse = st.thin
            own = gse and look
        else:
            own = gse and (st.k < self.tdvp_gse_sweeps
                    or (self.tdvp_gse_sweeps > 0 and st.k%grow==0
                        and _wants_room(self,psi)))
        if (st.start is not None and st.start.due(st.k,psi)
                and not own):
            psi = st.start.expand(Hop,psi,stacklevel=9) # the method's caller
            st.envs = {"bras":st.bras}
        if python: kw_step = {"hermitian":herm,"env_cache":st.envs}
        else: kw_step = {}
        if method in ("TDVP","AUTO") and not gse:
            psi = s.tdvp_step(Hop,psi,d,**kw_step)
        elif method=="TDVP_CBE" and not gse:
            psi = s.tdvp_cbe_step(Hop,psi,d)
        else: # "TDVP_GSE"
            if own:
                psi = expand(psi,self.tdvp_gse_krylov_order,
                             self.tdvp_gse_cutoff,0,"TDVP_GSE")
                st.envs = {"bras":st.bras}
                if python: kw_step["env_cache"] = st.envs
            psi = s.tdvp_step(Hop,psi,d,1,**kw_step)
        if python and not herm: # Hermitian in the sector only, or not at all
            if st.keep is None: st.keep = _sector_keeper(self,h,st.psi)
            psi = st.keep(psi)
        n = _mps_norm(s,psi)
        if n > 0.0: psi = s.scale_mps(psi,st.norm0/n)
        st.psi = psi
        st.k += 1
    return advance


def _quench_expansion(self,h,dt):
    """The StartExpansion of one state of a quench under h"""
    return StartExpansion(self,h,dt,"TDVP" if self.tevol_method=="AUTO"
            else self.tevol_method, hint="" if self.tevol_method=="TDVP_GSE"
            else "; use tevol_method='TDVP_GSE'")


def _quench_expanding(self,A,B,nt,dt):
    """<B GS|e^{-i(H-E0)t} A|GS> at t = 0, dt, ... by the per-step forms,
    when A|GS> has a closed bond that the steps do not open by themselves
    (_takes_start_expansion), else None.
    The one-run loops of the sessions expand their start twice, and an
    electron added to an empty interleaved chain stopped after about four
    hoppings: the spectral function of 8 orbitals was 1.3 of its peak off
    (2026-12-25 audit)."""
    h = symbolic(self.hamiltonian)
    if (self.itensor_version not in (3,"python") or nt < 1
            or not _takes_start_expansion(self,h)): return None
    s = self._session
    gs = self.get_gs().cpp_handle
    psi = s.apply_operator(A.to_terms(),gs)
    start = _quench_expansion(self,h,dt)
    if self.tevol_method!="TDVP_GSE" and not start.closed(psi): return None
    bra = s.apply_operator(B.to_terms(),gs)
    if (self.itensor_version=="python"
            and self.tevol_method in ("TDVP_CBE","TDVP_GSE")):
        from .pyitensor.chain import _strip_bond_padding
        psi = _strip_bond_padding(psi.copy())
    e0 = (s.overlap_aMb(gs,h.to_terms(),gs)/s.overlap(gs,gs)).real
    advance = _split_stepper(self,s.build_operator((h - e0).to_terms()),dt,h)
    st = _SplitState(psi,_mps_norm(s,psi),+1,start,[bra])
    out = np.zeros(nt,dtype=np.complex128)
    for k in range(nt):
        out[k] = s.overlap(bra,st.psi)
        if k + 1 < nt: advance(st)
    if getattr(self,"_quench_ends",None) is not None:
        self._quench_ends = (psi,st.psi)
    from .pyitensor.gse import warn_session_rejections
    warn_session_rejections(s,self.tevol_method)
    return out


def split_series(self,pair,nt,dt,need_adjoint,delta=None):
    """The time series submode="TD" transforms, by the split evolution.

    Returns [(ts,cs)] for the pair (A,B), and [(ts,cs),(ts,cs_adj)] with
    the series of the adjoint pair (B^dagger,A^dagger) when need_adjoint,
    each cs as evolution_dmrg_DC returns it: cs[k] = conj(S(k dt)),
    S(t) = <GS|B^dagger e^{-i(H-E0)t} A^dagger|GS>, ts = dt*arange(nt).

    The idea is the time translation invariance of a ground-state
    correlator (Kennes and Karrasch, Comput. Phys. Commun. 200, 37
    (2016), arXiv:1404.3704, Eq. 4): with
        y(s) = e^{-i(H-E0)s} A^dagger|GS>,  x(s) = e^{+i(H-E0)s} B|GS>,
    S(t) = <x(s')|y(s)> for any s + s' = t. On the grid t_k = k dt,
        S(2m dt) = <x_m|y_m>,  S((2m+1) dt) = <x_m|y_{m+1}>,
    so each state is evolved about nt/2 steps, to half the time of the
    one-run route. The bond dimension an evolved state needs grows with
    the time while the excitation spreads, so at a fixed maxm the late
    times can come out better, and the steps run on smaller bonds. Once
    the excitation has crossed the chain both routes run at a saturated
    bond dimension, and the split gains only the steps it saves
    (docs/development.md, the section on the split evolution).

    How many states are evolved. The adjoint pair takes the states
    e^{-i(H-E0)s} B|GS> and e^{+i(H-E0)s} A^dagger|GS>, so four states at
    most. When the Hamiltonian is proven real in the site basis
    (canonical.conjugation_sign) and both starts are real up to a phase
    (_conjugation_phase), the backward states are the complex conjugates
    of the forward ones times that phase, and two states are enough: with
    y_0 = e^{ia} r and x_0 = e^{ib} r', x'(s) = e^{2ia} K y(s) and
    y'(s) = e^{2ib} K x(s), so S_adj(2m dt) = p S(2m dt) and
    S_adj((2m+1) dt) = p <x_{m+1}|y_m>, p = e^{2i(b-a)}. When in addition
    the pair is its own adjoint, x_0 = y_0 and x(s) = e^{2ia} K y(s), so
    S(t) = e^{-2ia} y(s)^T y(s') is bilinear and one state is evolved.
    Each identity was checked against mode="ED" on a J1-J2 chain, with a
    real H and with a Dzyaloshinskii-Moriya term, for adjoint and
    non-adjoint pairs (Sz Sz, Sy Sy and Sx Sy).

    Every state follows the rules of the one-run loops: the input norm is
    put back after each step, and a start takes the global subspace
    expansion before each of its first START_GSE_STEPS steps when a term
    of H skips a site and a bond of the start is below full, on the
    two-site and CBE steps (TDVP_GSE takes its own first), and goes on while
    a bond is closed (StartExpansion). The
    sketched operations of the call draw from one stream
    (sketchstream)."""
    from .groundstate import ground_state_on_session
    from .multioperatortk import canonical
    from .sketchstream import sketch_stream
    from .pyitensor.gse import warn_session_rejections
    ground_state_on_session(self) # free on a solved chain
    s = self._session
    s.set_sweep_params(self.maxm,self.nsweeps,self.cutoff,self.noise)
    s.set_verbose(self.verbose)
    s.set_mpomaxm(max(self.maxm,self.mpomaxm))
    nt = int(nt)
    ts = np.array([dt*k for k in range(nt)])
    with sketch_stream(self):
        S,Sa = _split_loop(self,pair,nt,dt,need_adjoint,canonical,
                None if delta is None else int(0.5/(abs(delta*dt))))
    if delta is not None: _warn_series_truncation(self)
    # v3 counts the expansions its certificate refused; "python" warns
    # inside the expansion
    warn_session_rejections(s,"TDVP" if self.tevol_method=="AUTO"
                            else self.tevol_method)
    out = [(ts,np.conjugate(S))]
    if need_adjoint: out.append((ts,np.conjugate(Sa)))
    return out


def _split_loop(self,pair,nt,dt,need_adjoint,canonical,mark=None):
    """(S, S_adj) of split_series, the second zero when not need_adjoint"""
    s = self._session
    h = self.hamiltonian
    A,B = pair[0],pair[1]
    gs = self.wf0.cpp_handle
    # E0 as the sessions' quench loops take it, the energy of the state
    e0 = (s.overlap_aMb(gs,h.to_terms(),gs)/s.overlap(gs,gs)).real
    Hop = s.build_operator((h - e0).to_terms())
    y0 = s.apply_operator(A.get_dagger().to_terms(),gs)
    x0 = s.apply_operator(B.to_terms(),gs) if need_adjoint else y0
    if (self.itensor_version=="python"
            and self.tevol_method in ("TDVP_CBE","TDVP_GSE")):
        # the one-site starts without the padding of set_pad_bonds, as
        # quench_tdvp_cbe and quench_tdvp_gse strip theirs at entry: a
        # padded start reads its bonds as full and skips the expansion,
        # and one-site TDVP fills the padded directions
        from .pyitensor.chain import _strip_bond_padding
        same = x0 is y0
        y0 = _strip_bond_padding(y0.copy())
        x0 = y0 if same else _strip_bond_padding(x0.copy())
    S = np.zeros(nt,dtype=np.complex128)
    Sa = np.zeros(nt,dtype=np.complex128)
    ny,nx = _mps_norm(s,y0),_mps_norm(s,x0)
    if not (ny > 0.0 and nx > 0.0): return S,Sa # B|GS> or A^dagger|GS> is 0
    advance = _split_stepper(self,Hop,dt,h)
    takes = _takes_start_expansion(self,h)
    def state(psi,norm0,sign):
        start = _quench_expansion(self,h,dt) if (takes and
                _below_full_bonds(self,psi)) else None
        st = _SplitState(psi,norm0,sign,start,[y0,x0])
        if mark is not None: st.mark = max(1,min(mark,K//2-1))
        states.append(st)
        return st
    py = px = None
    if canonical.conjugation_sign(h)==1:
        py = _conjugation_phase(s,y0)
        px = py if x0 is y0 else _conjugation_phase(s,x0)
    K = nt - 1 # the last index
    states = []
    def done():
        if mark is not None:
            self._series_truncation = _marked_truncation(self,states,dt)
        return S,Sa
    fwd = state(y0,ny,+1)
    if py is not None and px is not None and not need_adjoint:
        # one state: S(t_a + t_b) = e^{-2ia} y_a^T y_b
        c = np.conjugate(py)
        for m in range(K//2 + 1):
            ky = s.conjugate(fwd.psi)
            S[2*m] = c*s.overlap(ky,fwd.psi)
            if 2*m + 1 <= K:
                advance(fwd)
                S[2*m+1] = c*s.overlap(ky,fwd.psi)
        return done()
    bwd = state(x0,nx,-1)
    if py is not None and px is not None:
        # two states; the adjoint pair from their conjugates
        p = px/py
        for m in range(K//2 + 1):
            S[2*m] = s.overlap(bwd.psi,fwd.psi)
            Sa[2*m] = p*S[2*m]
            if 2*m + 1 <= K:
                y,x = fwd.psi,bwd.psi
                advance(fwd)
                advance(bwd)
                S[2*m+1] = s.overlap(x,fwd.psi)
                Sa[2*m+1] = p*s.overlap(bwd.psi,y)
        return done()
    # two states for the pair, and two more for the adjoint pair
    legs = [(fwd,bwd,S)]
    if need_adjoint:
        legs.append((state(x0,nx,+1),state(y0,ny,-1),Sa))
    for m in range(K//2 + 1):
        for f,b,T in legs:
            T[2*m] = s.overlap(b.psi,f.psi)
        if 2*m + 1 <= K:
            for f,b,T in legs:
                advance(f)
                T[2*m+1] = s.overlap(b.psi,f.psi)
                if 2*m + 2 <= K: advance(b)
    return done()


def _split_series_for(self,name,i,j,nt,dt,kwargs,delta=None):
    """split_series for the name= of dynamical_correlator, resolved as
    lehmann_density_from_one_sided resolves it, with evolution_dmrg_DC's
    checks: a misspelled keyword raises TypeError in str2MO, and so does a
    compiled operator."""
    check_tevol_method(self)
    kw = dict(kwargs)
    kw.pop("mode",None)
    kw.pop("restart",None) # evolution_dmrg_DC takes it and reads nothing
    pair = operatornames.str2MO(self,name,i=i,j=j)
    pair = operatornames.str2MO(self,pair,
            require_symbolic_for="submode='TD'",**kw)
    return split_series(self,pair,nt,dt,not _pair_is_self_adjoint(pair),delta)


# The time step of submode="TD" and "TDZ" when the caller gives none: the
# largest DEFAULT_DT/2^m with dt*reach <= REACH_PHASE, reach being
# excitation_reach, and dt*delta <= DELTA_PHASE. A given dt above
# REACH_WARN/reach is warned.
DEFAULT_DT = 0.1
REACH_PHASE = 1.0
# The damped series exp(-delta*t) has to be sampled too: the trapezoid sum
# is (dt*delta)^2/12 of the peak off, and the window of damping_periods
# holds damping_periods/(dt*delta) samples, which linear prediction needs.
# In the units of a hopping of 1 a delta of at most 0.5 keeps dt = 0.1.
DELTA_PHASE = 0.05
REACH_WARN = 1.5
# A reach above a threshold by less than this part of it keeps the longer
# step. One line at a round energy (a field of 10, 20 or 40) has a reach
# exactly on a threshold, where rounding or the truncation of a backend
# would otherwise put mode="ED" and DMRG on two time grids.
REACH_SLACK = 1e-3
# The applications of H - E0 that excitation_reach takes.
REACH_ORDER = 3
# The error of the two second-order integrators, "TEBD" (Trotter) and "MPO"
# (Taylor), in units of the peak: a line at energy R moves by about dt^2 R^3,
# which is c dt^2 R^3/delta of the peak, R the reach. Measured on Heisenberg,
# spinless, native Hubbard and transverse Ising chains of 4 to 8 sites
# against the exact sum (2026-12-24), c is 0.001 to 0.026 for TEBD and 0.016
# to 0.036 for MPO; on a Heisenberg chain of 36 sites it is 0.07 for TEBD.
# The default dt keeps this estimate below STEP_ERROR, and a given dt is
# warned above STEP_ERROR_WARN.
STEP_ERROR_COEFFICIENT = {"TEBD":0.07,"MPO":0.04}
STEP_ERROR = 1e-2
STEP_ERROR_WARN = 5e-2
# The Taylor step also grows a state at energy E above the ground state, by
# (E dt)^4/8 per step, and the truncation puts some weight at the top of the
# band. STEP_GROWTH bounds the exponent of that growth over the run for the
# default dt: exp(10) on a weight of 1e-6 is not seen. On the models above
# the curve was right up to about 20, which is where a given dt is warned.
STEP_GROWTH = 10.
STEP_GROWTH_WARN = 20.


def excitation_reach(self,pair,mode="DMRG",wf0=None,e0=None):
    """The energy scale R of the lines of a pair (A,B),
    R = (sum_n p_n D_n^(2k))^(1/2k) with k = REACH_ORDER, D_n = E_n - E0
    and p_n the weight of the eigenstate n in the normalized B|GS> less its
    elastic part |GS><GS|B|GS>, whose line at zero needs no resolution: the
    norm of (H-E0)^k B|GS> over the one of that vector, to the power 1/k.
    For a pair that is not its own adjoint it is the larger of the values
    of B|GS> and A^dagger|GS>.

    R is never above the highest line, and the weight above x times R is
    at most x^(-2k), so with dt*R <= 1 at most pi^(-6) = 1e-3 of the
    inelastic weight lies beyond pi/dt, where it would be folded back.
    Since GS is an eigenstate, (H-E0)^k B|GS> is the k-fold commutator of
    H with B on GS: only the terms of H near B enter, and R does not grow
    with the length of the chain. The terms that touch B are not enough:
    they miss a site that couples weakly to a wide band.

    A state that is not an eigenstate (set_gs(), wf0=) has no elastic
    line: the part of B|GS> along |GS> has lines too, those of <GS|e^{-iHt}|GS>.
    R is then the larger of the value above, taken on the rest of B|GS>,
    and the one of the whole B|GS>. On an eigenstate the second is never
    the larger. On DMRG it is taken for a state that is not a solve
    (groundstate.state_supplied).

    0 when B|GS> has no lines but the elastic one, and on DMRG when H or
    the pair have no terms, which the evolution itself refuses. An H set as
    an MPO is read by its terms, as the evolution does."""
    if mode!="ED" and not all(isinstance(o,multioperator.MultiOperator)
                  for o in [pair[0],pair[1],symbolic(self.hamiltonian)]):
        return 0.0
    ops = [pair[1]]
    if not _pair_is_self_adjoint(pair): ops.append(_dagger_operator(pair[0]))
    if mode=="ED":
        ed = self.get_ED_obj()
        if wf0 is None: wf0 = ed.get_gs_array()
        wf0 = np.asarray(getattr(wf0,"v",wf0)).reshape(-1)
        H = ed.get_hamiltonian()
        if e0 is None: e0 = np.vdot(wf0,H@wf0)/np.vdot(wf0,wf0)
        eigenstate = False # not known, and the general form costs little
        def start(o): return np.asarray(ed.get_operator(o)@wf0).reshape(-1)
        def step(v): return np.asarray(H@v).reshape(-1) - e0*v
        def dot(v,w): return complex(np.vdot(v,w))
    else:
        from .groundstate import state_supplied
        wf0 = self.get_gs()
        eigenstate = not state_supplied(self)
        Hop = self.toMPO(symbolic(self.hamiltonian) - self.e0)
        def start(o): return self.toMPO(o)*wf0
        def step(v): return Hop*v
        def dot(v,w): return complex(v.dot(w))
    def power(v): # (H-E0)^k v
        for _ in range(REACH_ORDER): v = step(v)
        return v
    def reach(num,norm): return (max(num,0.0)/norm)**(0.5/REACH_ORDER)
    gg = dot(wf0,wf0).real
    if not eigenstate:
        h = power(wf0)
        hh = dot(h,h).real
    out = 0.0
    for o in ops:
        # the size of o tells a B|GS> that vanishes from a small one
        size = sum(abs(t[0]) for t in getattr(o,"op",[]))
        v = start(o)
        full = dot(v,v).real
        c = dot(wf0,v)/gg
        n0 = full - abs(c)**2*gg # without the elastic line
        if not full > 1e-20*size**2: continue
        inelastic = n0 > max(1e-20*size**2,1e-8*full)
        if eigenstate and not inelastic: continue
        v = power(v)
        num = dot(v,v).real
        if not eigenstate:
            out = max(out,reach(num,full))
            # (H-E0)^k on the part of B|GS> orthogonal to |GS>
            num = num + abs(c)**2*hh - 2*(np.conj(c)*dot(h,v)).real
        if inelastic: out = max(out,reach(num,n0))
    return out


def step_integrator(self,submode,split=False,mode="DMRG"):
    """The integrator behind a real-time submode, "TEBD", "MPO" or "TDVP"
    (every method of its family, and the exact evolution of mode="ED"), for
    the choice of the time step. split: whether "TD" takes the split
    evolution."""
    if mode=="ED": return "TDVP"
    if self.itensor_version==2: return "MPO"
    if self.tevol_method=="MPO": return "MPO"
    if submode=="TDZ" or split: return "TDVP" # TEBD has no complex step
    if self.tevol_method=="TEBD": return "TEBD"
    if self.tevol_method=="AUTO" and not _skips_a_site(symbolic(
            self.hamiltonian)): return "TEBD"
    return "TDVP"


def _step_problem(self,integrator,reach,delta,periods):
    """A function (error,growth) of dt for the second-order integrators, see
    STEP_ERROR and STEP_GROWTH, or None for the others."""
    if integrator not in STEP_ERROR_COEFFICIENT or not delta: return None
    c,d = STEP_ERROR_COEFFICIENT[integrator],abs(delta)
    width = 0.0
    if integrator=="MPO":
        h = symbolic(self.hamiltonian)
        # two ground states; a non-Hermitian H has no band
        if hasattr(h,"to_terms") and self.is_hermitian(h):
            width = float(self.bandwidth(h))
    def problem(dt):
        dt = abs(dt)
        return c*dt**2*reach**3/d, periods/(d*dt)*(dt*width)**4/8.
    return problem


def time_step(self,name,i,j,dt,submode,delta=None,integrator="TDVP",
        periods=6,**kwargs):
    """(dt, reach) of a real-time submode, reach the excitation_reach of
    the pair. dt is as given, with a warning when it folds a visible part
    of the weight, or the default step: DEFAULT_DT where the reach is at
    most REACH_PHASE/DEFAULT_DT = 10 and delta at most
    DELTA_PHASE/DEFAULT_DT = 0.5, halved until both fit above that.
    Powers of two keep mode="ED" and every backend, whose reach differs by
    the truncation, on one time grid. For the integrators "TEBD" and "MPO"
    (step_integrator) it is halved further until their own error is small
    (STEP_ERROR, STEP_GROWTH), over a run of periods/delta. kwargs: mode,
    wf0 and e0 of excitation_reach."""
    pair = operatornames.str2MO(self,name,i=i,j=j)
    reach = excitation_reach(self,pair,**kwargs)
    if not np.isfinite(reach): reach = 0.0
    problem = _step_problem(self,integrator,reach,delta,periods)
    if dt is None:
        dt = DEFAULT_DT
        while (dt*reach > REACH_PHASE*(1.0+REACH_SLACK)
                or (delta is not None
                    and dt*abs(delta) > DELTA_PHASE*(1.0+REACH_SLACK))):
            dt = dt/2
        while problem is not None and (problem(dt)[0]>STEP_ERROR
                or problem(dt)[1]>STEP_GROWTH): dt = dt/2
    elif abs(dt)*reach > REACH_WARN:
        import warnings
        warnings.warn("submode=%r: dt=%.3g is too long for lines at energies "
                "of about %.3g. Lines above pi/dt=%.3g are folded to wrong "
                "frequencies, and the curve is cut to zero there. Use dt=%.2g "
                "or smaller, or leave dt out"
                %(submode,dt,reach,np.pi/abs(dt),REACH_PHASE/reach),
                RuntimeWarning,stacklevel=5) # the caller of the chain method
    elif problem is not None and (problem(dt)[0]>STEP_ERROR_WARN
            or problem(dt)[1]>STEP_GROWTH_WARN):
        import warnings
        warnings.warn("submode=%r: dt=%.3g is too long for the second-order "
                "step of the integrator %r, which moves the lines or grows "
                "states at the top of the band. Leave dt out, take a smaller "
                "one%s"%(submode,dt,integrator,"" if self.itensor_version==2
                    else ", or tevol_method='TDVP'"),
                RuntimeWarning,stacklevel=5)
    return dt,reach


@without_cbe_in_a_sector
def dynamical_correlator(self,window=[-1,10],es=None,dt=None,
        nt=None,factor=1,delta=5e-2,damping_periods=6,damping="exp",
        predict=True,lp_order=None,lp_extend_factor=10,
        lp_fit_start_fraction=0.5,lp_max_pole_radius=1.0,split=None,
        _series=None,**kwargs):
    """
    Compute a dynamical correlator from real-time evolution + Fourier
    transform (submode="TD", TDVP-backed for itensor_version=3).

    The raw finite-time correlator C(t) is windowed before the Fourier sum
    (`damping`, see `_fourier_transform_correlator`'s docstring for the
    available choices and the tradeoff between them). The default,
    `damping="exp"`, applies exp(-delta*t); this is what actually turns
    `delta` into a Lorentzian broadening of width `delta` in the resulting
    spectral function -- matching what `delta` means in the KPM/CVM
    submodes -- and lets the required total evolution time follow directly
    from the decay itself: `damping_periods`/delta e-foldings of exp(-delta*t)
    make the truncation error exp(-damping_periods) negligible (default 6
    -> ~0.25%), instead of the previous undamped 100/delta default, which
    had no explicit broadening mechanism and relied on brute-force long
    evolution (and the resulting rectangular-window ringing) to get a
    comparably resolved spectrum. This cuts the number of time steps -- and
    thus wall-clock cost, the dominant cost of this submode -- by more than
    an order of magnitude for the same `delta`, making it competitive with
    KPM. The Fourier sum is normalized as a Riemann sum (factor dtnew) to
    match the analytic Fourier-transform convention of the other submodes,
    replacing the previous ad hoc 1/sqrt(nt) scaling that was tied to the
    old undamped/long-time convention.

    predict=True (the default) additionally extrapolates C(t) via linear
    prediction before windowing (see `_fourier_transform_correlator`'s
    `predict=` kwarg and dynamicstk/linearprediction.py) -- confirmed
    empirically (see docs/td_dynamical_correlator_sharpening_plan.md) to
    give a measurably narrower, better-centered peak than plain `"exp"`
    damping alone, at no extra real-TDVP cost, which is why it is the
    default rather than opt-in; pass predict=False to recover the old
    behavior exactly. That comparison was made on the old frequency
    stage, and at the default time window (delta*T = damping_periods =
    6) most of the narrowing it saw was that stage's FFT grid, which
    prediction's tenfold longer series made ten times finer (see
    `_fourier_transform_correlator`). Re-measured on the same 4-site
    Heisenberg chain at delta=0.05: at the default window the line is at
    the exact width with or without prediction (FWHM 0.0975 on a 0.0025
    grid, as the exact density), and what prediction still buys there is
    accuracy, max|y - exact| 2.55e-03 -> 3.3e-06, by carrying the series
    past the e^-6 cut; where the window is short enough that truncation
    sets the width it also narrows the line, 0.2125 -> 0.0975 at nt=200
    (delta*T=1), 0.3875 -> 0.0975 at nt=100, and moves a displaced peak
    back onto the gap. `damping="exp"` (unchanged) stays the default taper
    -- pairing prediction with "gaussian" was checked too and came out
    *worse* (its wider intrinsic FWHM at fixed delta partly cancels
    prediction's own narrowing), so it is offered but not defaulted to.

    dt, the time step. The default None is 0.1 when the lines of the pair
    lie at energies up to about 10, and 0.1 over a power of two, below the
    inverse of their energy and below 0.05/delta, above that (time_step,
    excitation_reach), so that a Hamiltonian in large units is not sampled
    too coarsely. For tevol_method "TEBD" and "MPO", and on
    itensor_version=2, it is halved further until the error of the
    second-order step is small (STEP_ERROR). The
    number of steps nt follows from it. An nt given alone is kept, and the
    total time is then nt times the step chosen; a time that is too short
    for delta is warned (short_series_error). A given dt that is too
    long for the lines is warned.

    lp_order=None (default) auto-picks a safe AR order
    (`min(20, max(4, nt//10))`) so this stays robust even if `nt` ends up
    small (e.g. from an unusually large `delta` or an explicit small
    `nt`), rather than risking linear_predict_extend's own order-vs-length
    ValueError at the previous fixed default of 20.

    split, the route of the time series. The default None computes the
    series of evolution_dmrg_DC from two states, e^{-i(H-E0)t/2}
    A^dagger|GS> evolved forward and e^{+i(H-E0)t/2} B|GS> evolved
    backward, each to half of t, whose overlap is the overlap the one-run
    route takes at t (split_series), wherever this applies: itensor_version=3
    and "python", a Hermitian H with terms, and tevol_method "TDVP",
    "AUTO", "TDVP_CBE" or "TDVP_GSE". AUTO is two-site TDVP there: TEBD,
    which AUTO takes on a nearest-neighbour chain in the one-run route,
    has no per-step form. Elsewhere (TEBD, MPO, v2, julia_live, an H set
    without terms) the default runs the one-run route silently, and
    split=True runs it with a warning naming the reason. split=False is
    the one-run route, evolution_dmrg_DC, which evolves A^dagger|GS> to
    the full time. On mode="ED" the series is exact and split has no
    effect. Each split state needs the bond dimension of half the time,
    and a pair of a real H takes half the steps, so the split is about
    twice as fast. It is the default since 2026-12-19, the author's pick
    on the measurement of docs/development.md (the section on the split
    evolution): at maxm 16 to 32 it was as accurate as the one-run route
    or closer to the reference in most cells, but on the interleaved
    Hubbard chain at small maxm (maxm 8 on 6 orbitals, 16 on 12) and in
    one cell where linear prediction amplifies its late-time error the
    one-run route was closer, and there split=False is the better choice.

    _series, of dynamical_correlators(), is the list of the series of the
    pair and of its adjoint pair on the grid of dt and nt, already evolved.
    """
    self.get_gs() # get the ground state
    name = kwargs.pop("name","XX")
    # i/j are the sites of a string name, and lehmann_density_from_one_sided
    # is where the name is resolved, so they go there and nowhere else.
    # Only these two are popped: every other keyword rides on into
    # evolution_DC, and on the DMRG side into str2MO, which is what makes a
    # misspelled one raise TypeError instead of being ignored.
    i,j = kwargs.pop("i",0),kwargs.pop("j",0)
    mode = kwargs.get("mode","DMRG")
    if mode=="DMRG":
        # the terms of a toMPO() pair: _split_series_for and
        # lehmann_density_from_one_sided have to agree on whether the pair is
        # its own adjoint, which the MPOs alone do not show
        name = operatornames.str2MO(self,name,i=i,j=j,
                                    require_symbolic_for="submode='TD'")
    # the state of mode="ED", which edtk/dynamics.py hands over; the adjoint
    # run and the split share the one dt and nt fixed here
    state = {k:kwargs[k] for k in ("wf0","e0") if mode=="ED" and k in kwargs}
    use_split = _series is None and split_applies(self,split,mode)
    if _series is None:
        dt,_reach = time_step(self,name,i,j,dt,"TD",delta=delta,mode=mode,
            integrator=step_integrator(self,"TD",use_split,mode),
            periods=damping_periods,**state)
    if nt is None: nt=int(damping_periods/delta/dt)
    def order(n): return min(20,max(4,n//10)) if lp_order is None else lp_order
    errors = [] # of the end of each series, in units of the peak
    def curve(ts,cs):
        return _fourier_transform_correlator(ts,cs,dt,es=es,window=window,
                delta=delta,factor=factor,damping=damping,predict=predict,
                lp_order=order(len(ts)),lp_extend_factor=lp_extend_factor,
                lp_fit_start_fraction=lp_fit_start_fraction,
                lp_max_pole_radius=lp_max_pole_radius)
    def fourier(ts,cs):
        out = curve(ts,cs)
        errors.append(short_series_error(ts,cs,out[1],delta,damping,predict,
                                         lambda t,c: curve(t,c)[1]))
        return out
    if _series is not None:
        def transform(pair):
            return fourier(*_series.pop(0))
    elif use_split:
        # the series of the pair, and of the adjoint pair when the pair is
        # not provably its own adjoint, from one split evolution (see
        # split_series); lehmann_density_from_one_sided asks for them in
        # that order, with the same test of self-adjointness
        series = _split_series_for(self,name,i,j,nt,dt,kwargs,delta)
        def transform(pair):
            return fourier(*series.pop(0))
    else:
        def transform(pair):
            (ts,cs) = evolution_DC(self,dt=dt,nt=nt,name=pair,_check=False,
                                   **kwargs)
            return fourier(ts,cs)
    # one evolution for a pair whose adjoint is itself, two otherwise --
    # see lehmann_density_from_one_sided for the identity and what this
    # used to return instead
    out = lehmann_density_from_one_sided(self,name,transform,i=i,j=j)
    warn_short_series("submode='TD'",max(errors,default=0.0),nt,dt,delta,stacklevel=4)
    return out


def one_evolution_applies(self,pairs):
    """Whether dynamical_correlators() takes these pairs: the state of a
    Hermitian H on v3 or "python", by the steps of the split evolution"""
    from . import sectorpair
    return (self.itensor_version in (3,"python") and split_applies(self)
            and all(isinstance(symbolic(x),multioperator.MultiOperator)
                    for p in pairs for x in p)
            and not any(sectorpair.changes_charge(self,p) for p in pairs))


@without_cbe_in_a_sector
def dynamical_correlators(self,pairs,delta=5e-2,dt=None,nt=None,
        damping_periods=6,**kwargs):
    """The curves of dynamical_correlator() for a list of pairs. The pairs
    (A_1,B), (A_2,B), ... with one operator B are read along one evolution
    of B|GS>, <GS|A_k e^{i(H-E0)t} B|GS>, and along one backwards in time,
    which a real H and real states do not need. A profile or S(q,w) over the
    sites of a chain then takes one or two runs for all of them."""
    self.get_gs()
    pairs = [[symbolic(x) for x in p] for p in pairs]
    groups = [] # (B, the pairs with it)
    for k,(A,B) in enumerate(pairs):
        for g in groups:
            if g[0] is B or (g[0]-B).is_zero():
                g[1].append(k)
                break
        else: groups.append((B,[k]))
    out = [None]*len(pairs)
    for B,ks in groups:
        if len(ks)==1:
            out[ks[0]] = dynamical_correlator(self,name=pairs[ks[0]],
                    delta=delta,dt=dt,nt=nt,damping_periods=damping_periods,
                    **kwargs)
            continue
        step,_reach = time_step(self,[B.get_dagger(),B],0,0,dt,"TD",
                delta=delta,integrator="TDVP",periods=damping_periods)
        n = int(damping_periods/delta/step) if nt is None else int(nt)
        series = _one_state_series(self,[pairs[k][0] for k in ks],B,n,step,
                max(1,min(n-2,int(1./(delta*step)))))
        for k,x in zip(ks,series):
            out[k] = dynamical_correlator(self,name=pairs[k],delta=delta,
                    dt=step,nt=n,damping_periods=damping_periods,
                    _series=x,**kwargs)
    return out


def _one_state_series(self,As,B,nt,dt,mark):
    """[[(ts,C_k),(ts,D_k)] for A_k in As], C_k(t) = <GS|A_k e^{i(H-E0)t}
    B|GS> and D_k that of the adjoint pair (B^dagger,A_k^dagger), which is
    conj(C_k(-t)). mark is the step where the truncation is checked"""
    from .groundstate import ground_state_on_session
    from .multioperatortk import canonical
    from .pyitensor.gse import warn_session_rejections
    ground_state_on_session(self)
    s,h = self._session,self.hamiltonian
    s.set_sweep_params(self.maxm,self.nsweeps,self.cutoff,self.noise)
    s.set_mpomaxm(max(self.maxm,self.mpomaxm))
    gs = self.wf0.cpp_handle
    e0 = (s.overlap_aMb(gs,h.to_terms(),gs)/s.overlap(gs,gs)).real
    Hop = s.build_operator((h - e0).to_terms())
    x0 = s.apply_operator(B.to_terms(),gs)
    bras = [s.apply_operator(A.get_dagger().to_terms(),gs) for A in As]
    if (self.itensor_version=="python"
            and self.tevol_method in ("TDVP_CBE","TDVP_GSE")):
        from .pyitensor.chain import _strip_bond_padding
        x0 = _strip_bond_padding(x0.copy())
    ts,norm0 = dt*np.arange(nt),_mps_norm(s,x0)
    C = np.zeros((2,len(As),nt),dtype=np.complex128)
    live = [k for k,b in enumerate(bras) if norm0 > 0. and _mps_norm(s,b)>0.]
    advance = _split_stepper(self,Hop,dt,h)
    phases = None # of the real states of a real H
    states = []
    if canonical.conjugation_sign(h)==1:
        px = _conjugation_phase(s,x0) if live else None
        phases = [_conjugation_phase(s,bras[k]) for k in live]
        if px is None or any(p is None for p in phases): phases = None
    for run,sign in enumerate((-1,) if phases is not None else (-1,+1)):
        if not live: break
        start = _quench_expansion(self,h,dt) if (
                _takes_start_expansion(self,h)
                and _below_full_bonds(self,x0)) else None
        st = _SplitState(x0,norm0,sign,start,[bras[k] for k in live])
        st.mark = mark
        states.append(st)
        for m in range(nt):
            for k in live: C[run,k,m] = s.overlap(bras[k],st.psi)
            if m+1<nt: advance(st)
    if phases is not None:
        for k,p in zip(live,phases): C[1,k] = np.conjugate(px/p)*C[0,k]
    else: C[1] = np.conjugate(C[1])
    self._series_truncation = _marked_truncation(self,states,dt)
    _warn_series_truncation(self)
    warn_session_rejections(s,self.tevol_method)
    return [[(ts,C[0,k]),(ts,C[1,k])] for k in range(len(As))]


def _damping_window(ts,delta,damping="exp"):
    """
    Time-domain taper applied to C(t) before the Fourier sum, selecting the
    lineshape/tail behavior of the resulting spectral function -- the
    time-domain analogue of `algebra/kpm.py`'s
    `kernel="jackson"/"lorentz"/"plain"` choice for the KPM submode.

    `delta` keeps the same "characteristic broadening width" meaning
    across all choices (matching KPM/CVM's own `delta`), but the shape of
    the resulting line differs:

    - "exp" (default, unchanged behavior): exp(-delta*t), the previous
      hardcoded choice. Exact Lorentzian broadening in frequency space,
      i.e. a `1/(omega-omega0)**2` algebraic tail -- this is the "long
      tail" reported for submode="TD" vs KPM's default Jackson-kernel
      reconstruction, which decays much faster away from a peak (see
      Weisse, Wellein, Alvermann & Fehske, Rev. Mod. Phys. 78, 275 (2006),
      and `algebra/kpm.py::jackson_kernel`).
    - "gaussian": exp(-(delta*t)**2/2), a Gaussian taper. Its Fourier
      transform is itself a Gaussian, decaying as exp(-omega**2) --
      dramatically faster far from the peak than the Lorentzian's
      algebraic 1/omega**2 tail -- at the cost of the usual Lorentzian-
      vs-Gaussian lineshape tradeoff: at the same `delta`, the Gaussian's
      FWHM (2*sqrt(2*ln(2))*delta ~ 2.35*delta) is actually slightly
      *wider* than the Lorentzian's (2*delta), i.e. the peak itself looks
      marginally broader/shorter even as the far tail is suppressed by
      orders of magnitude. Standard NMR/spectroscopy apodization choice;
      also offered by TeNPy's SpectralSimulation
      ("gaussian windowing", GPL-3.0, same license as this project;
      https://tenpy.readthedocs.io/en/v1.0.2/reference/tenpy.simulations.time_evolution.SpectralSimulation.html).
    - "parzen": the Parzen window, a smooth taper that goes to zero (with
      vanishing derivative) exactly at the truncation time `Tmax=max(ts)`,
      independent of `delta`'s decay rate. This targets a different
      artifact than the peak-broadening tradeoff above: the Gibbs ringing
      from abruptly truncating C(t) at a finite Tmax (the implicit
      rectangular window every choice here still has, since the Fourier sum only
      ever sees `ts` up to Tmax) -- a taper that is exactly zero at both
      ends removes that discontinuity. Reported in the windowed-FT
      literature for real-time tensor-network correlators as the
      standard fix for that specific artifact, independent of the choice
      above (see docs/td_dynamical_correlator_sharpening_plan.md for the
      literature pointers). Still combined multiplicatively with "exp"'s
      exp(-delta*t) so `delta` keeps controlling the overall resolution.
    """
    if damping=="exp":
        return np.exp(-delta*ts)
    elif damping=="gaussian":
        return np.exp(-0.5*(delta*ts)**2)
    elif damping=="parzen":
        tmax = np.max(ts)
        if tmax<=0: return np.ones_like(ts)
        x = ts/tmax # in [0,1]
        w = np.where(x<=0.5,
                1.-6.*x**2*(1.-x),
                2.*(1.-x)**3)
        return w*np.exp(-delta*ts)
    else:
        raise ValueError("Unknown damping: "+str(damping))


# A curve is warned when the times after the end of its series change it by
# more than SHORT_SERIES_TOL of its peak (short_series_error). A series that
# ends where the damping window is below WINDOW_TAIL is not checked, with and
# without linear prediction; the default damping_periods = 6 ends at 2.5e-3.
SHORT_SERIES_TOL = 5e-2
WINDOW_TAIL = {True:5e-2,False:1e-2}


def short_series_error(ts,cs,y,delta,damping,predict,transform):
    """An estimate, in units of the peak, of the error of the curve y from
    the times after the last one of (ts,cs), 0 when the damping has already
    ended the series; y = transform(ts,cs). With linear prediction it is how
    far the curve moves when the last 40 percent of the times are left out;
    without, the part of the damped transform beyond the last time.
    On 400 random sets of 1 to 60 lines with delta*T of 0.3 to 4.5, all but
    7 of the 119 predicted curves more than 5e-2 off were seen, and 13 of the
    201 below 1.7e-2 were too; without prediction the error is the tail of
    the damping itself. The "parzen" window is zero at the last time of any
    series, so what counts there is its exp(-delta*t)."""
    if delta==0: return 0.0 # no width is asked for, so no time is too short
    tail = float(_damping_window(ts,delta,
                 damping="exp" if damping=="parzen" else damping)[-1])
    peak = np.max(np.abs(y),initial=0.0)
    if tail<=WINDOW_TAIL[bool(predict)] or not peak>0.0: return 0.0
    if predict:
        m = int(0.6*len(ts))
        try: return float(np.max(np.abs(y-transform(ts[:m],cs[:m])))/peak)
        except ValueError: return tail # too short for the prediction
    last = np.abs(cs[-max(1,len(cs)//5):])
    return float(tail*np.sqrt(np.mean(last**2))/(np.pi*abs(delta)*peak))


def warn_short_series(submode,error,nt,dt,delta,stacklevel,cure=
        ", or leave nt, tmax and damping_periods at their defaults"):
    """Warn when error, of short_series_error, is above SHORT_SERIES_TOL.
    cure is what to do besides a larger nt."""
    if not error>SHORT_SERIES_TOL: return
    import warnings
    warnings.warn("%s: the %d steps of dt=%.3g end at the time %.3g, "
            "which is too short for delta=%.3g: the times left out change the "
            "curve by about %.1g of its peak. Take nt=%d or more%s"
            %(submode,nt,dt,nt*dt,delta,error,int(np.ceil(6./abs(delta*dt))),
              cure),
            RuntimeWarning,stacklevel=stacklevel+1)


# Upper bound on the number of entries of the exp(-i w t) block the direct
# frequency evaluation below builds at once (2**21 complex entries is 32
# MB); the requested frequencies are taken in chunks of that size, so the
# memory stays bounded whatever len(es)*len(ts) is.
_DIRECT_FT_MAX_ELEMENTS = 2**21


# The degree of the spline of factor > 1.
SPLINE_DEGREE = 7


def _damped_sum_at(cs,dtnew,es):
    """(dtnew/pi) sum_k cs[k] exp(-i w k dtnew), evaluated at every w in
    `es`, chunked over `es`. The time origin is the first sample, k=0,
    which is the phase the FFT puts on sample k, so at a frequency on the
    FFT grid the two agree to rounding. Outside the band the FFT covers,
    [min(fftfreq), max(fftfreq)], the result is 0, as the interpolation
    of the FFT returned there: out of band the sum only repeats an
    in-band frequency (aliasing), it carries no new information."""
    es_arr = np.asarray(es,dtype=float)
    ws = es_arr.reshape(-1)
    tt = dtnew*np.arange(len(cs))
    gr = np.zeros(len(ws),dtype=np.complex128)
    rows = max(1,_DIRECT_FT_MAX_ELEMENTS//max(1,len(tt)))
    for s in range(0,len(ws),rows):
        gr[s:s+rows] = np.exp(-1j*np.outer(ws[s:s+rows],tt))@cs
    gr = gr*dtnew/np.pi
    n = len(cs)
    wmin = -(n//2)*2.*np.pi/(n*dtnew)
    wmax = ((n-1)//2)*2.*np.pi/(n*dtnew)
    gr[(ws<wmin) | (ws>wmax)] = 0.0
    return gr.reshape(es_arr.shape)


def covering_factor(nt,dt,es,factor=1,largest=32):
    """The smallest oversampling, at least `factor` and at most `largest`,
    with which `_damped_sum_at` of nt samples reaches every frequency of es."""
    top = np.max(np.abs(np.asarray(es,dtype=float)),initial=0.0)
    def edge(f):
        n = (nt-1)*f+1 if f!=1 else nt
        return ((n-1)//2)*2.*np.pi*f/(n*abs(dt))
    if nt>1:
        while edge(factor)<top and factor<largest: factor += 1
    return factor


def _fourier_transform_correlator(ts,cs,dt,es=None,window=[-1,10],
        delta=5e-2,factor=1,damping="exp",predict=False,lp_order=20,
        lp_extend_factor=10,lp_fit_start_fraction=0.5,
        lp_max_pole_radius=1.0,_evaluation="direct"):
    """
    Shared time-domain -> frequency-domain tail: optional linear-
    prediction extrapolation (`predict`), a damping/window taper (see
    `_damping_window`'s docstring for the available choices and the
    tradeoff between them), an optional resampling of the damped series on
    a grid `factor` times finer (a spline of degree SPLINE_DEGREE, of
    spacing exactly dt/factor), and the trapezoid sum of the damped series
    evaluated at each requested frequency in `es`. Factored out of
    dynamical_correlator (submode "TD") so other time-domain submodes
    (e.g. "TDZ", see tdz.py) and `sxt_to_skomega` (per k-point) can reuse
    it unchanged instead of duplicating the Fourier/windowing/extrapolation
    convention.

    predict=True runs `dynamicstk.linearprediction.linear_predict_extend`
    on the raw `(ts,cs)` first, extending the effective simulated time
    well beyond what was actually evolved -- done here, before damping,
    so the (now much longer) extrapolated series is what the damping
    window and the Fourier sum actually see (see
    docs/td_dynamical_correlator_sharpening_plan.md). `lp_order`/
    `lp_extend_factor`/`lp_fit_start_fraction`/`lp_max_pole_radius` are
    passed straight through to `linear_predict_extend` -- see its own
    docstring.

    How the frequencies are evaluated. The sum used to be taken with an
    FFT, i.e. only on the grid of spacing 2*pi/(nt*dt), and then
    interpolated linearly onto `es`. At the default time window that
    spacing is 2*pi*delta/damping_periods, 1.05*delta at
    damping_periods=6, so a Lorentzian of half-width delta was sampled
    about once per delta and the interpolation between samples was the
    dominant error of every predict=False spectrum: on the 2026-09
    audit's seeded 4-site complex-hopping chain (A=Cdag_0, B=C_2,
    delta=0.4, dt=0.1, exact peak 0.2313) it was 3.31e-02 for TDZ at its
    defaults and for TD at predict=False alike, on DMRG and on ED, an
    error the records had attributed to TDZ's complex-time contour, whose
    own share is 1e-06 (2026-09-24 audit, finding 7). The trapezoid sum
    is now evaluated at each requested frequency directly
    (`_damped_sum_at`), which at a frequency on the old grid gives the
    FFT's value to rounding and in between gives the sum itself, so the
    error left is the one set by the finite time window and the method:
    5.4e-04 on that chain for TDZ and TD at predict=False, and 3.2e-05
    for TD at its default predict=True, which went through the same
    interpolation on a grid ten times finer (2.57e-04 before).

    `_evaluation="fft"` keeps the old FFT-plus-interpolation stage as a
    reference, and no production route calls it any more: its one test
    (tests/test_audit_2026_09_24_realtime.py::
    test_direct_evaluation_is_the_fft_on_its_own_grid) checks the direct
    sum against it on the FFT's own grid. The infinite-chain
    `sxt_to_skomega` was the last caller, deferred on the grounds that the
    direct sum was unmeasured at the short windows its defaults give; the
    deferral did not depend on the window, so a caller who converged it
    (delta*T = 6) still got the interpolation, 2.1e-01 of the peak off
    the exact damped transform of a single-magnon series with peak
    heights down to 0.79 of exact, where the direct sum is 2.5e-04 off
    it and equals the closed-form damped trapezoid sum to 1e-13
    (2026-09-24b audit, finding 7). At the short windows (delta*T of 1
    and below) neither stage is converged, and what that regime needs is
    a longer `nt`, not a different frequency stage.
    """
    if predict:
        from .dynamicstk.linearprediction import linear_predict_extend
        ts,cs = linear_predict_extend(ts,cs,order=lp_order,
                extend_factor=lp_extend_factor,
                fit_start_fraction=lp_fit_start_fraction,
                max_pole_radius=lp_max_pole_radius)
    cs = cs*_damping_window(ts,delta,damping=damping) # damping/window taper
    if factor!=1 and len(ts)>1:
        # (len(ts)-1)*factor intervals, so that their length is dt/factor;
        # a spline of degree k damps a line at w by about (w*dt/2 pi)^(k+1).
        # At w*dt = 1, 1.5 and 2 the peak loses 2e-5, 4e-4 and 2e-3 at k = 7,
        # and 2e-3, 1e-2 and 5e-2 at k = 3; above 7 it rings near w*dt = pi
        from scipy.interpolate import make_interp_spline # here: slow to import
        tnew = np.linspace(np.min(ts),np.max(ts),(len(ts)-1)*factor+1)
        k = min(SPLINE_DEGREE,len(ts)-1)
        k = k if k%2==1 else k-1 # the end conditions of an odd degree
        cs = make_interp_spline(ts,np.asarray(cs,dtype=complex),k=k)(tnew)
    dtnew = dt/factor
    # Trapezoidal, not rectangular: giving the t=0 sample its full weight
    # dtnew (as a plain Riemann sum does) leaves a real, frequency-
    # independent offset Re C(0)*dtnew/2 across the whole spectrum --
    # measured at exactly that value for dt=0.1/0.05/0.025 on a 4-site
    # Heisenberg chain. The tail sample is halved for the same reason;
    # after damping it is ~0 anyway, so that half costs nothing.
    cs = cs.copy()
    cs[0] = cs[0]*0.5
    cs[-1] = cs[-1]*0.5
    # do the fourier transform. The 1/pi is what makes the two-sided
    # combination in lehmann_density_from_one_sided come out with the
    # 1/(2*pi) of the house convention, the complex Lehmann density C_AB
    # (dynamics.py's module docstring), whose sum rule int C_AB dw = <A B>
    # every other submode satisfies. It used to be missing, and "TD" (and
    # "TDZ", which shares this tail) came out a factor of pi too large --
    # 1.284 against an exact 0.250 on a 4-site chain. Uniform in w, so no
    # peak position or width ever moved and nothing in tests/ could see
    # it; it showed up only when the absolute weight was integrated.
    if es is None:
        es = np.linspace(window[0],window[1],800)
    if _evaluation=="direct": # the sum itself at each es, see the docstring
        return (es,_damped_sum_at(cs,dtnew,es))
    if _evaluation!="fft":
        raise ValueError("Unknown _evaluation: "+repr(_evaluation))
    from scipy.interpolate import interp1d # here: 0.3 s to import
    ss = np.fft.fft(cs)*dtnew/np.pi # fourier transform (trapezoid + 1/pi)
    ws = np.fft.fftfreq(len(cs),d=dtnew)*2.*np.pi # fourier frequencies
    fr = interp1d(ws,ss.real,fill_value=0.0,bounds_error=False)
    fi = interp1d(ws,ss.imag,fill_value=0.0,bounds_error=False)
    gr = fr(es)+ 1j*fi(es) # advanced
    ga = np.conjugate(gr) # retarded
#    gp = fr(es) - fr(-es) + 1j*fi(es) + 1j*fi(-es)
    return (es,gr)


def sxt_to_skomega(ts,xs,S,dt,ks=None,es=None,window=[-1,10],
        delta=5e-2,factor=1,damping="exp",predict=False,lp_order=20,
        lp_extend_factor=10,lp_fit_start_fraction=0.5,
        lp_max_pole_radius=1.0):
    """S(k,omega) from a real-space/real-time correlator S(x,t) (`S`
    shaped `(len(ts),len(xs))`): a spatial DFT
    (`S(k,t)=sum_x e^{-ikx}S(x,t)`) followed by `_fourier_transform_correlator`
    -- factored out so every real-time-evolution-based dynamical-correlator
    submode that produces an `S(x,t)` array reduces it to `S(k,omega)` the
    same way, instead of duplicating this loop per submode/backend (this
    was previously inlined separately in both
    `pyitensor.idmrg_window.dynamical_correlator_komega` and
    `infinitechain.py`'s own `itensor_version=3` dispatch for
    `td_dynamical_correlator` -- confirmed via code review to be exact
    duplicates, now unified here so a future fix to this reduction can't
    silently apply to only one of them).

    `ks` defaults to 200 points in `[-pi,pi]` (the first Brillouin zone,
    since `x` is measured in physical sites); `es`/`window`/`delta`/
    `factor`/`damping`/`predict`/`lp_*` are passed straight through to
    `_fourier_transform_correlator` (applied independently per k-point)
    -- see its own docstring. Returns `(ks, es, Skw)`, `Skw` shaped
    `(len(ks), len(es))`.

    The sign of the frequency. `S(x,t)` comes in as the infinite-window
    routes produce it, `<psi|A_x e^{-i(H-E_0)t} B_0|psi> = sum_n M_n(x)
    e^{-i D_n t}`, and the momentum series is conjugated after the
    spatial sum, `conj(S(k,t))`, before the time transform. That is the
    step the finite TD route takes at the end of evolution_dmrg_DC, which
    returns `sum_n M_n e^{+i D_n t}`, and it is what puts the lines at
    omega = +D_n, D_n = E_n - E_0 > 0, as on every finite route and in
    dynamics.py's house convention. Without it every infinite-chain
    S(k,omega), on both backends, came out mirrored, with the lines at
    -D_n and mostly below the default window: on the transverse-field
    paramagnet 1.4*Sz + Sx*Sx with A = B = Sx, the magnon at k=pi, where
    eps = 0.9, peaked at omega = -1.045 with 0.928 of its weight below
    zero (2026-09-24b audit, finding 8). The conjugation goes after the
    sum and not on each x series before it: that would be the transform
    of the conjugate at -k, which only a parity-symmetric model cannot
    tell apart, and on a chiral free-fermion ring it puts the occupied
    band at the wrong k.

    What comes back is still the one-sided transform, not the two-sided
    density `lehmann_density_from_one_sided` assembles for submode="TD",
    since this reduction never sees the operator pair. Its real part is
    the house density `sum_n W_n(k) delta/(pi((omega-D_n)^2+delta^2))`,
    `W_n(k) = sum_x e^{-ikx} M_n(x)`, whenever the weights `W_n(k)` are
    real, which a pair with `A_x = B_x^dagger` guarantees on a
    translation-invariant state when `xs` is symmetric about 0 (the
    default `x_values` of both routes) or runs over a full period; on a
    one-sided or ragged `xs` they are complex even for such a pair. Its
    imaginary part is the dispersive term the density does not have.

    The frequency stage is the direct per-frequency sum, the same as on
    every finite route. It used to be hard-wired to the FFT-plus-
    interpolation stage, whatever `nt` the caller gave, which at a
    converged window (delta*T = 6) is 2.1e-01 of the peak off exact on a
    single-magnon series, see `_fourier_transform_correlator`'s docstring
    (2026-09-24b audit, finding 7).

    A total time too short for delta is warned as in submode="TD"
    (short_series_error), against the highest peak of the map: at the
    default dt=0.1, nt=200 of td_dynamical_correlator and delta=0.05,
    delta*T = 1, a line has 0.63 of its height."""
    if ks is None:
        ks = np.linspace(-np.pi,np.pi,200)
    ks = np.asarray(ks)
    xs = np.asarray(xs)

    Skw = None
    es_out = es
    peak,short = 0.0,0.0
    for ik,k in enumerate(ks):
        phase = np.exp(-1j*k*xs)
        # conjugate after the spatial sum, see the docstring
        Skt = np.conj(S@phase)
        es_k,gk = _fourier_transform_correlator(ts,Skt,dt,es=es_out,
                                                  window=window,delta=delta,
                                                  factor=factor,damping=damping,
                                                  predict=predict,lp_order=lp_order,
                                                  lp_extend_factor=lp_extend_factor,
                                                  lp_fit_start_fraction=lp_fit_start_fraction,
                                                  lp_max_pole_radius=lp_max_pole_radius)
        if Skw is None:
            es_out = es_k
            Skw = np.zeros((len(ks),len(es_k)),dtype=complex)
        Skw[ik] = gk
        top = np.max(np.abs(gk),initial=0.0)
        peak = max(peak,top)
        short = max(short,top*short_series_error(ts,Skt,gk,delta,damping,
                predict,lambda t,c: _fourier_transform_correlator(t,c,dt,
                    es=es_out,window=window,delta=delta,factor=factor,
                    damping=damping,predict=predict,lp_order=lp_order,
                    lp_extend_factor=lp_extend_factor,
                    lp_fit_start_fraction=lp_fit_start_fraction,
                    lp_max_pole_radius=lp_max_pole_radius)[1]))
    if peak>0.0:
        from .taskdmrg import _caller_stacklevel
        warn_short_series("S(k,omega)",short/peak,len(ts),dt,delta,
                stacklevel=_caller_stacklevel(),cure=", with an n_window "
                "that holds the longer time, or a larger delta")
    return ks,es_out,Skw



def generic_evolution(H,wf,normalize=True,dt=1e-2,nt=100,A=None):
    """Perform a time evolution and project onto itself,
    assuming U = e^tH """
    wf0 = wf.copy() # copy wavefunction
    wf1 = wf.copy() # copy wavefunction
    out = []
    for i in range(int(nt)): # loop
        wf1 = wf1 + dt*H*wf1
        if normalize:  wf1 = wf1*(1./np.sqrt(wf1.dot(wf1)))
  #      out.append(wf0.dot(wf1)) # compute
        out.append(wf1.dot(A*wf1)) # compute
        print(i)
    return np.array(range(int(nt)))*dt,np.array(out) # retunr result



