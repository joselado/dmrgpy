from __future__ import print_function
import numpy as np
from . import multioperator
from . import operatornames
from .algebra import kpm





from .algebra.kpm import generate_profile
from .mpsalgebra import push_compress_method


# The truncation check of the accelerated recursion: the largest
# |<vi|a_k> - mu_k|/mu_0 (kpm_doubling_gap) above which the spectrum warns
# naming kpmmaxm.
KPM_DOUBLING_TOL = 1e-3


def kpm_bond_dimension(self):
    """The bond dimension of the KPM Chebyshev vectors: chain.kpmmaxm, or
    when it is None (the default) the chain's maxm at the time of the
    call, so that a script that raises maxm also raises it. The vectors
    T_n(H)A|GS> carry more entanglement than the ground state, so a long
    chain can need more (2 to 18% off the peak at maxm=30 on 24 to 40
    sites, 0.2 to 2% at the default maxm=64, .claude/rules/dynamics.md); the doubling check of the
    accelerated recursion (check_kpm_truncation) warns naming kpmmaxm
    then. Every reader goes through here."""
    m = self.kpmmaxm
    return int(self.maxm if m is None else m)


def check_kpm_truncation(self,gap):
    """Warn naming kpmmaxm when the truncation of the Chebyshev vectors
    limits the moments: gap is kpm_doubling_gap of the session, the
    largest difference between <vi|a_k> and the moment mu_k of the
    doubling formula relative to mu_0, which is zero for exact vectors.
    The recursion of two different vectors reads it on the
    autocorrelator of the vector it applies H to (pyitensor.chain.PairGap),
    whose vectors are the same. None or a negative gap is not judged."""
    if gap is None or gap<0.0 or not np.isfinite(gap): return
    if gap>KPM_DOUBLING_TOL:
        import warnings
        warnings.warn("KPM: the Chebyshev vectors are truncated at "
            "kpmmaxm=%d, and the moments carry an error of %.2e of the "
            "total weight (the direct and the doubled moments differ by "
            "that much, above %.0e); the spectrum is not converged, raise "
            "kpmmaxm" % (kpm_bond_dimension(self),gap,KPM_DOUBLING_TOL),
            RuntimeWarning,stacklevel=4)


def check_kpm_first_moments(self,mus,exact,bound):
    """Warn naming kpmmaxm when the first two moments of a recursion are
    not the exact ones. exact is (mu_0, mu_1) from the vectors applied
    with nothing truncated and the MPO bracket of the expanded operator,
    and bound is ||vi|| ||vj|| of those vectors. The doubling check
    cannot see a recursion that the truncation closes on the moments of a
    single delta function, mu_k = mu_0 T_k(mu_1/mu_0): the doubling
    identity then holds exactly. This happened on v3 at kpmmaxm 2 and 3
    on XX and Heisenberg chains of 10 sites, gap 1e-14 and the spectrum
    1.5 to 1.95 of its peak off ED, while mu_1/mu_0 was -0.356 against an
    exact -0.412 (2026-12-10 hole hunt). The tolerance is the doubling
    check's, KPM_DOUBLING_TOL of the bound; there is no floor on kpmmaxm."""
    if bound is None or not bound>0.0 or len(mus)<2: return None
    gap = max(abs(complex(mus[0])-exact[0]),abs(complex(mus[1])-exact[1]))
    gap = float(gap/bound)
    if not np.isfinite(gap): return gap
    if gap>KPM_DOUBLING_TOL:
        import warnings
        warnings.warn("KPM: the Chebyshev vectors are truncated at "
            "kpmmaxm=%d, and the first two moments differ from the exact "
            "ones by %.2e of the total weight (above %.0e); the spectrum "
            "is not converged, raise kpmmaxm"
            % (kpm_bond_dimension(self),gap,KPM_DOUBLING_TOL),
            RuntimeWarning,stacklevel=4)
    return gap


def _first_moments_apply(self,ops,wf_handle):
    """The images of the state wf_handle under each MultiOperator of ops,
    applied by the session with nothing truncated (maxm lifted, cutoff 0),
    as MPS; the chain's truncation is in force again on return."""
    from . import mps, vev
    from .mpsalgebra import truncation_override
    out = []
    with truncation_override(self,vev._UNCAPPED,0.):
        for op in ops:
            h = self._session.apply_operator(op.to_terms(),wf_handle)
            out.append(mps.MPS(self,cpp_handle=h).copy())
    return out


def _bound(v1,v2):
    return float(np.sqrt(abs(v1.dot(v1).real)*abs(v2.dot(v2).real)))


def _pair_bound(self,mi,mj):
    """||mi|GS>|| ||mj|GS>||, the bound of the moments of a pair, on any
    backend, for a route that has not applied the operators already"""
    wf = self.get_gs()
    return _bound(self.applyoperator(mi,wf),self.applyoperator(mj,wf))


def extrapolate(self,mus,bound):
    """The moments continued by kpm_extrapolate, in units of their bound
    ||vi|| ||vj|| (kpmextrapolate.extrapolate_bounded)"""
    from .algebra.kpmextrapolate import extrapolate_bounded
    def f(m):
        # looked up at the call, where a test replaces it
        return kpm.extrapolate_moments(m,
                fac=self.kpm_extrapolate_factor,
                extrapolation_mode=self.kpm_extrapolate_mode)
    return extrapolate_bounded(mus,bound,f)


def correlator_first_moments(self,mi,mj,emin,emax,scale):
    """((mu_0, mu_1), bound) of the correlator recursion with nothing
    truncated: psi1 = mi|GS>, psi2 = mj|GS>, mu_0 = <psi2|psi1> and mu_1 =
    <psi2|H~|psi1> with H~ = scale (H - (emin+emax)/2), the operator the
    sessions expand (scaled_hamiltonian)."""
    s = self._session
    psi1,psi2 = _first_moments_apply(self,(mi,mj),s.gs_wavefunction())
    mu0 = complex(psi2.dot(psi1))
    hb = complex(s.overlap_aMb_operator(psi2.cpp_handle,s.hamiltonian_mpo(),
                                        psi1.cpp_handle))
    mu1 = scale*(hb-0.5*(emin+emax)*mu0)
    return (mu0,mu1),_bound(psi1,psi2)


def _sync_kpm_energy_truncation(self, enabled=None):
    """Push kpm_energy_truncate*'s current values onto self._session, if
    it understands them. `enabled` overrides self.kpm_energy_truncate for
    this push (used to force the feature *off* on code paths where it is
    not supported -- see general_kpm_moments_cpp_ext -- since the session
    otherwise keeps whatever a previous get_dynamical_correlator() call
    left enabled on it). Only pyitensor.chain.Chain does (see its
    set_kpm_energy_truncation()): the pyitensor backend wires energy
    truncation (Holzner et al., PRB 83, 195115 (2011), Sec. III-B) into
    its *existing* kpm_dynamical_correlator() via this setter + an
    internal branch. itensor_version=3 has its own, independent native
    port instead (mpscpp3/chain_session.h's kpm_dynamical_correlator_
    truncated(), a wholly separate method from kpm_dynamical_correlator
    -- see get_dynamical_correlator()'s own dispatch below, which calls
    it directly rather than through this setter). itensor_version=2 has
    neither."""
    if self.itensor_version != "python":
        return
    if enabled is None:
        enabled = self.kpm_energy_truncate
    self._session.set_kpm_energy_truncation(
        enabled, self.kpm_truncate_dK,
        self.kpm_truncate_nsweeps, self.kpm_truncate_threshold)


def restrict_interval(x,y,window):
  """Restrict the result to a certain energy window"""
  if window is None: return (x,y)
  i = np.argwhere(x<window[0]) # last one
  j = np.argwhere(x>window[1]) # last one
  if len(i)==0: i = 0
  else: i = i[0][-1]
  if len(j)==0: j = len(x)
  else: j = j[0][0]
  return x[i:j].real,y[i:j]







def get_dynamical_correlator(self,
             name=None,delta=1e-1,kernel="jackson",
             es=np.linspace(-1.,10,500),
             hodc_order=6,hodc_eta=None,
             **kwargs):
    """
    Compute a dynamical correlator using the KPM-DMRG method, via the
    in-process pybind11 extension (mpscpp2/chain_session.h's
    Chain::kpm_dynamical_correlator).

    kernel selects the reconstruction applied to the Chebyshev moments:
    "jackson" (default), "lorentz", "plain", or "hodc" for the high-order
    delta-Chebyshev kernel of arXiv:2512.03149 (see algebra/kpm.py).
    hodc_order/hodc_eta are the order m and regularization width of the
    latter and are ignored by every other kernel; hodc_eta is given in
    the same energy units as delta/es and defaults to delta itself.

    The moment computation is identical for every kernel -- see
    dynamical_correlator_moments()/dynamical_correlator_from_moments(),
    which this function just composes, and which let two kernels be
    compared from a single (expensive) moment run.

    Two parameters that used to sit in this signature are gone rather
    than fixed, because neither ever did anything: `n` was overwritten
    one line later by dynamical_correlator_moments()'s own return value,
    and `deconvolve` had no call site at all (its only use,
    kpm.deconvolution, was already commented out before the file-based
    backend was removed). Both were silently accepted; they now raise
    TypeError like any other unknown keyword, which is what the sibling
    submodes (CVM, CVM_explicit) already did.
    """
    if self.itensor_version=="julia_live":
        # the same moments and reconstruction, see
        # mpsjulialive/dynamics.py::kpm_dynamical_correlator
        from .mpsjulialive import dynamics as dynamicsjl
        return dynamicsjl.kpm_dynamical_correlator(self,name=name,
                delta=delta,kernel=kernel,es=es,hodc_order=hodc_order,
                hodc_eta=hodc_eta,**kwargs)
    mus,emin,emax,scale,n,delta = dynamical_correlator_moments(self,
            name=name,delta=delta,**kwargs)
    # the frequency origin is the measured state's own energy, the one
    # gs_energy() reports and every other submode measures from; the
    # window stays on the band edges (2026-09-24c audit, finding 1)
    return dynamical_correlator_from_moments(mus,emin,emax,scale,n,es,
            kernel=kernel,delta=delta,
            hodc_order=hodc_order,hodc_eta=hodc_eta,origin=self.e0)


def check_kpm_arguments(self,delta=1e-1,**kwargs):
    """The KPM route's argument checks, which need no ground state:
    dynamics.get_dynamical_correlator runs them before
    groundstate.ground_state_on_session, and dynamical_correlator_moments
    runs them again for its direct callers. `kwargs` is what reaches the
    moment computation, i.e. without the reconstruction's own keywords.
    Returns the validated kpm_n_scale.

    Every one of these used to run after a full ground-state solve on the
    public route, since 867e2b4 put ground_state_on_session at the top of
    the dispatcher, so a malformed call paid a solve before it raised
    (2026-09-24c audit, finding 11)."""
    kwargs = {k:v for k,v in kwargs.items() if k not in ("name","i","j")}
    if kwargs:
        # a bare **kwargs used to absorb and discard everything unknown --
        # deconvolve=, n=, even maxm=/nsweeps= (which look like they would
        # change the calculation and did not), all silently. CVM and
        # CVM_explicit have always raised here; so does KPM now.
        raise TypeError(
            "Unexpected keyword argument(s) for the KPM dynamical "
            "correlator: "+", ".join(sorted(kwargs))
            +". Solver parameters are attributes of the chain "
            "(self.maxm, self.nsweeps, self.kpmmaxm, ...), not call "
            "arguments.")
    # delta=0 returned a curve on v3 where the density is 0 off a pole, and
    # raised OverflowError on "python" (an infinite moment count)
    if not delta>0.0: raise ValueError("delta must be positive, got "+repr(delta))
    # the compiled bindings take an int and raised on any float, while
    # "python" rounded it down through int(), so the same value meant two
    # different things, or nothing, depending on the backend
    n_scale = kpm.validate_kpm_n_scale(self.kpm_n_scale)
    if self.kpm_extrapolate:
        from .algebra import kpmextrapolate
        kpmextrapolate.check_extrapolation_mode(self.kpm_extrapolate_mode)
        kpmextrapolate.require_statsmodels()
    if self.kpm_energy_truncate and self.itensor_version==2:
        # only v3 (native method) and "python" (setter + internal branch)
        # implement Holzner-style energy truncation, and julia_live goes
        # through a copy on "python" (mpsjulialive/twin.py); on v2
        # the flag used to be accepted and then quietly do nothing, so the
        # run looked like a truncated one and was not
        raise NotImplementedError(
            "kpm_energy_truncate is not implemented for "
            "itensor_version=2 (got "
            +repr(self.itensor_version)+"); it used to be silently ignored "
            "here.")
    if self.kpm_energy_truncate:
        # experimental while its row of the capability table says so
        from . import capabilities
        capabilities.warn_experimental("dynamical.kpm_energy_truncate",
                                       what="kpm_energy_truncate=True")
    return n_scale


def check_kpm_call(self,kernel="jackson",es=None,hodc_order=6,hodc_eta=None,
        **kwargs):
    """check_kpm_arguments() for a call to get_dynamical_correlator above:
    strips the reconstruction's own keywords first."""
    return check_kpm_arguments(self,**kwargs)


# The kpm_scale of a filtered call that is computed without the filter, when
# the one of the chain holds only with it: the default of Many_Body_Chain.
KPM_UNFILTERED_SCALE = 0.7


def _session_moments(self,mi,mj,delta,n_scale,truncate,kpm_scale=None):
    """(moments,emin,emax,scale,n) of the recursion of the session, with the
    energy filter when truncate. kpm_scale is chain.kpm_scale by default."""
    if kpm_scale is None: kpm_scale = self.kpm_scale
    if truncate and self.itensor_version==3:
        # v3's own independent method (see _sync_kpm_energy_truncation's
        # docstring) -- not the setter+branch pattern used for "python".
        return self._session.kpm_dynamical_correlator_truncated(
                mi.to_terms(),mj.to_terms(),
                kpm_bond_dimension(self),kpm_scale,self.kpm_accelerate,
                n_scale,delta,self.kpmcutoff,
                self.kpm_truncate_dK,self.kpm_truncate_nsweeps,self.kpm_truncate_threshold)
    _sync_kpm_energy_truncation(self,enabled=truncate)
    try:
        return self._session.kpm_dynamical_correlator(
                mi.to_terms(),mj.to_terms(),
                kpm_bond_dimension(self),kpm_scale,self.kpm_accelerate,
                n_scale,delta,self.kpmcutoff)
    finally:
        # The flag holds for this call only. The "python" session reads
        # it in _takes_sketch for every later operation, and kpmsector's
        # general_kpm does not push it, so a flag left on ran later
        # applies on the deterministic route and a later KPM in a sector
        # truncated and without its checks (2026-12-18b audit).
        if truncate: _sync_kpm_energy_truncation(self,enabled=False)


def _filtered_moments(self,mi,mj,delta,n_scale):
    """_session_moments with the energy filter, or None, with a warning, for
    a band narrower than 10*delta. The filter exists to make the window
    smaller than the band, and there is nothing to gain when the band is no
    wider than the line: the window it anchors at the ground state gives a
    line narrower than delta (0.02 to 0.5 of it), and it is a division by
    zero for a space of one energy level."""
    def narrow(width): return width<10.0*delta*(1.0-1e-9)
    try: out = _session_moments(self,mi,mj,delta,n_scale,True)
    except (RuntimeError,ZeroDivisionError):
        from .multioperatortk.staticoperator import symbolic
        if not narrow(self.bandwidth(symbolic(self.hamiltonian))): raise
        out = None
    if out is not None and not narrow((out[2]-out[1])/self.kpm_scale):
        return out
    warn_no_filter()
    return None


def warn_no_filter():
    import warnings
    warnings.warn("kpm_energy_truncate=True: the band of H is narrower than "
        "10*delta, and the energy filter has no window to take out of it; the "
        "correlator is computed without the filter",RuntimeWarning,
        stacklevel=6)


class BandEdge(float):
    """The lower edge of a window of KPM moments that also carries `origin`,
    the energy frequencies are measured from, where the two differ: at T>0
    the window [-W,W] is centred at the frequency zero, and in a conserved
    sector a pair that changes the charge has the window of another sector.
    dynamical_correlator_from_moments reads it."""
    def __new__(cls,edge,origin):
        out = float.__new__(cls,edge)
        out.origin = float(origin)
        return out
    def __getnewargs__(self): return float(self),self.origin


def dynamical_correlator_moments(self,name=None,delta=1e-1,i=0,j=0,**kwargs):
    """Compute the raw (undamped) KPM-DMRG Chebyshev moments
    <name[0]|T_k(H_scaled)|name[1]> of a dynamical correlator, plus
    everything needed to turn them into a spectrum.

    Returns (mus,emin,emax,scale,n,delta), where scale/emin/emax define
    the rescaling of the spectrum onto [-1,1], n is the calibrated moment
    count (algebra/kpm.py::polynomials_for_broadening, the same count the
    mode="ED" route uses) and delta is the one of the call, the width of the
    line that the "hodc" kernel makes. With kpm_extrapolate n is the count of
    a broadening kpm_extrapolate_factor times wider, and the continued
    moments resolve delta again. len(mus) == n exactly, unless kpm_extrapolate resamples
    the moments afterwards, in which case len(mus) is that resampling's
    own count and n is still the calibrated one. The backends' moment
    loops return two more than n (one more on the accelerated path at odd
    n), and those are cut here, since the Jackson kernel takes its N from
    len(mus) and n+2 moments give a line narrower and taller than the
    calibration by about 2/n. Split out of get_dynamical_correlator() so
    a caller can reconstruct the same moments with several kernels
    without repeating the DMRG work, which is all of the cost."""
    # ahead of both session calls and of the ground state, here for the
    # direct callers (get_dynamical_correlator_moments, fermionchain.get_gr)
    # and in dynamics.get_dynamical_correlator for the public route
    n_scale = check_kpm_arguments(self,delta=delta,**kwargs)
    self.kpm_window_certificate = None # set by the filtered route's check
    # the broadening that sets the window and the number of moments
    wide = delta*self.kpm_extrapolate_factor if self.kpm_extrapolate else delta
    # the chain's current state on both sides and the Hamiltonian on the
    # session, not a bare get_gs(): that is what makes a direct caller see
    # a state set with set_gs() and a Hamiltonian changed under it
    if self.itensor_version=="julia_live":
        self.get_gs() # no session: the chain's own state, solved if needed
    else:
        from .groundstate import ground_state_on_session
        ground_state_on_session(self) # also sets self.e0
    # the documented string form ("ZZ"/"cdc"/... plus i=/j=) used to hit a
    # bare `raise` here -- i.e. the default submode was the one submode it
    # did not work with, and fermionchain.get_gr (name="cdc") could never
    # have run at all
    name = operatornames.str2MO(self,name,i=i,j=j,
            require_symbolic_for="submode='KPM'")
    if self.itensor_version=="julia_live" and self.kpm_energy_truncate:
        from .mpsjulialive.twin import python_twin
        twin = python_twin(self,"kpm_energy_truncate=True")
        out = dynamical_correlator_moments(twin,name=name,delta=delta)
        self.kpm_window_certificate = twin.kpm_window_certificate
        return out
    mi = name[1] # first operator
    mj = name[0].get_dagger() # second operator
    if self.itensor_version=="julia_live":
        # kpm.jl's native recursions
        from .mpsjulialive import dynamics as dynamicsjl
        moments,emin,emax,scale,n = dynamicsjl.kpm_moments(self,mi,mj,
                wide,n_scale)
        mus = np.array(moments)[:n] # the calibrated count, see below
        if self.kpm_extrapolate:
            mus = extrapolate(self,mus,_pair_bound(self,mi,mj))
        return mus,emin,emax,scale,n,delta
    self._session.set_sweep_params(self.maxm,self.nsweeps,self.cutoff,self.noise)
    self._session.set_verbose(self.verbose)
    self._session.set_mpomaxm(max(self.maxm,self.mpomaxm))
    push_compress_method(self)
    bound = None # ||vi|| ||vj||, when the checks below compute it
    truncate = self.kpm_energy_truncate
    if truncate:
        out = _filtered_moments(self,mi,mj,wide,n_scale)
        truncate = out is not None # None for a band narrower than 10 delta
    if not truncate:
        # a kpm_scale below 1/2 is meant for the filter: without it the band
        # reaches out of [-1,1], where the moments diverge
        ks = self.kpm_scale
        if self.kpm_energy_truncate and ks<0.5: ks = KPM_UNFILTERED_SCALE
        out = _session_moments(self,mi,mj,wide,n_scale,False,ks)
    moments,emin,emax,scale,n = out
    if truncate:
        # the first-moment, filter and doubling checks of the filtered route
        from . import kpmwindow
        kpmwindow.check_energy_window(self,mi,mj,moments,emin,emax,scale)
    else:
        gap = getattr(self._session,"kpm_doubling_gap",None)
        check_kpm_truncation(self,gap() if callable(gap) else gap)
        if self.itensor_version in (3,"python"):
            exact,bound = correlator_first_moments(self,mi,mj,emin,emax,scale)
            check_kpm_first_moments(self,moments,exact,bound)
    # Exactly n moments, the calibrated count. Every backend's loop (v2,
    # v3 and its truncated variant, "python") returns 2+n, or 2+2*(n//2)
    # on the accelerated path, a leftover of the file-based kpmcorrelator.h
    # that predates the calibration; and since jackson_kernel sets its N
    # from len(mus), the DMRG line came out narrower and taller than ED's
    # by about 2/n (7.4 per cent on a band-centre pole at delta=0.2, 4
    # sites), which was most of the ED-versus-DMRG residual O2 reported.
    # Cut here rather than in the loops: those are shared with
    # general_kpm, whose count is deliberately not the calibrated one, the
    # accelerated recursion can only emit moments in pairs, and this cut
    # covers every backend with no rebuild. It sits before
    # kpm_extrapolate, which then resamples the calibrated count. Finding
    # 4 of docs/audit_2026_09_24_hole_hunt.md.
    mus = np.array(moments)[:n]
    if self.kpm_extrapolate:
        if bound is None: bound = _pair_bound(self,mi,mj)
        mus = extrapolate(self,mus,bound)
    return mus,emin,emax,scale,n,delta


def dynamical_correlator_from_moments(mus,emin,emax,scale,n,es,
        kernel="jackson",delta=None,hodc_order=6,hodc_eta=None,origin=None):
    """Reconstruct a dynamical correlator on the energy grid es from the
    output of dynamical_correlator_moments(). See get_dynamical_
    correlator() for the meaning of kernel/hodc_order/hodc_eta.

    origin is the energy frequencies are measured from, the measured
    state's own energy; None means the one that emin carries (BandEdge), or
    emin itself, the lower band edge, which is the same number whenever that
    state is the solved ground state."""
    if origin is None: origin = getattr(emin,"origin",emin)
    if kernel=="hodc":
        # hodc_eta is quoted in physical energy units, like delta and es;
        # generate_profile wants it in the rescaled units of the window.
        # Left unset it defaults to the
        # requested resolution delta, which is also what keeps n*eta in
        # the flat minimum of HODC's error-vs-eta curve -- see
        # algebra/kpm.py's HODC_DEFAULT_P_ETA.
        if hodc_eta is not None: hodc_eta = hodc_eta*scale
        elif delta is not None: hodc_eta = delta*scale
        # at every energy asked for, also outside of the window: this kernel
        # is analytic there, and the tails of a Lorentzian reach out of it
        x = (np.asarray(es,dtype=float) - (emin+emax)/2. + origin)*scale
        return (es,scale*generate_profile(mus,x,kernel=kernel,
                hodc_order=hodc_order,hodc_eta=hodc_eta))
    xs = 0.99*np.linspace(-1.0,1.0,int(n*10),endpoint=False) # energies
    ys = generate_profile(mus,xs,use_fortran=False,kernel=kernel) # the DOS
    xs = xs/scale # scale back the energies
    xs = xs + (emin+emax)/2. -origin # shift the energies
    ys = ys*scale # renormalize the y values
    from scipy.interpolate import interp1d
    fr = interp1d(xs, ys.real,fill_value=0.0,bounds_error=False)
    fi = interp1d(xs, ys.imag,fill_value=0.0,bounds_error=False)
    return (es,fr(es)+1j*fi(es)) # interpolate





def general_kpm_moments(self,X=None,A=None,B=None,
        scale=None,wf=None,a=-0.8,b=0.8,
        delta=1e-1,**kwargs):
    """
    Compute a dynamical correlator of Bdelta(X)A using the KPM-DMRG method
    """
    # A bare `raise` here (no active exception) used to surface as
    # "RuntimeError: No active exception to reraise", naming neither the
    # function nor the argument -- and this is reached straight from the
    # public Many_Body_Chain.get_distribution(), whose own docstring
    # documents no required argument at all. Same defect class the
    # 2026-08 audit fixed at the `name` check further up this file.
    if X is None:
        raise TypeError(
            "get_distribution/general_kpm_moments: X= is required -- it is "
            "the operator whose spectral distribution is being computed "
            "(e.g. X=chain.Sz[0], or any MultiOperator). There is no "
            "default operator anywhere on this path.")
    # No keyword sink, checked after X= (whose message names it) and
    # before any solve: this read none of its **kwargs, so wf0=state, a
    # misspelled wf=, answered for the ground state on DMRG while ED
    # raised (2026-12-13 hole hunt). kernel= and xs= are read by
    # general_kpm and never reach here; on get_distribution_moments they
    # did nothing and are refused too.
    from .distribution import refuse_unknown_keywords
    refuse_unknown_keywords("get_distribution",kwargs)
    # extrapolate
    if self.kpm_extrapolate: delta = delta*self.kpm_extrapolate_factor
    X,scale,shift = scale_operator(self,X,a=a,b=b,delta=delta,scale=scale)
    num_p = kpm.polynomials_of_distribution(scale,delta)
    if wf is None: wf = self.get_gs() # no wavefunction provided
    # compute the wavefunctions; on julia_live as A*wf, the MPO product
    # mpsjulialive's MPS supports, rather than the session's applyoperator
    if self.itensor_version=="julia_live":
        wfa = A*wf if A is not None else wf
        wfb = B*wf if B is not None else wf
    else:
        if A is not None: wfa = self.applyoperator(A,wf)
        else: wfa = wf
        if B is not None: wfb = self.applyoperator(B,wf)
        else: wfb = wf
    mus = general_kpm_moments_cpp_ext(self,X,wfa,wfb,num_p,self.kpm_accelerate)
    # the recursions return one or two more, which narrow the kernel
    mus = mus[:num_p]
    if self.kpm_extrapolate:
        mus = extrapolate(self,mus,_bound(wfa,wfb))
    return mus,shift,scale


def general_kpm_moments_cpp_ext(self,X,wfa,wfb,num_p,accelerate):
    """
    KPM moments of an arbitrary operator between two wavefunctions via the
    in-process pybind11 extension (mpscpp2/chain_session.h's
    Chain::general_kpm), mirroring general_kpm_moments()/
    kpm_moments_wfa_wfb()'s DMRG path exactly but with no file I/O. Shared
    by both callers -- the only difference between them is whether
    kpm_accelerate is self.kpm_accelerate or hardcoded false, which the
    caller now passes in directly.
    """
    # a state of another backend, chain or storage (get_distribution(wf=),
    # kpm_moments_wfa_wfb), on this chain's current sites
    from . import mpsinterop
    wfa,wfb = mpsinterop.native(self,wfa),mpsinterop.native(self,wfb)
    if self.itensor_version=="julia_live":
        # kpm.jl's recursions at the chain's maxm and cutoff, as the
        # sessions' general_kpm; no energy truncation here either
        from .mpsjulialive import dynamics as dynamicsjl
        return dynamicsjl.general_kpm_moments(self,X,wfa,wfb,num_p,
                accelerate)
    self._session.set_sweep_params(self.maxm,self.nsweeps,self.cutoff,self.noise)
    self._session.set_verbose(self.verbose)
    self._session.set_mpomaxm(max(self.maxm,self.mpomaxm))
    push_compress_method(self)
    # Energy truncation is deliberately forced off here: it is defined
    # only for the (A,B) dynamical correlator, whose Chebyshev recursion
    # is driven by the ground-state-anchored rescaled *Hamiltonian*. This
    # path expands an arbitrary operator X instead (already rescaled into
    # [a,b] by scale_operator(), so it needs no such safeguard), and
    # filtering against X's own local spectrum is a different operation
    # that no other backend performs -- itensor_version=3's general_kpm
    # has no truncation at all, so leaving it on here would silently make
    # the two backends disagree. See the user guide's "Available only for
    # the (A,B)-operator dynamical correlator" note.
    _sync_kpm_energy_truncation(self, enabled=False)
    # the Chebyshev vectors at kpmmaxm, as on the correlator routes; it
    # read maxm, and the doubling gap was computed and never read, so a
    # truncated distribution was silent: 0.57% of the peak at 64 sites of
    # the critical Ising chain with a gap 13 times the tolerance
    # (2026-12-10 hole hunt)
    mus = self._session.general_kpm(X.to_terms(),wfa.cpp_handle,wfb.cpp_handle,
            kpm_bond_dimension(self),accelerate,int(num_p),self.cutoff)
    gap = getattr(self._session,"kpm_doubling_gap",None)
    check_kpm_truncation(self,gap() if callable(gap) else gap)
    if self.itensor_version in (3,"python"):
        mu0 = complex(wfb.dot(wfa))
        mu1 = complex(self._session.overlap_aMb(wfb.cpp_handle,X.to_terms(),
                                                wfa.cpp_handle))
        check_kpm_first_moments(self,mus,(mu0,mu1),_bound(wfa,wfb))
    return np.array(mus)


def general_kpm(self,kernel="jackson",xs=None,hodc_order=6,hodc_eta=None,**kwargs):
    """
    Compute a dynamical correlator of Bdelta(X)A using the KPM-DMRG method
    """
    mus,shift,scale = general_kpm_moments(self,**kwargs)
    # scale of the distribution
    kpmscales = scale
    num_p = len(mus)
    xs2 = 0.99*np.linspace(-1.0,1.0,int(num_p*10),endpoint=False) # energies
    # hodc_eta is quoted in the units of the returned (physical) x axis,
    # as it is in get_dynamical_correlator; generate_profile wants it in
    # the rescaled units of xs2, before the "xs2 *= scale" below.
    if kernel=="hodc" and hodc_eta is not None: hodc_eta = hodc_eta/scale
    if kernel=="hodc" and xs is not None: # out of the window too
        return xs,generate_profile(mus,np.asarray(xs,dtype=float)/scale-shift,
                kernel=kernel,hodc_order=hodc_order,hodc_eta=hodc_eta)/scale
    ys2 = generate_profile(mus,xs2,use_fortran=False,kernel=kernel,
            hodc_order=hodc_order,hodc_eta=hodc_eta) # generate the DOS
    xs2 += shift # add the shift
    xs2 *= scale # scale
    ys2 /= scale # scale
    if xs is None: return xs2,ys2
    else:
      from scipy.interpolate import interp1d
      fr = interp1d(xs2, ys2.real,fill_value=0.0,bounds_error=False)
      fi = interp1d(xs2, ys2.imag,fill_value=0.0,bounds_error=False)
      return xs,fr(xs)+1j*fi(xs)


def scale_operator(self,X,a=-0.9,b=0.9,delta=0.,scale=None):
    """Scale an operator so its spectra falls in the interval [a,b], and
    inside of it when the band is narrow against the broadening delta: an X
    that is a constant in the space has no width to divide by. A scale given
    by the caller is the half width of the window around zero instead, the
    X/scale of mode="ED", with the check of distribution.window_scale; "auto",
    the default of mode="ED", is None here."""
    from .multioperatortk.staticoperator import symbolic
    from .distribution import (WINDOW_FLOOR, refuse_non_hermitian,
                               window_scale)
    from .mpsalgebra import is_hermitian
    X = symbolic(X) # the terms of an MPO
    refuse_non_hermitian(is_hermitian(self,X))
    A = self.lowest_eigenvalue(X) # compute the lowest eigenvalue
    B = -self.lowest_eigenvalue(-X) # compute the highest eigenvalue
    if scale is not None and not isinstance(scale,str):
        scale = window_scale(scale,max(abs(A),abs(B)),delta)
        return X/scale,scale,0.0 # no additional shift
    ab = b - a  # width of the output
    AB = max(B - A,WINDOW_FLOOR*delta*ab) # width of the input
    A = 0.5*(A + B - AB) # the band stays in the centre
    B = A + AB
    X = X - A # shift to zero
    X = X/AB*ab # redefine width
    X = X + a # shift to the right point
    X = X.simplify() # simplify
    scale = AB/ab # scaling of the operator
    shift = (a*B - b*A)/(A-B) # required shift
    return X,scale,shift # return the new operator



# this function is a bit redundant with general_kpm
def kpm_wfa_wfb(self,kernel="jackson",xs=None,hodc_order=6,hodc_eta=None,**kwargs):
    """
    Compute a dynamical correlator of wfa and wfb
    """
    mus,shift,scale = kpm_moments_wfa_wfb(self,**kwargs)
    # scale of the distribution
    kpmscales = scale
    num_p = len(mus)
    xs2 = 0.99*np.linspace(-1.0,1.0,int(num_p*10),endpoint=False) # energies
    # hodc_eta is quoted in the units of the returned (physical) x axis,
    # as it is in get_dynamical_correlator; generate_profile wants it in
    # the rescaled units of xs2, before the "xs2 *= scale" below.
    if kernel=="hodc" and hodc_eta is not None: hodc_eta = hodc_eta/scale
    if kernel=="hodc" and xs is not None: # out of the window too
        return xs,generate_profile(mus,np.asarray(xs,dtype=float)/scale-shift,
                kernel=kernel,hodc_order=hodc_order,hodc_eta=hodc_eta)/scale
    ys2 = generate_profile(mus,xs2,use_fortran=False,kernel=kernel,
            hodc_order=hodc_order,hodc_eta=hodc_eta) # generate the DOS
    xs2 += shift # add the shift
    xs2 *= scale # scale
    ys2 /= scale # scale
    if xs is None: return xs2,ys2
    else:
      from scipy.interpolate import interp1d
      fr = interp1d(xs2, ys2.real,fill_value=0.0,bounds_error=False)
      fi = interp1d(xs2, ys2.imag,fill_value=0.0,bounds_error=False)
      return xs,fr(xs)+1j*fi(xs)



def kpm_moments_wfa_wfb(self,X=None,wfa=None,wfb=None,
        scale=None,a=-0.8,b=0.8,
        delta=1e-1,kernel="jackson",xs=None,**kwargs):
    """
    Compute a dynamical correlator of Bdelta(X)A using the KPM-DMRG method
    """
    # Same bare-`raise` defect as in general_kpm_moments above, fixed the
    # same way -- this entry point takes the two wavefunctions directly
    # instead of building them from A/B, but X is just as required.
    if X is None:
        raise TypeError(
            "kpm_moments_wfa_wfb: X= is required -- it is the operator "
            "whose spectral distribution is being computed (e.g. "
            "X=chain.Sz[0], or any MultiOperator). There is no default "
            "operator anywhere on this path.")
    # extrapolate
    if self.kpm_extrapolate: delta = delta*self.kpm_extrapolate_factor
    X,scale,shift = scale_operator(self,X,a=a,b=b,delta=delta,scale=scale)
    num_p = kpm.polynomials_of_distribution(scale,delta)
    if wfa is None or wfb is None:
        raise TypeError("Wavefunctions must be provided (wfa= and wfb=)")
    mus = general_kpm_moments_cpp_ext(self,X,wfa,wfb,num_p,False)[:num_p]
    if self.kpm_extrapolate:
        mus = extrapolate(self,mus,_bound(wfa,wfb))
    return mus,shift,scale
















