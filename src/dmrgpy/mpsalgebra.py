from . import mps
from . import mpsinterop
from .multioperator import isnumber,obj2MO
import numpy as np


def wavefunction_mode(wf,mode=None):
    """Resolve the solver that answers an MPS/operator-algebra primitive.

    For these primitives the wavefunction *is* the backend -- an
    mps.MPS lives in a DMRG session, an edtk.edchain.State is a dense
    ED vector -- so the type is what decides, not self.mode. A mode=
    given by the caller is still honoured, as a *check*: the user guide
    advertises mode= across this whole family, and silently running the
    other backend (which is what dropping it amounted to) is worse than
    saying the two disagree.

    The type test used to be `type(wf)==np.ndarray` in applyoperator/
    summps, which no ED route has produced since EDchain.get_gs started
    returning a State: both ED branches were dead and every ED call fell
    into a bare `raise`, i.e. "RuntimeError: No active exception to
    reraise". applyinverse, in the same file, already tested State."""
    from .edtk.edchain import State
    if isinstance(wf,mps.MPS): actual = "DMRG"
    # a julia_live state (mpsjulialive.mps.MPS), told by duck typing:
    # importing that class here would start a Julia session
    elif _is_julia(wf): actual = "DMRG"
    elif isinstance(wf,State): actual = "ED"
    else:
        raise TypeError("unsupported wavefunction type "
                +type(wf).__name__+": expected an mps.MPS (DMRG backends) "
                "or an edtk.edchain.State (ED backend)")
    if mode is not None and mode!=actual:
        raise TypeError("mode="+repr(mode)+" was requested, but this "
                "wavefunction is a "+type(wf).__name__+", which only the "
                +actual+" backend can consume. Rebuild the wavefunction "
                "with that backend (e.g. get_gs(mode="+repr(mode)+")).")
    return actual


def _is_julia(wf):
    """True for a julia_live wavefunction (mpsjulialive.mps.MPS)"""
    return hasattr(wf,"jlmps")


def _julia_mps(self,jlmps):
    """Wrap a Julia MPS as a julia_live wavefunction of this chain"""
    from .mpsjulialive.mps import MPS as JMPS
    return JMPS(jlmps,MBO=self)


def session_of(self):
    """The session of the chain, or the object that stands for it on
    julia_live, which has none (mpsjulialive/session.py)"""
    if self.itensor_version=="julia_live":
        from .mpsjulialive.session import Session
        return Session(self)
    return self._session


def handle_of(wf):
    """The backend's own MPS inside a state of a chain"""
    return wf.jlmps if _is_julia(wf) else wf.cpp_handle


def state_of(self,handle):
    """The state of this chain around an MPS of its backend"""
    if self.itensor_version=="julia_live": return _julia_mps(self,handle)
    return mps.MPS(self,cpp_handle=handle)


def terms_of(self,MO):
    """A MultiOperator as session_of(self) takes it: its terms with their
    strings, and the MultiOperator itself on julia_live"""
    return MO if self.itensor_version=="julia_live" else MO.to_terms()


def _julia_mpo(self,A):
    """The Julia MPO of an operator: a julia_live MPO object is used as it
    is, anything else is converted to a MultiOperator and built"""
    if hasattr(A,"jlmpo"): return A.on_chain(self).jlmpo
    from .multioperator import obj2MO
    from .mpsjulialive.mpo import get_MPO
    return get_MPO(obj2MO(A),self)


def exponential(self,h,wf,mode=None,**kwargs):
    """Compute exp(h)|wf>. nt0= is the number of steps, by default from the
    bandwidth of h (exponential_dmrg), or of its two Hermitian parts when h
    is neither Hermitian nor anti-Hermitian (exponential_general)"""
    mode = wavefunction_mode(wf,mode=mode) # solver, see above
    if mode=="DMRG":
        wf = mpsinterop.native(self,wf)
        if isnumber(h): # a constant takes no steps
            unknown = sorted(set(kwargs)-{"nt","nt0","erange"})
            if unknown: raise TypeError("exponential() got unexpected "
                    "keyword argument(s) "+", ".join(unknown))
            return (wf*complex(np.exp(h))).copy()
        # Gate on the chain's Hermiticity check, which proves what it
        # can symbolically and probes numerically otherwise, not on
        # MultiOperator.is_hermitian() alone. The symbolic half is
        # one-sided by construction (multioperatortk/canonical.py), so a
        # Hermitian operator it cannot prove would otherwise fail both
        # branches here and fall into an uncontrolled 2-term Taylor
        # truncation with no step subdivision: 4% wrong at z=1 on a
        # 4-site Heisenberg chain and unbounded in z. That was the
        # behaviour before the canonical form existed, when the symbolic
        # test could not see that get_dagger()'s factor-order reversal is
        # a no-op for factors on different sites and so reported False
        # for Sx[i]*Sx[j]+Sy[i]*Sy[j]+Sz[i]*Sz[j] itself.
        if self.is_hermitian(h):
            return exponential_dmrg(self,h,wf,dt=1.0,**kwargs)
        elif self.is_hermitian(1j*h): # i.e. h is anti-Hermitian
            # exp(h) = exp(1j*(-1j*h)) with -1j*h Hermitian, which is
            # what exponential_dmrg's own Hermiticity check needs
            return exponential_dmrg(self,-1j*h,wf,dt=1j,**kwargs)
        else:
            return exponentials_with_loss(self,h,wf,**kwargs)[0]
    elif mode=="ED":
        return self.get_ED_obj().exponential(h,wf,**kwargs)
    else: raise ValueError("Unrecognized mode "+repr(mode))


def _terms_bound(self,h):
    """An upper bound of |E-const| over the levels E of h: the sum over its
    non-constant terms of |coefficient| times the norms of the local
    operators, each taken as at least 1. The norm is S for a spin and the
    largest occupation for the number of a boson. Infinity when the chain
    has no matrix for an operator."""
    from .multioperatortk.charge import chain_sites
    norms = dict()
    out = 0.
    try:
        sites = chain_sites(self)
        for coef,ops in h.to_terms():
            if all(name=="Id" for name,_ in ops): continue
            c = abs(coef)
            for name,i in ops:
                key = (sites.site_type(i),name)
                if key not in norms: norms[key] = max(1.,
                        float(np.linalg.norm(key[0].matrix(name),2)))
                c *= norms[key]
            out += c
    except (AttributeError,KeyError,ValueError): return np.inf
    return out


def _checked_band(erange,scale,const):
    """The band (emin,emax) of an operator with the coefficient scale
    `scale` and the constant `const`. A band much narrower than the terms
    is a solve that ended in the wrong level, as on a degenerate h: the
    terms bound it then."""
    emin,emax = float(erange[0]),float(erange[1])
    if emax-emin<1e-3*scale:
        const = float(np.real(const))
        return const-scale,const+scale
    return emin,emax


def evolutions_dmrg(self,h,wfa,ts):
    """[exp(1j*t*h)|wfa> for t in ts] of a Hermitian h at real times, in any
    order, by the Chebyshev expansion, whose vectors serve all the times
    inside a step (mpsalgebratk/chebexp.py). None where the session does
    not run it, a time is complex or h is a constant."""
    from .mpsalgebratk import chebexp
    from .groundstate import coefficient_scale
    from .multioperatortk.staticoperator import symbolic
    from .thermal import band_edges
    if (not chebexp.available(self) or np.any(np.imag(ts))
            or not self.is_hermitian(h)): return None
    h = symbolic(h)
    scale,const = coefficient_scale(h)
    if scale==0.: return None
    return chebexp.evolve(self,h,wfa,np.real(ts),
            _checked_band(band_edges(self,h),scale,const))


def _taylor_steps(self,h,wf,tau,nst,eref):
    """exp(tau h)|wf> by nst steps of the factorized order-8 polynomial
    about eref"""
    from .sketchstream import sketch_stream
    from .thermal import taylor_exp_roots
    z = tau/nst
    push_sweep_params(self) # the MPOs are built at the session's mpomaxm
    # the roots are those of the polynomial of exp(-x), x = -z*(h-e)
    # and 1-x/r = 1+a*(h-e), a = z/r
    factors = [self.toMPO((1.-a*eref)+a*h)
                    for a in [complex(z/r) for r in taylor_exp_roots(8)]]
    wf = wf.copy()
    wf.dropped = None # its bound would grow with every factor
    with sketch_stream(self): # one generator for all the steps
        for i in range(nst):
            for f in factors: wf = f*wf
    return (wf*complex(np.exp(tau*eref))).copy()


def general_band(self,h):
    """(W, e) of any operator h, with ||h - e|| <= W/2. With h = a + i b, a
    and b Hermitian, W is the sum of their bandwidths and e the middle of
    the two bands, since a non-normal h has no bound from its levels."""
    from .multioperatortk.staticoperator import symbolic
    from .groundstate import coefficient_scale
    from .thermal import band_edges
    h = symbolic(h)
    hd = h.get_dagger()
    width,mid = 0.,0.
    for f,part in ((1.,0.5*(h+hd)),(1j,-0.5j*(h-hd))):
        part = part.simplify()
        scale,const = coefficient_scale(part)
        if scale==0.: # a constant
            mid = mid+f*float(np.real(const))
            continue
        lo,hi = _checked_band(band_edges(self,part),scale,const)
        width,mid = width+hi-lo,mid+f*0.5*(lo+hi)
    return width,mid


# the error of an MPO application by density matrices on v3, squared
APPLY_FLOOR = 1e-16


def exponentials_with_loss(self,h,wf,dt=1.0,nt0=None,band=None):
    """[exp(dt h)|wf>] of an h that is neither Hermitian nor anti-Hermitian, by
    exponential_general. With lists dt and nt0 these are the states after each
    of the steps, one after another.

    What the truncations drop can grow as exp(top), top the largest eigenvalue
    of the Hermitian part of dt h, against a state of small norm. The run is
    then repeated at a lower cutoff (timedependent._evolve_with_loss), with a
    warning when the error stays."""
    from .timedependent import (_evolve_with_loss, _charges, _dropped,
                                _largest_in_sector, AMPLIFIED_TOL)
    from .groundstate import coefficient_scale
    from .multioperatortk.staticoperator import symbolic
    dts = [complex(x) for x in np.atleast_1d(dt)]
    nt0s = nt0 if isinstance(nt0,list) else [nt0]*len(dts)
    if band is None: band = general_band(self,h)
    chain,parts = self,{} # phase of dt: (G, its largest eigenvalue)
    def largest(dt,charges):
        """The largest eigenvalue of the Hermitian part of dt h, among the
        states with these charges, None where that is not known"""
        z = complex(np.round(dt/abs(dt),12))
        if z not in parts:
            G = z*symbolic(h)
            G = (0.5*(G+G.get_dagger())).simplify()
            scale,const = coefficient_scale(G)
            parts[z] = G,(float(np.real(const)) if scale==0. else
                          -float(np.real(self.lowest_eigenvalue(-1*G))))
        if not charges: return abs(dt)*parts[z][1]
        top = _largest_in_sector(chain,parts[z][0],charges)
        return None if top is None else abs(dt)*top
    norm = lambda x: np.sqrt(abs(x.dot(x)))
    class Loss(object):
        states = []
        def start(self): pass
        def read(self,handle): pass
        def growth(self,*handles):
            """The exponent of the largest growth, over the run, inside of the
            charge sector of the first and the last state when they are given
            (timedependent._NormLoss)"""
            charges = _charges(chain,[h],*handles)[0] if handles else {}
            if handles and not charges: return None
            n,out = [norm(x) for x in [wf]+self.states],0.
            for dt,a,b in zip(dts,n,n[1:]):
                if dt==0: continue
                if not (a>0. and b>0.): return 0.
                top = largest(dt,charges)
                if top is None: return None
                out += max(0.,top+np.log(a/b))
            return out
        def leak(self,first,last): return _charges(chain,[h],first,last)[1]
    loss = Loss()
    def run(before,handle):
        from .mps import MPS
        out,x = [],wf if handle is None else MPS(self,cpp_handle=handle)
        for dt,least in zip(dts,nt0s):
            x = exponential_general(self,h,x,dt=dt,nt0=least,band=band)
            out.append(x)
        loss.states = out
        return out,x.cpp_handle
    if self.itensor_version not in (3,"python"): return run(None,None)[0]
    floor = APPLY_FLOOR if self.itensor_version==3 else 0.
    out,_last,error = _evolve_with_loss(self,loss,run,wf.cpp_handle,None,floor,
                                        _dropped(wf))
    if error>AMPLIFIED_TOL:
        import warnings
        from .taskdmrg import _caller_stacklevel
        warnings.warn("exponential: the norm of the state falls far below the "
                "one of the slowest mode of h, and the truncation error grows "
                "to about %.1e of the state. Use evolve_and_measure%s" % (error,
                ', or itensor_version="python"' if floor else
                ", or raise maxm")+". A start that was computed at a cutoff "
                "of 1e-12 or more has to be computed at a smaller one",
                RuntimeWarning,
                stacklevel=_caller_stacklevel())
    return out


def exponential_general(self,h,wf,dt=1.0,nt0=None,band=None):
    """exp(dt*h)|wf> of an h that is neither Hermitian nor anti-Hermitian,
    as the evolution under a non-Hermitian Hamiltonian, dt=-1j*t. The steps
    are those of exponential_dmrg, their number set by general_band (band,
    when given), so that ||z (h-e)|| <= 1/2 in each one. nt0 is a lower
    bound of the number of steps."""
    from .multioperatortk.staticoperator import symbolic
    if nt0 is not None and int(nt0)<1:
        raise ValueError("nt0 must be >= 1, got "+repr(nt0))
    if not self.tevol_custom_exp:
        raise NotImplementedError("leave tevol_custom_exp=True")
    tau = complex(dt)
    if tau==0.: return wf.copy()
    width,mid = general_band(self,h) if band is None else band
    nst = max(1,int(nt0 or 1),int(np.ceil(abs(tau)*width-1e-9)))
    return _taylor_steps(self,symbolic(h),wf,tau,nst,mid)


def exponential_dmrg(self,h,wfa,dt=1.0,nt=None,nt0=None,erange=None):
    """exp(dt*h)|wfa> of a Hermitian h, for a real, imaginary or complex dt.

    Each of nst steps z = dt/nst applies p_8(z (h-e)), the order-8 Taylor
    polynomial of the exponential about the middle e of the band of h, as
    its 8 linear factors, one MPO each (thermal.anneal). With W the
    bandwidth, nst = ceil(|dt| W), so |z (E-e)| <= 1/2 for every level and
    a step is off by a relative (1/2)^9/9! = 5e-9 at the band edges. nt
    multiplies that number of steps, and nt0 is the number of steps itself,
    which skips the two solves of the band when it is large enough for the
    terms of h (_terms_bound); when |z (E-e)| would pass 1 the call warns
    and takes more. erange=(emin,emax) gives the band, and then nt0 is a
    lower bound.

    On itensor_version=3 and "python" an imaginary dt, without nt and nt0,
    takes the Chebyshev expansion instead (mpsalgebratk/chebexp.py)."""
    if not self.is_hermitian(h):
        raise ValueError("exponential_dmrg needs a Hermitian operator "
                "(the sub-step count is set from its bandwidth, which is "
                "only meaningful for a real spectrum); pass -1j*h for an "
                "anti-Hermitian h, as exponential() does")
    if not self.tevol_custom_exp:
        raise NotImplementedError(
                "tevol_custom_exp=False selects ITensor's toExpH variant, "
                "which only ever existed in the removed file-based backend; "
                "leave tevol_custom_exp=True")
    if nt0 is not None and int(nt0)<1:
        raise ValueError("nt0 must be >= 1, got "+repr(nt0))
    tau = complex(dt) # exp(tau*h)|wfa>, the sign of dt included
    if tau==0.: return wfa.copy()
    from .groundstate import coefficient_scale
    from .multioperatortk.staticoperator import symbolic
    h = symbolic(h) # the terms of an MPO
    from .thermal import band_edges
    scale,const = coefficient_scale(h)
    if scale==0.: return (wfa*complex(np.exp(tau*const))).copy() # a constant
    given = erange is not None
    # nt0 alone needs no band when |z (E-e)| stays below 1 by the terms of h
    if not given and (nt0 is None or abs(tau)*_terms_bound(self,h)>int(nt0)):
        erange = band_edges(self,h)
    if erange is None: nst,eref = int(nt0),float(np.real(const))
    else:
        erange = _checked_band(erange,scale,const)
        width = erange[1]-erange[0]
        eref = 0.5*(erange[0]+erange[1])
        need = int(np.ceil((1 if nt is None else nt)*abs(tau)*width-1e-9))
        if nt0 is None: nst = max(1,need)
        elif given: nst = max(1,need,int(nt0))
        elif abs(tau)*width<=2*int(nt0): nst = int(nt0) # |z (E-e)| <= 1
        else:
            import warnings
            warnings.warn("exponential: nt0=%d steps are too few for this "
                    "bandwidth, taking %d" % (int(nt0),need),RuntimeWarning,
                    stacklevel=3)
            nst = max(need,int(nt0))
    from .mpsalgebratk import chebexp
    if tau.real==0. and nt is None and nt0 is None and chebexp.available(self):
        return chebexp.evolve(self,h,wfa,[tau.imag],erange)[0]
    return _taylor_steps(self,h,wfa,tau,nst,eref)

# `if self.mode is not None: mode = self.mode` used to stand where
# resolve_mode() is called in the next two functions. That idiom honours
# an explicit sc.mode="ED" but is blind to mode.py's *automatic*
# fallbacks (no compiled extension for the requested C++ version;
# itensor_version=3 on a chain with fewer than 3 sites), which return
# "ED" without ever writing self.mode. On such a chain get_gs() hands
# back an ED State while these functions still took their DMRG branch,
# failing several frames deep with "'State' object has no attribute
# 'cpp_handle'". resolve_mode() -- rather than get_mode() -- is what
# these want: it sees both fallbacks, without get_mode()'s extra
# conserved-sector guard, which is about *which ground state answers*
# and not about an inner product between two states the caller already
# holds.
# These two take the wavefunction's own type, like every other
# primitive in this file (see wavefunction_mode above), and NOT
# resolve_mode(). Routing them through resolve_mode() instead is an
# infinite recursion, not merely the wrong backend: EDchain.overlap is
# `return wf1.dot(wf2)`, and mps.MPS.dot is `return self.MBO.overlap(...)`,
# so handing an MPS to the ED branch comes straight back here and goes
# round again. Reached in practice by NH-DMRG on a 2-site chain, where
# mode.py's automatic itensor_version=3 ns<3 fallback makes resolve_mode
# answer "ED" while nhdmrg -- which hand-rolls its own two-site sweep and
# never calls dmrg(), so the fallback does not apply to it -- is still
# holding genuine MPS objects with live cpp_handles
# (tests/test_nhdmrg_generalized.py::test_nhdmrg_generalized_v3_short_chain_does_not_crash,
# RecursionError). That is the general shape: an automatic fallback
# describes which solver computes a *ground state*, and says nothing
# about two wavefunctions the caller is already holding.
def overlap(self,wf1,wf2,mode=None):
    """Compute the overlap <wf1|wf2>"""
    mode = wavefunction_mode(wf1,mode=mode) # solver, see above
    if mode=="DMRG":
        # states of another backend, session or storage meet in one
        # representation of this chain first (mpsinterop.common)
        wf1,wf2 = mpsinterop.common(self,wf1,wf2)
        return overlap_dmrg(self,wf1,wf2)
    return self.get_ED_obj().overlap(wf1,wf2)


def overlap_aMb(self,wf1,A,wf2,mode=None):
    """Compute the overlap <wf1|M|wf2>"""
    mode = wavefunction_mode(wf1,mode=mode) # solver, see above
    if mode=="DMRG": return overlap_aMb_dmrg(self,wf1,A,wf2)
    return wf1.dot(A*wf2) # workaround


def overlap_dmrg(self,wf1,wf2):
    """Compute the overlap between wavefunctions"""
    if _is_julia(wf1):
        from .mpsjulialive.juliasession import Main
        return Main.overlap(wf1.jlmps,wf2.jlmps)
    return self._session.overlap(wf1.cpp_handle,wf2.cpp_handle)


def overlap_aMb_dmrg(self,wf1,A,wf2):
    """Compute the overlap between wavefunctions"""
    from .multioperator import MultiOperator
    from .multioperatortk.staticoperator import StaticOperator
    # the states on this chain first, whatever its backend: a julia_live
    # state on a v3 chain went to the Julia branch below and raised; a
    # StaticOperator converts them to its own chain in A.aMb
    if isinstance(A,StaticOperator): return A.aMb(wf1,wf2)
    wf1,wf2 = mpsinterop.native(self,wf1),mpsinterop.native(self,wf2)
    if _is_julia(wf1): # exact <wf1|A|wf2>, mpsjulialive/mpsalgebra.jl's aMb
        from .mpsjulialive.juliasession import Main
        return Main.aMb(wf1.jlmps,_julia_mpo(self,A),wf2.jlmps)
#        return wf1.dot(A*wf2) # workaround
    else: # the operator is built on this chain's current sites
        return overlap_aMb_dmrg_MO(self,wf1,A,wf2)



def overlap_aMb_dmrg_MO(self,wf1,A,wf2):
    """Compute the overlap between wavefunctions, with A a multioperator"""
    from .multioperator import obj2MO
    A = obj2MO(A) # convert to a MO
    return self._session.overlap_aMb(wf1.cpp_handle,A.to_terms(),wf2.cpp_handle)


def applyoperator(self,A,wf,mode=None):
    """A|wf> on the backend the state lives on. No other keyword: the
    **kwargs this had took maxm=, cutoff= and anything else and dropped
    it (2026-12-06 hole hunt, left open); the truncation is the chain's
    maxm and cutoff."""
    mode = wavefunction_mode(wf,mode=mode)
    if mode=="DMRG":
        if isnumber(A): return scale_mps(self,wf,A) # A times the identity
        return applyoperator_dmrg(self,A,mpsinterop.native(self,wf))
    elif mode=="ED":
        return self.get_ED_obj().applyoperator(A,wf)


def _divide_by_number(self,x,wf,delta=None,maxn=None):
    """wf/x, exactly. delta= and maxn= belong to the solve of an operator,
    and are taken so that a misspelled keyword still raises TypeError."""
    if x==0: raise ZeroDivisionError("applyinverse: the number 0, as a "
            "multiple of the identity, has no inverse")
    y = 1.0/complex(x)
    return scale_mps(self,wf,y.real if y.imag==0.0 else y)


def applyinverse(self,A,wf,mode=None,**kwargs):
    """A^-1|wf> on the backend the state lives on; a number is that number
    times the identity."""
    mode = wavefunction_mode(wf,mode=mode)
    if isnumber(A): return _divide_by_number(self,A,wf,**kwargs)
    # note mode= is consumed above and deliberately *not* forwarded:
    # applyinverse_dmrg takes only delta/maxn, so passing it on was a
    # TypeError four frames deep
    if mode=="DMRG":
        return applyinverse_dmrg(self,A,mpsinterop.native(self,wf),**kwargs)
    elif mode=="ED":
        # the keywords go on, so that a misspelled one raises TypeError
        # as on DMRG; they used to be dropped here (2026-12-06 hole hunt,
        # edstate-2)
        return wf.applyinverse(A,**kwargs)


def summps(self,wf1,wf2,mode=None):
    """|wf1> + |wf2> on the backend the states live on. No other keyword:
    the **kwargs this had took maxm=, cutoff= and anything else and
    dropped it (2026-12-06 hole hunt, left open); the truncation is the
    chain's maxm and cutoff."""
    mode = wavefunction_mode(wf1,mode=mode)
    if mode=="DMRG":
        wf1,wf2 = mpsinterop.common(self,wf1,wf2)
        return summps_dmrg(self,wf1,wf2)
    elif mode=="ED": return wf1 + wf2 #self.get_ED_obj().summps(A,wf1,wf2)



def scale_mps(self,wf,x,mode=None):
    """Multiply an MPS by a number.

    Every backend whose session exposes scale_mps() (itensor_version 2, 3
    and "python") does this by rescaling a single site tensor -- O(chi^2 d),
    no contraction, no bond growth and no truncation. The fallback is the
    original formulation, "apply the operator x*Id", which is a full
    truncating MPO sweep over the whole chain just to multiply a
    wavefunction by a number; it is kept only for backends without the
    binding. A julia_live state is scaled by mpsalgebra.jl's
    mpstimesscalar, also a single-tensor scale.

    Why this matters enough to have its own primitive: measured with
    cProfile on a 16-site Heisenberg CVM run (cvm.py at cvm_maxm=40,
    itensor_version=3), the identity-MPO route accounted for 15.4 s of the
    43.8 s total -- 939 calls, i.e. ~5 per conjugate-gradient iteration
    (eta^2*v, alpha*p, alpha*Ap, the (-1)*x hidden inside MPS.__sub__, and
    beta*p). On itensor_version="python" the same measurement was 2.22 s of
    4.09 s. Note this is not only faster but strictly *less lossy*: the old
    route ran the MPS through a cutoff/maxdim compression on every scalar
    multiplication, so results shift slightly (within DMRG tolerance) when
    switching to this path.
    """
    if wavefunction_mode(wf,mode=mode)=="ED":
        # an ED State is a dense vector; scaling it needs no session at
        # all. Without this branch the State fell straight through to
        # wf.cpp_handle below and died with an AttributeError.
        return x*wf
    wf = mpsinterop.common_one(self,wf) # a state of this chain, any storage
    if _is_julia(wf): # single-tensor scale on julia_live too
        from .mpsjulialive.juliasession import Main
        return _julia_mps(self,Main.mpstimesscalar(complex(x),wf.jlmps))
    session = getattr(self,"_session",None)
    if session is not None and hasattr(session,"scale_mps"):
        handle = session.scale_mps(wf.cpp_handle,complex(x))
        out = mps.MPS(self,cpp_handle=handle).copy()
        d = getattr(wf,"dropped",None)
        if d is not None: out.dropped = d[0]*abs(complex(x)),d[1]
        return out
    from .multioperator import identity
    return applyoperator(self,x*identity(),wf)


def arithmetic_params(self):
    """The bond dimension and cutoff the MPS arithmetic of a session
    truncates at: the chain's maxm and cutoff, or inside
    truncation_override the values it set."""
    ov = getattr(self,"_truncation_override",None)
    if ov is not None: return ov
    return int(self.maxm),float(self.cutoff)


def push_sweep_params(self):
    """Send the chain's truncation to its session, at the point of use.
    The sessions keep the values they were last sent, and their MPS sum,
    StaticOperator*MPS and the MPO sum and product truncate at those, so
    an entry that does not send them first truncates at a stale value:
    30, the v3 session's own default, on a fresh chain, or 8 after a call
    at maxm=8 on a chain set back to 64 (<wf|H^2|wf> 72% off on v3 and
    50% on "python", 12 sites; 2026-12-10 hole hunt). Every entry that
    truncates calls this first."""
    if self.itensor_version=="julia_live": return # it takes them per call
    m,cut = arithmetic_params(self)
    s = self._session
    s.set_sweep_params(m,self.nsweeps,cut,self.noise)
    s.set_verbose(self.verbose)
    s.set_mpomaxm(max(m,self.mpomaxm))


class truncation_override():
    """Inside the block the MPS arithmetic of the chain (MPS sums,
    StaticOperator*MPS, MPO sums and products) truncates at maxm and
    cutoff instead of the chain's, on the session backends (julia_live
    reads it in mpsjulialive/session.py only); on exit the
    previous values are in force and sent to the session again. For the
    routes that need another bond dimension for a while: the correction
    vector at cvm_maxm, the block Davidson product with the cap lifted.
    applyoperator keeps the chain's maxm, as before."""
    def __init__(self,chain,maxm,cutoff=None):
        self.chain = chain
        self.value = (int(maxm),
                      float(chain.cutoff if cutoff is None else cutoff))
    def __enter__(self):
        c = self.chain
        self.old = getattr(c,"_truncation_override",None)
        c._truncation_override = self.value
        push_sweep_params(c)
        return self
    def __exit__(self,*args):
        c = self.chain
        c._truncation_override = self.old
        push_sweep_params(c)
        return False


def summps_dmrg(self,wf1,wf2):
    """|wf1> + |wf2>, truncated at the chain's maxm and cutoff"""
    if _is_julia(wf1):
        from .mpsjulialive.juliasession import Main
        return _julia_mps(self,Main.summps(wf1.jlmps,wf2.jlmps,
            int(self.maxm),float(self.cutoff)))
    push_sweep_params(self)
    handle = self._session.sum_mps(wf1.cpp_handle,wf2.cpp_handle)
    return mps.MPS(self,cpp_handle=handle).copy()


def applyoperator_dmrg(self,A,wf):
    """Apply operator via the in-process pybind11 extension
    (mpscpp2/chain_session.h's Chain::apply_operator)."""
    if _is_julia(wf): # the same route as A*wf on a julia_live state
        from .mpsjulialive.juliasession import Main
        return _julia_mps(self,Main.applyoperator(self.jlsites,
            _julia_mpo(self,A),wf.jlmps,int(self.maxm),float(self.cutoff)))
    from .multioperatortk.staticoperator import StaticOperator
    if isinstance(A,StaticOperator): return A.on_chain(self)*wf # built already
    self._session.set_sweep_params(self.maxm,self.nsweeps,self.cutoff,self.noise)
    self._session.set_verbose(self.verbose)
    self._session.set_mpomaxm(max(self.maxm,self.mpomaxm))
    handle = self._session.apply_operator(A.to_terms(),wf.cpp_handle)
    out = mps.MPS(self,cpp_handle=handle).copy()
    if getattr(wf,"dropped",None) is None: return out
    from .groundstate import dropped_after,coefficient_scale
    const = coefficient_scale(A)[1]
    return dropped_after(self,wf,out,None if const is None else
                         _terms_bound(self,A)+abs(const))


def check_compress_method(method):
    if method not in ("auto","deterministic","sketch"):
        raise ValueError("compress_method must be 'auto', 'deterministic' or "
                         "'sketch', got "+repr(method))
    return method


def push_compress_method(self):
    """Send compress_method to the session: how KPM, NH-KPM, the BiCGSTAB
    inverse, an MPO applied to a state, a product of MPOs and a sum of
    states are truncated. "auto", "deterministic" or "sketch"
    (arXiv:2504.06475), the last on itensor_version="python" and 3 only;
    the other backends have the deterministic truncation alone. In a
    conserved sector "python" projects every sketched state on the sector,
    and v3 sketches inside the charge blocks (mpscpp3/qnsketch.h)."""
    method = check_compress_method(self.compress_method)
    if self.itensor_version in ("python",3):
        self._session.set_compress_method(method)
    elif method=="sketch":
        raise NotImplementedError("compress_method='sketch' is implemented "
                "for itensor_version='python' and 3 only (got "
                "itensor_version=%r)"%(self.itensor_version,))


def resolve_inverse_solver(self,A=None):
    """The solver applyinverse() takes on DMRG for the operator A:
    inverse_solver as set ("sweep" exists on itensor_version="python", 3
    and "julia_live", there without a conserved sector), or for None (the
    default) "sweep" on
    itensor_version="python" and "julia_live" without a conserved sector when A is not
    proven Hermitian (MultiOperator.is_hermitian(), the symbolic one-sided
    proof), and "bicgstab" everywhere else.

    The reason for the Hermitian test: for a resolvent z - H with Im z != 0,
    the case of CVM_explicit and of the analytic continuation, every local
    problem of the sweeps is well posed, |z - E| >= |Im z|, and there the
    sweeps were 26 to 50 times faster than BiCGSTAB and more accurate
    (pyitensor/implicit.py's linear_solve, docs/development.md). A
    Hermitian A such as H - e of shift-invert can be indefinite, and then
    a local problem can be nearly singular: next to a triplet the sweeps
    gave a shift-invert Arnoldi eigenvalue that is not a level of the
    chain, where BiCGSTAB from the same start found the level."""
    solver = getattr(self,"inverse_solver",None)
    if solver is None:
        # julia_live too since 2026-11-15: on a 14-site resolvent
        # z-H (Im z = 0.1) its BiCGSTAB diverged (residual 1e63 in 320 s)
        # where the sweeps reached 9e-4 in 11 s
        if self.itensor_version not in ("python","julia_live") or \
                getattr(self,"conserved_sector",None):
            return "bicgstab"
        hermitian = A is not None and hasattr(A,"is_hermitian") and \
                bool(A.is_hermitian())
        return "bicgstab" if hermitian else "sweep"
    if solver not in ("bicgstab","sweep"):
        raise ValueError("inverse_solver must be None, 'bicgstab' or "
                         "'sweep', got "+repr(solver))
    if solver=="sweep" and self.itensor_version not in ("python",3,"julia_live"):
        raise NotImplementedError("inverse_solver='sweep' is implemented "
                "for itensor_version='python', 3 and 'julia_live' only (got "
                "itensor_version=%r)"%(self.itensor_version,))
    if solver=="sweep" and self.itensor_version=="julia_live" and \
            getattr(self,"conserved_sector",None):
        raise ValueError("conserved-sector mode (%s): inverse_solver='sweep' "
                "works on dense sites only; clear the sector with "
                "set_conserved_sector() or take inverse_solver='bicgstab'"
                %(self.conserved_sector,))
    return solver


def applyinverse_dmrg(self,A,wf,delta=None,maxn=None):
    """Return A^-1|wf>, by the session's BiCGSTAB (Chain::apply_inverse,
    pyitensor's _bicstab), which stops once the residual of A x = wf is
    at most delta*||wf||.

    delta is relative to ||wf||, for every caller. The sessions compare it
    with the absolute residual, and it used to be handed over as it
    stood, so the solve's relative accuracy was delta/||wf||: whenever
    ||wf|| is small -- a small operator applied to the ground state, which
    is how submode="CVM_explicit" builds its right-hand side -- the start
    x = wf already passed after one step. On (eps*Sz0, eps*Sz0) the
    spectrum was off by 3.6e-04 of its peak at eps=1e-2 and 1.2e-01 at
    1e-4 against 1.4e-06 at eps=1 (2026-09-25b audit, finding 13). The
    scaling is done here so that the compiled sessions need no rebuild. A
    unit-norm wf, which is what the shift-invert Arnoldi/IRAM solvers
    (algebra/arnolditk.py, arpacktk.mpsiram_shift_invert) and the
    stochastic trace hand in, sees no change;
    arpacktk.mpsiram_generalized hands in M_A*x, whose norm is not 1, and
    its delta= is now relative to that norm too. wf = 0 has the exact
    answer 0, returned as it is: the BiCGSTAB recurrence divides by zero
    on it.

    With the two-site sweeps (resolve_inverse_solver), delta is the same
    relative residual, now measured on the untruncated A x - wf, and maxn
    is not used: the sweeps stop after inverse_nsweeps."""
    from .multioperatortk.staticoperator import symbolic
    A = symbolic(A) # the terms of an MPO
    if delta is None: delta = self.cvm_tol # overwrite
    if maxn is None: maxn = self.cvm_nit # overwrite
    solver = resolve_inverse_solver(self,A)
    norm = np.sqrt(abs(wf.dot(wf).real)) # ||wf||, the scale of the residual
    if norm==0.: return wf.copy() # A^-1 0 = 0
    if solver=="sweep" and self.itensor_version in ("python",3) \
            and getattr(self,"conserved_sector",None):
        # the sweeps are dense only: on a copy without the sector, and the
        # answer, which A keeps in the sector, comes back into it. A small
        # term of A that leaves the sector would be lost there, so A is built
        # in the sector first, which refuses it as BiCGSTAB does
        self._session.build_operator(A.to_terms())
        full = self.clone()
        full.set_conserved_sector()
        return self.import_mps(full.applyinverse(A,full.import_mps(wf),
                                                 delta=delta,maxn=maxn))
    if _is_julia(wf):
        from .mpsjulialive.juliasession import Main
        if solver=="sweep": # mpsjulialive/implicit.jl, the same sweeps
            # expand the start where a term of A skips a site, as the
            # two-site evolution does
            from .timedependent import _skips_a_site, START_GSE_CUTOFF
            from .vevtk.mettsvev import GSE_ORDER
            from .mpsjulialive.timedependent import warn_refused_expansions
            kw = dict(gse_order=int(GSE_ORDER),
                    gse_cutoff=float(START_GSE_CUTOFF)) if _skips_a_site(A) \
                    else {}
            jlmps, history = Main.implicit_linear_solve(_julia_mpo(self,A),
                    wf.jlmps,float(delta*norm),_checked_nsweeps(self),
                    int(self.maxm),float(self.cutoff),**kw)
            warn_refused_expansions("applyinverse")
            history = [float(r) for r in history]
            if min(history)>delta*norm:
                import warnings
                warnings.warn("applyinverse (inverse_solver='sweep'): the "
                    "relative residual is %.1e after %d sweeps, above the "
                    "requested %.1e"%(min(history)/norm,len(history)-1,delta),
                    RuntimeWarning,stacklevel=3)
            return _julia_mps(self,jlmps)
        # mpsjulialive/bicgstab.jl, the same BiCGSTAB
        jlmps = Main.mps_bicgstab(_julia_mpo(self,A),wf.jlmps,
                float(delta*norm),int(maxn),int(self.maxm),float(self.cutoff))
        x = _julia_mps(self,jlmps)
        check_bicgstab(self,A,x,wf,norm,delta)
        return x
    self._session.set_sweep_params(self.maxm,self.nsweeps,self.cutoff,self.noise)
    self._session.set_verbose(self.verbose)
    self._session.set_mpomaxm(max(self.maxm,self.mpomaxm))
    if solver=="sweep": # pyitensor/implicit.py's linear_solve, and its
        # port Chain::apply_inverse_sweep on v3
        handle, history = self._session.apply_inverse_sweep(A.to_terms(),
                wf.cpp_handle,delta*norm,_checked_nsweeps(self))
        warn_sweep_residual(history,norm,delta)
        return mps.MPS(self,cpp_handle=handle).copy()
    push_compress_method(self)
    handle = self._session.apply_inverse(A.to_terms(),wf.cpp_handle,
            delta*norm,int(maxn))
    x = mps.MPS(self,cpp_handle=handle).copy()
    check_bicgstab(self,A,x,wf,norm,delta)
    return x


def _checked_nsweeps(self):
    """chain.inverse_nsweeps as an integer >= 1, or ValueError"""
    from .cvm import inverse_nsweeps
    return inverse_nsweeps(self)


def warn_sweep_residual(history,norm,delta):
    """The warning of applyinverse's two-site sweeps. history[0] is the
    residual of the start, the right-hand side itself, and the later
    entries those of the sweeps; the solve returns the start only when it
    already meets delta, and otherwise the swept iterate of smallest
    residual, so that is the residual reported."""
    history = [float(r) for r in history]
    res = history[0] if len(history)==1 else min(history[1:])
    if res>delta*norm:
        import warnings
        warnings.warn("applyinverse (inverse_solver='sweep'): the "
            "relative residual is %.1e after %d sweeps, above the "
            "requested %.1e"%(res/norm,len(history)-1,delta),
            RuntimeWarning,stacklevel=4)


# A BiCGSTAB solve stops on the residual of its own recurrence, which is
# built from truncated sums, and returned whatever it held after maxn
# iterations, without a word: on itensor_version=3, the default, z - H
# with z = E0 + 1 + 0.1i on 10 sites at maxm=12 came back with
# ||x||/||b|| = 3e64 (2026-11-21, the lead left open in docs/development.md
# since 2026-11-15, where "python" returned 3e73 of the peak in
# CVM_explicit). check_bicgstab measures the true relative residual once,
# warns above BICGSTAB_WARN times the requested delta, and raises above
# BICGSTAB_RAISE, where x is worse than x = 0. A converged solve measured
# 1.1e-5 at delta = 1e-5 (8 sites, maxm=30).
BICGSTAB_WARN = 10.
BICGSTAB_RAISE = 1.


def residual_norm_untruncated(self,A,x,b):
    """||A x - b|| for MPS x and b, nothing truncated where the backend
    allows it, by the routes check_bicgstab describes: the session's
    residual_norm on "python" and on v3 (with "deterministic" outside a
    conserved sector only),
    mpsjulialive's mps_residual_norm on julia_live, and on v2 and v3 in a
    sector the session's apply and sum with the maxm cap lifted and the
    cutoff at 0. Infinite for an x whose norm is not finite. The chain's
    maxm and cutoff, and the session's, are as before on return."""
    from . import vev
    julia = _is_julia(x)
    exact = None if julia else getattr(self._session,"residual_norm",None)
    if exact is not None and self.itensor_version==3 and \
            getattr(self,"conserved_sector",None) and \
            self.compress_method=="deterministic":
        exact = None # without the sketch v3's places dense blocks only
    old, oldcut = self.maxm, self.cutoff
    oldov = getattr(self,"_truncation_override",None)
    self.maxm, self.cutoff = vev._UNCAPPED, 0.
    # the sum below must not take a truncation_override in force
    self._truncation_override = (vev._UNCAPPED, 0.)
    try:
        if not julia:
            # the MPO of A is built at mpomaxm by every route
            self._session.set_sweep_params(self.maxm,self.nsweeps,
                    self.cutoff,self.noise)
            self._session.set_mpomaxm(max(self.maxm,self.mpomaxm))
        if (julia or exact is not None) and not np.isfinite(abs(x.dot(x))):
            res = np.inf # a diverged x: the SVDs of the exact routes would fail on it
        elif julia:
            from .mpsjulialive.juliasession import Main
            res = float(Main.mps_residual_norm(_julia_mpo(self,A),x.jlmps,
                    b.jlmps))
        elif exact is not None:
            res = float(exact(A.to_terms(),x.cpp_handle,b.cpp_handle))
        else:
            ax = applyoperator_dmrg(self,A,x)
            r = summps_dmrg(self,ax,b*(-1.))
            res = np.sqrt(abs(r.dot(r)))
    finally:
        self.maxm, self.cutoff = old, oldcut
        self._truncation_override = oldov
        if not julia: push_sweep_params(self)
    return res


def check_bicgstab(self,A,x,wf,norm,delta):
    """The true relative residual ||A x - wf||/||wf|| of a BiCGSTAB solve.
    On "python" and v3 it is the session's residual_norm, and on
    julia_live mpsjulialive's mps_residual_norm: A x formed with nothing
    truncated (or, with compress_method's sketch, only a weight of 1e-3),
    the direct sum with -wf, and the norm read off the
    orthogonality centre. The density-matrix apply and sum the sessions
    take by default have a floor set by ||A|| ||x||, and next to a level
    (||x|| >> ||wf||) it reads 1.0 on "python" and 0.54 on v3 for a true
    residual of 1.4e-7 and 2.4e-7 (8 sites, ||x||/||wf|| = 9e7). v2, and v3
    in a conserved sector without the sketch, apply and sum
    by the session's routes with the maxm cap lifted (as
    vev.energy_variance does) and the cutoff at 0, since a cutoff acts
    relative to ||A x||, about ||wf||, and its floor sqrt(cutoff) would
    reach 10*delta for a tight cvm_tol. Warns above BICGSTAB_WARN*delta,
    raises RuntimeError above BICGSTAB_RAISE or when it is not finite.
    Returns it."""
    old = self.maxm
    res = residual_norm_untruncated(self,A,x,wf)/norm
    remedy = ("raise maxm (now %d), or take inverse_solver=\"sweep\" on "
              "itensor_version=\"python\", 3 and \"julia_live\""%(old,))
    if not np.isfinite(res) or res>BICGSTAB_RAISE:
        raise RuntimeError("applyinverse (BiCGSTAB) did not converge: the "
            "relative residual ||A x - wf||/||wf|| of its answer is %.1e, "
            "so x is worse than x = 0; %s"%(res,remedy))
    if res>BICGSTAB_WARN*delta:
        import warnings
        warnings.warn("applyinverse (BiCGSTAB): the relative residual "
            "||A x - wf||/||wf|| is %.1e, above %g times the requested "
            "%.1e; %s"%(res,BICGSTAB_WARN,delta,remedy),
            RuntimeWarning,stacklevel=3)
    return res



def operator_norm(self,op,ntries=5,simplify=True,mode=None):
    """Given a certain operator, compute its norm.

    mode= picks the solver the random witness states are drawn from, so
    this (and is_zero_operator on top of it) really does take the same
    mode= as the rest of the API rather than raising TypeError on it.
    The ED route works unchanged: State supports both op*wf and
    wf.overlap(wf)."""
    from .multioperatortk.staticoperator import symbolic
    op = symbolic(op) # the terms of an MPO
    if simplify: op = op.simplify() # simplify the operator
    out = [] # empty list
    for i in range(ntries):
        if mode is None: wf = self.random_mps() # random wavefunction
        else: wf = self.random_mps(mode=mode)
        wf = op*wf # apply the operator
        o = (wf.overlap(wf)).real
        out.append(o)
    return np.mean(out) # return the norm



# An MPO with more terms than this is not written out by is_hermitian()
WRITTEN_OUT_TERMS = 20000
# The mean of ||(O-O^dagger)m||^2 over the states m of a sector below which O is
# Hermitian, over the sum of the squared coefficients of O-O^dagger. The rounding
# of a zero that is not proven gives about 1e-16 of it on v3
SECTOR_HERMITIAN_TOL = 1e-13


def is_hermitian(self,op):
    """Given a certain operator, check if it is Hermitian.

    Symbolically first: multioperatortk/canonical.py rewrites
    op-op.get_dagger() into a canonical form, in which an ordinary
    Hamiltonian cancels term by term, and that cancellation is a proof,
    so the numerical probe below never runs for one. It is one-sided
    (see that module's docstring for the three things it cannot see),
    so a failure to cancel falls through to the probe rather than being
    reported as non-Hermitian.

    The probe only needs to tell "dh := op-op.get_dagger() is exactly zero"
    apart from "dh is a genuine nonzero operator" -- it does not need its
    witness wavefunction to be numerically accurate, so building that
    witness (and applying dh to it) at the caller's *production* bond
    dimension self.maxm, as this used to do unconditionally, is pure
    waste: confirmed directly via cProfile, this check alone accounted
    for 31%-38% of gs_energy()'s own total wall time on representative
    chains (n=16/maxm=60: 0.275s of 0.881s; n=24/maxm=100: 1.108s of
    2.906s), dominated by random_mps()'s own MPS-sum compression sweep
    and applyoperator's MPO-application compression sweep, both bounded
    by self.maxm. A nonzero dh applied to *any* generic random state --
    even a low-bond-dimension one, down to a plain product state -- has
    overwhelming probability of nonzero norm: dh acts through the same
    fixed set of local terms regardless of the witness's bond dimension,
    and an exact cancellation on one specific low-entanglement witness
    state is a measure-zero coincidence for generic coefficients, no
    more or less likely than at self.maxm's own scale (this was already
    a single-random-sample probabilistic witness, not an exhaustive
    proof, even before this change). So the witness here is built and
    probed at a small, fixed bond dimension instead of self.maxm,
    restored immediately after via try/finally."""
    from . import multioperator
    from .multioperatortk.staticoperator import StaticOperator
    tol = 1e-4 # legacy absolute threshold, for an operator of unknown scale
    cutoff = max(1e-16,float(self.cutoff)) # the error of a truncated MPO
    whole = None
    if isinstance(op,StaticOperator):
        # an MPO is judged by its terms, in the units of its coefficients: with
        # the absolute threshold a loss of 1e-2 was dropped by gs_energy()
        # (2026-12-27 hole hunt, finding 27)
        if op.number_of_terms()<=WRITTEN_OUT_TERMS: op = op.multioperator()
        else: whole = op # a product of long sums, judged as an MPO
    if isinstance(op,multioperator.MultiOperator):
        # Hermiticity does not depend on units, so decide it on op/cmax,
        # cmax the largest raw coefficient. The threshold below used to be
        # an absolute 1e-4 on ||(op-op^dagger)w||^2, which called any
        # anti-Hermitian part below about 1e-2 Hermitian: a whole operator
        # written in small units, or an O(1) Hamiltonian with a weak loss
        # term, whose decay rate Hermitian DMRG then dropped (2026-09-24c
        # audit, finding 12). The symbolic proof no longer needs the
        # rescaling, since canonical.py's near-zero test is relative to the
        # operator's own coefficients (2026-09-25 audit, clean-threshold);
        # the witness tolerance below is absolute and still does.
        cmax = max([abs(t[0]) for t in op.op]+[0.])
        if cmax==0.: return True # the zero operator
        op = op*(1./cmax)
        if op.is_hermitian(): return True # proven symbolically, no witness needed
        # For a Hermitian op the MPO of op-op^dagger cancels exactly in
        # floating point (identical terms accumulate to 0), so the probe
        # reads exactly 0 there, and this tolerance only has to sit above
        # roundoff: it resolves an anti-Hermitian part down to about 1e-10
        # of the largest coefficient.
        tol = 1e-20
    op = op - op.get_dagger()
    if getattr(self,"conserved_sector",None) and \
            self.itensor_version in (3,"python","julia_live"):
        # by the norm over the whole sector. A random state of a long chain is
        # one product state here, and a loss on one site annihilates most of
        # them: with one electron on 40 sites the loss was missed in 19 of 20
        # calls (2026-12-27 hole hunt, review of finding 27)
        if whole is not None:
            return not op.sector_norm2()>cutoff*whole.sector_norm2()
        op = op.simplify()
        size = sum(abs(t[0])**2 for t in op.op)
        return not toMPO(self,op).sector_norm2()>toMPO(self,1.).sector_norm2()\
                *max(1e-20,SECTOR_HERMITIAN_TOL*size)
    old_maxm = self.maxm
    self.maxm = min(old_maxm, 8)
    # ...and a bond dimension of 1 outright on a long chain: the witness is
    # built as a sum of two random states truncated back to self.maxm, and
    # every bond of that sum discards weight, so its surviving norm decays
    # roughly geometrically with the number of sites until it falls under
    # MPS.normalize()'s 1e-8 floor (which returns None -- see below). A
    # bond-dimension-1 witness truncates nothing and is explicitly enough
    # here, per this function's own docstring.
    if self.ns > 24: self.maxm = 1
    try:
        wf = self.random_mps() # random wavefunction, small bond dimension
        if wf is None:
            # random_mps() builds its witness as a *sum* of two random
            # states truncated to self.maxm, and MPS.normalize() returns
            # None (with a warning) below its own 1e-8 norm floor. Each
            # bond of that sum discards weight, so the surviving norm
            # falls off roughly geometrically with chain length, and past
            # ~40 sites it can land under the floor -- worst for a chain
            # in conserved-sector mode, whose start state is deliberately
            # a sum of near-orthogonal product states and so has no small
            # low-rank approximation at all. Confirmed directly: a
            # 40-site Heisenberg chain with set_conserved_sector(Sz=0)
            # crashed here every time, the same chain without a sector
            # only occasionally. A bond-dimension-1 witness is immune (no
            # truncation happens at all) and is explicitly enough for
            # this probe -- see this function's own docstring.
            self.maxm = 1
            wf = self.random_mps()
            if wf is None: return True # no usable witness: treat as Hermitian
        if whole is not None: # against its size on the witness, not the sum of
            # its coefficients, which is orders of magnitude larger
            size = whole*wf
            tol = cutoff*size.dot(size).real
        wf = op*wf # apply the operator (the result is not normalized)
        # a witness that op-op^dagger annihilates is exactly what a
        # Hermitian op looks like here
        if wf is None: return True
        norm = (wf.dot(wf)).real
    finally:
        self.maxm = old_maxm
        # the witness went through applyoperator_dmrg, which sent the
        # probe's maxm to the session; a caller that had already sent its
        # own sweep parameters would otherwise run at 8 (v3 CLIK did)
        session = getattr(self,"_session",None)
        if session is not None and hasattr(session,"set_sweep_params"):
            push_sweep_params(self)
    return not norm>tol






from .algebra.arnolditk import mpsarnoldi
from .algebra.arnolditk import lowest_energy as lowest_energy_arnoldi
from .algebra.arnolditk import lowest_energy_non_hermitian as lowest_energy_non_hermitian_arnoldi
from .algebra.arnolditk import gram_smith_single

from .algebra.arpacktk import mpsiram
from .algebra.arpacktk import lowest_energy as lowest_energy_iram
from .algebra.arpacktk import lowest_energy_non_hermitian as lowest_energy_non_hermitian_iram
from .algebra.arpacktk import excited_states as mps_excited_states
from .algebra.arpacktk import mpsiram_shift_invert
from .algebra.arpacktk import shift_invert_excited_states
from .algebra.arpacktk import mpsiram_generalized
from .algebra.arpacktk import generalized_excited_states

# IRAM (algebra/arpacktk.py, ported from ARPACK) is the default MPS
# Arnoldi solver: it reuses its compressed Krylov subspace across
# restarts instead of rebuilding it from scratch, needing fewer H|psi>
# applications than arnolditk's explicit-restart Arnoldi on most spectra
# -- see examples/non_hermitian/arnoldi_vs_iram_benchmark. The _arnoldi
# and _iram suffixed names above stay available for explicit selection or
# head-to-head comparison; these bare names are the new default.
lowest_energy = lowest_energy_iram
lowest_energy_non_hermitian = lowest_energy_non_hermitian_iram


def toMPO(self,H,mode="DMRG"):
    """Transport an operator, or a number c for c times the identity, into
    a matrix-product operator"""
    if mode=="DMRG":
        if isnumber(H): H = obj2MO(H)
        if self.itensor_version in (2,3,"python"):
            from .multioperatortk.staticoperator import StaticOperator
            if isinstance(H,StaticOperator): return H.on_chain(self)
            return StaticOperator(H,self)
        elif self.itensor_version=="julia_live":
            from .mpsjulialive.mpo import MPO
            return MPO(H,MBO=self)
        else: raise NotImplementedError("toMPO is not implemented for "
                "itensor_version="+repr(self.itensor_version))
    elif mode=="ED":
        from .edtk.edchain import EDOperator
        return EDOperator(H,self.get_ED_obj())
    else: raise ValueError("Unrecognized mode "+repr(mode))



def conjugate_mps(self,wf):
    """Return the complex conjugate of a wavefunction"""
    wf = mpsinterop.common_one(self,wf)
    if _is_julia(wf):
        from .mpsjulialive.juliasession import Main
        return _julia_mps(self,Main.conj_mps(wf.jlmps))
    handle = self._session.conjugate(wf.cpp_handle)
    return mps.MPS(self,cpp_handle=handle).copy()


from .mpsalgebratk.trace import trace
from .mpsalgebratk.trace import inverse_trace


from .mpsalgebratk.disentangle import disentangle_manifold


from .mpsalgebratk.hadamard import hadamard_product
from .mpsalgebratk.hadamard import elementwise_map
from .mpsalgebratk.hadamard import participation_entropy




