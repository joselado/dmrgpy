# compute vacuum expectation values using multioperators

from . import multioperator

import numpy as np

def power_vev(self,wf=None,n=4,X=None,**kwargs):
    """The first n moments <wf|X^k|wf>, k = 0..n-1, of a Hermitian X:
    <X^i wf|X^i wf> for k = 2i and <X^i wf|X^(i+1) wf> for k = 2i+1, so
    n//2 applications of X. An odd n used to return n-1 of them, and the
    maximum-entropy density of n=5 was that of n=4 (2026-12-13 audit)."""
    if wf is None: wf = self.get_gs(**kwargs) # ground state
    wfs = [wf.copy()] # X^i |wf>, i = 0..n//2
    wfi = wf.copy()
    for i in range(n//2): # the highest power read below is n//2
        wfi = X*wfi
        wfs.append(wfi.copy()) # apply the operator
    out = [0.0j for i in range(n)] # output
    for k in range(n):
        i = k//2
        out[k] = wfs[i].dot(wfs[i+k%2])
    return np.array(out)



def multi_vev(self,MO,wf=None,npow=1,T=0.):
    """
    Compute a VEV using multioperators

    For npow>1 the operator is applied npow-1 times, each application
    truncated to the chain's maxm and cutoff, so <MO^npow> carries that
    truncation: below the state's own bond dimension times the MPO's, the
    number depends on maxm (2026-09-24c audit, finding 7). The energy
    variance, where that error is the whole answer, goes through
    energy_variance() below instead.
    """
    # No **kwargs: an unknown keyword raises TypeError. One used to be
    # swallowed here, so vev(O,T=2.0) returned the T=0 value, -0.2277 for an
    # exact thermal -0.0345 (2026-10-23 hole hunt, finding 2).
    if T!=0.:
        if wf is not None:
            raise ValueError("vev: wf= and T>0 exclude each other")
        from .thermalmps import thermal_vev
        return thermal_vev(self,multioperator.obj2MO(MO),T,npow=npow)
    MO = multioperator.obj2MO(MO,name="vev_multioperator")
    if MO.name!="vev_multioperator": raise RuntimeError("multi_vev: operator name was not set by obj2MO, got %r" % MO.name)
    if npow==0: return 1.0
    if wf is None: wf = self.get_gs() # get the ground state
    else:
        # the ray x/||x||, as every backend reads an explicit state; a zero
        # state raises ValueError here, where v3 returned NaN and "python"
        # raised ZeroDivisionError (2026-12-06 hole hunt, edstate-1)
        from .groundstate import unit_copy
        from . import mpsinterop
        # a state of another backend, session or storage, on this chain's
        # current sites first (in its sector when one is set)
        wf = unit_copy(mpsinterop.native(self,wf))
    self._session.set_sweep_params(self.maxm,self.nsweeps,self.cutoff,self.noise)
    self._session.set_verbose(self.verbose)
    self._session.set_mpomaxm(max(self.maxm,self.mpomaxm))
    c = self._session.vev(MO.to_terms(),wf.cpp_handle,npow=int(npow))
    return c


# A bond-dimension cap for an MPO application that is meant not to truncate
# at all: the result's bond dimension is bounded by the MPO's times the
# state's, far below this, so only the cutoff acts.
_UNCAPPED = 1000000


def energy_variance(self,h,wf=None):
    """<wf|(H-<H>)^2|wf> on a DMRG session backend, as ||(H-<H>)|wf>||^2.

    vev(H,npow=2) applies H to the state truncated to the chain's maxm and
    returns <wf|H|trunc(H|wf>)>, and <H^2>-<H>^2 is then a difference of two
    numbers of order E0^2 whose error is set by that truncation: a state
    solved and measured at the same maxm reported its variance 10 to 51
    times too low, one wider than maxm reported it at order one (2026-09-24c
    audit, finding 7). Subtracting <H> first makes the applied vector the
    small residual itself, so the relative cutoff acts on its own norm, and
    the application runs uncapped, so maxm does not act at all. Building
    H^2 as one MPO instead is exact too but O(L^3) to construct on
    "python" (302 s against 1.8 s at 80 sites).

    julia_live has no session, so its own energy_variance (mpsjulialive/
    vev.py) computes the same quantity and only the chain's maxm is put
    back afterwards."""
    if self.itensor_version=="julia_live":
        from .mpsjulialive.vev import energy_variance as ev_jl
        return ev_jl(self,h,wf=wf)
    if wf is None: wf = self.get_gs()
    else:
        from . import mpsinterop
        wf = mpsinterop.native(self,wf) # once, for every read below
    # the chain's own H: from the MPO the session holds, when that number
    # is above its rounding
    from .groundstate import session_energy_variance
    var = session_energy_variance(self,h,wf)
    if var is not None: return var
    from .multioperatortk.staticoperator import symbolic
    h = symbolic(h)
    e = multi_vev(self,h,wf=wf)
    dh = h - e*multioperator.identity()
    old = self.maxm
    self.maxm = _UNCAPPED
    try:
        out = multi_vev(self,dh,wf=wf,npow=2)
    finally:
        self.maxm = old
        self._session.set_sweep_params(self.maxm,self.nsweeps,self.cutoff,self.noise)
        self._session.set_mpomaxm(max(self.maxm,self.mpomaxm))
    return out


def vev(*args,**kwargs):
    return multi_vev(*args,**kwargs)













