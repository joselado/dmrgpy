

import warnings

import numpy as np
from ..multioperatortk.staticoperator import symbolic


# the submodes that need real levels, with the reason. For a Hermitian H each
# one converges to the Lorentzian density that the resolvent gives.
HERMITIAN_ONLY = {
    "TD": "the real-time integral diverges once a level is more than delta "
          "away from E_0 in its imaginary part",
    "TDZ": "the contour needs the real-time integral, which diverges once a "
           "level is more than delta away from E_0 in its imaginary part",
    "TASK": "its Lanczos recursion needs a Hermitian H",
    "ROOTN": "its Lanczos recursion needs a Hermitian H",
    "CVMimag": "the levels are off the real axis, so the resolvent far above "
               "it does not continue to the one at delta",
    "SECTOR": "its Lehmann sum needs orthogonal eigenstates",
}
# the keywords that do not belong to one submode
COMMON = ("name","es","delta","T","wf0","manifold","dex","submode","info")
# those of the non-Hermitian KPM. E_max alone names it: kernel= is a keyword
# of the Hermitian KPM too, whose curve is the density along the real axis
KPM_KEYWORDS = ("E_max","n","kernel")


def resolvent_route(self,mode,kwargs):
    """The keywords of a call of get_dynamical_correlator, with
    submode="CVM", the resolvent, in place of a submode that has no
    non-Hermitian version when H is not Hermitian, and in place of the
    default one, whose KPM gives a density per area of the complex plane.
    It warns naming the switch."""
    submode,T = kwargs.get("submode"),kwargs.get("T",0.)
    if submode is None:
        if mode=="ED" and T>0.: return kwargs # the exact sum
        if "E_max" in kwargs: return kwargs
        reason = ("the default submode='KPM' gives a density per area of the "
                  "complex plane there")
    elif submode in HERMITIAN_ONLY: reason = HERMITIAN_ONLY[submode]
    elif submode=="EX" and T>0.:
        reason = "its thermal sum needs orthogonal eigenstates"
    else: return kwargs
    if self.hamiltonian is None: return kwargs # refused later, by name
    from ..sectorpair import changes_charge,hermitian_beyond
    if changes_charge(self,kwargs.get("name")): hermitian = hermitian_beyond(self)
    else: hermitian = self.is_hermitian(self.hamiltonian)
    if hermitian: return kwargs
    if kwargs.get("return_poles"):
        raise NotImplementedError("get_dynamical_correlator: submode=%r has no "
                "poles to return for a non-Hermitian Hamiltonian: %s"
                %(submode,reason))
    out = {k:v for k,v in kwargs.items() if k in COMMON}
    left = sorted(set(kwargs)-set(out))
    out["submode"] = "CVM"
    warnings.warn("get_dynamical_correlator: the Hamiltonian is not Hermitian "
            "and %s, so submode='CVM', the resolvent at each frequency, is "
            "used instead%s. A level whose imaginary part is more than delta "
            "away from that of E_0 has no weight in its integral"%(reason if submode is None
                              else "submode=%r has no version for it (%s)"
                              %(submode,reason),
            "" if not left else ", without the keyword(s) "+", ".join(left)),
            RuntimeWarning,stacklevel=3)
    return out


def dynamical_correlator_cvm_explicit(self,name=None,
        delta=1e-1,es=np.linspace(0.,5.0,300),info=False):
    """
    Compute the dynamical correlator by explicitly inverting (z-H) at
    z = omega+E0 +- i*delta, i.e. the most literal possible transcription
    of the correction-vector method -- which is what makes it the
    cross-check for a suspicious submode="CVM" curve.

    Returns dmrgpy's house convention (see src/dmrgpy/dynamics.py's
    module docstring), the complex Lehmann density

        i*(G^R - G^A)/(2*pi),   G^R/G^A = <GS|A (w+E0 +- i*delta-H)^-1 B|GS>

    so the same numbers submode="CVM"/"KPM"/"ROOTN"/"EX" return, as the
    user guide promises, for any pair (A,B): (z-H) is inverted against
    B|GS> and the result dotted with A^dagger|GS>, which is <GS|A.

    It used to invert against A^dagger|GS> and dot with B|GS>, i.e. to
    compute <GS|B^dagger (z-H)^-1 A^dagger|GS>, the density of the adjoint
    pair (B^dagger,A^dagger), and so it refused every pair but A^dagger ==
    B, where the two coincide. That gate was an absolute test on a squared
    norm (Many_Body_Chain.is_zero_operator's 1e-4, EDchain's 1e-8 on
    Tr(D D^dagger)), which admitted any pair of small enough operators and
    returned the adjoint pair's curve for it: 2.004 of the peak off for
    (1e-2*Sx0, 1e-2*Sy1) on every DMRG backend, 2.064 for (1e-5*Sx0,
    1e-5*Sy1) on a 6-site non-Hermitian ED chain (2026-09-25b audit,
    finding 16). With the two vectors the right way round the formula
    holds for every pair, so there is no gate left to get wrong; for an
    adjoint pair the two vectors are the same state and nothing changed.
    On a non-Hermitian H, <GS| is still the conjugate of the same right
    eigenvector on both sides, as it always was here.
    """
    A,B = name[0],name[1]
    # On "python" and v3 the direct sweeps of cvmexplicit.py, with the
    # bond dimension cvm_maxm of their own, exact B|GS> and a certificate
    # per frequency; a sector or a compiled operator keeps the route
    # below, and says so.
    from .. import cvmexplicit
    direct, why = cvmexplicit.applies(self,A,B)
    if direct:
        return cvmexplicit.dynamical_correlator(self,A,B,es,delta,info=info)
    if why is not None:
        import warnings
        warnings.warn("CVM_explicit: %s, so the correlator takes "
            "applyinverse at the chain's maxm instead of the direct sweeps "
            "at cvm_maxm, with no certificate"%why,RuntimeWarning,
            stacklevel=3)
    return dynamical_correlator_of_state(self,self.get_gs(),
            self.gs_energy(),name=name,delta=delta,es=es,info=info)


def dynamical_correlator_of_state(self,wf,e0,name=None,delta=1e-1,
        es=np.linspace(0.,5.0,300),info=False):
    """The density of dynamical_correlator_cvm_explicit for the unit state
    wf with its frequencies measured from e0, by applyinverse: <wf| is the
    conjugate of wf, and e0 its own energy <wf|H|wf>, complex for a
    non-Hermitian H."""
    A,B = name[0],name[1]
    wfa = A.get_dagger()*wf # A^dagger|GS>, whose conjugate is <GS|A
    wfb = B*wf # B|GS>
    def f(e,delta): # <GS|A (z-H)^-1 B|GS>, z = w+E0+i*delta
        wfi = self.applyinverse(-symbolic(self.hamiltonian)+(e0+e+1j*delta),wfb)
        return wfa.dot(wfi) # return result
#    from .analyticcontinuation import imag2real
    outz = np.array([f(z,delta) - f(z,-delta) for z in es]) # complex axis
    # outz = G^R - G^A, so the house convention is i*outz/(2*pi). This
    # used to return 1j*outz/np.pi, i.e. exactly TWICE the spectral
    # function it is documented to share with submode="CVM" -- the 1/2
    # that turns the two-sided resolvent difference into Im G was simply
    # missing, and no test ever compared the two submodes' amplitudes
    # (measured ratio 2.0001 against the exact ED reference on every
    # backend). The np.abs() that wrapped it is gone too: it was a no-op
    # on a Hermitian chain with an adjoint pair, the only case the old
    # gate admitted, and on a genuinely non-Hermitian H it discarded the
    # phase of a quantity every other submode returns complex. (2026-09
    # audit, finding #11.)
    out = 0.5j*outz/np.pi
    if info:
        return es,out,dict(route="applyinverse",omega=list(np.asarray(es)),
                           backend=getattr(self,"itensor_version","ED"))
    return es,out




dynamical_correlator_non_hermitian = dynamical_correlator_cvm_explicit






