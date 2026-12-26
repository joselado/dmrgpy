from .algebra.kpm import generate_profile
import numpy as np


def refuse_unknown_keywords(where,kwargs,hint=None):
    """Raise TypeError naming every keyword in kwargs, the ones no route
    of `where` reads. A **kwargs sink here used to answer for the ground
    state when the state was misspelled (wf0= for wf=) on DMRG, while ED
    raised, and maxent ignored delta=, n= and kernel= (2026-12-13 hole
    hunt). The same words on every backend."""
    if not kwargs: return
    msg = "%s: unknown keyword(s) %s" % (where,", ".join(sorted(kwargs)))
    if "wf0" in kwargs: msg += "; the state to measure is passed as wf="
    if hint is not None: msg += "; "+hint
    raise TypeError(msg)



def refuse_non_hermitian(X_is_hermitian):
    """P(x) is a density of the real values of X, so a non-Hermitian X has
    none; ED gave a curve for it and DMRG a TypeError."""
    if not X_is_hermitian: raise ValueError(
        "get_distribution: X is not Hermitian, so it has no distribution "
        "of real values")


# The half width of the Chebyshev window in units of the broadening, at
# least: below it the moments are too few and the line loses the width delta.
WINDOW_FLOOR = 5.0


def window_scale(scale,edge,delta):
    """The half width of the Chebyshev window |x|<scale for a scale= that
    the caller gives, on every backend: at least WINDOW_FLOOR*delta, and
    ValueError when a value of X, the largest being edge, lies above 0.95 of
    it. The curve is not returned there, and a value of X outside the window
    has moments that are not those of a density: DMRG returned an integral
    of 0.005 to 0.3, or below zero, for an exact 1."""
    scale = max(scale,WINDOW_FLOOR*delta)
    if edge>0.95*scale:
        raise ValueError("get_distribution: scale=%g holds the values of X up "
                "to %.4g, and X reaches %.4g; give scale=%.4g or more, or "
                "leave it out" % (scale,0.95*scale,edge,edge/0.9))
    return scale


def get_distribution(self,**kwargs):
    """
    Compute a dynamical correlator using the KPM-DMRG method
    """
    from .kpmdmrg import general_kpm
    return general_kpm(self,**kwargs)



def get_distribution_moments(self,**kwargs):
    """
    The raw Chebyshev moments of the rescaled operator X, as the tuple
    (mus, shift, scale): a point x' of the rescaled axis is the value
    (x'+shift)*scale of X, on DMRG.
    """
    from .kpmdmrg import general_kpm_moments
    return general_kpm_moments(self,**kwargs)



def get_distribution_maxent(self,X=None,wf=None,
        n=10,x=None,bnds=[-3.0,3.]):
    """
    Compute a distribution using a maximum-entropy method: the smoothest
    distribution with the first n moments <wf|X^k|wf>, k = 0..n-1. With
    few moments it shows the envelope of the distribution, not its
    separate peaks. Returns (x, p(x)), normalized to <wf|wf>.

    X: a Hermitian operator. wf: the state (default the ground state).
    n: the number of moments (default 10).
    bnds: the interval [a,b] that holds the distribution (default [-3,3]).
    x: the points at which p is returned (default 300 points on [-1,1]).
    """
    if wf is None: wf = self.get_gs() # get wavefunction
    from .vev import power_vev
    return _maxent_from_moments(power_vev(self,n=n,X=X,wf=wf).real,bnds,x)


def _maxent_from_moments(mu,bnds,x):
    """(x, p(x)) of get_distribution_maxent from the moments mu."""
    from .maxenttk.pymaxent import reconstruct
    scale = mu[0] # scale of the problem (1 for probabilities)
    mu = mu/scale # normalize
#    mu = [self.vev(X,npow=i).real for i in range(n)] # compute moments
    sol, lambdas = reconstruct(mu,bnds=bnds)
    if x is None: x = np.linspace(-1.,1.,300)
    return x,sol(x)*scale


def dynamical_correlator_positive_defined(self,name=None,
        es=np.linspace(-1.0,5.0,400),n=6,bnds=None,mode="DMRG",**kwargs):
    """Return a dynamical correlator that is positive defined, the
    maximum-entropy density with the first n moments of (H-E0) in B|GS>.
    It has no broadening and no kernel: delta= and kernel= are refused,
    and so is any other keyword it does not read.

    bnds: the interval [a,b] of energies w that holds the spectrum, in the
    units of H. The default is [-b/50,b] with b twice the ratio of the last
    two moments, the energy at which the highest one has its weight."""
    if kwargs:
        refuse_unknown_keywords("get_dynamical_correlator(submode=\"maxent\")",
                kwargs,hint="it takes name=, es=, n= (the number of "
                "moments) and bnds= (the energy interval of the "
                "spectrum), and has no broadening and no kernel")
    if name is None:
        raise TypeError("get_dynamical_correlator(submode=\"maxent\"): "
                "name=(A,B) is required")
    from .operatornames import require_symbolic
    A,B = [require_symbolic(x,"submode='maxent'") for x in name]
    # canonical.is_dagger_pair rather than (A-B.get_dagger()).is_zero():
    # get_dagger() leaves an operator name it does not recognize exactly
    # as it found it, so such an operator cancels against its own
    # "dagger" and passes this test whatever it is, which is the one
    # thing this test exists to catch. is_dagger_pair refuses instead
    # when either side names something whose adjoint is unknown.
    from .multioperatortk import canonical
    if not canonical.is_dagger_pair(A,B):
        raise ValueError("dynamical_correlator_positive_defined needs "
                "name=(A,B) with A = B^dagger, which could not be "
                "established for this pair: the distribution it "
                "reconstructs is only positive definite then")
    e0 = self.gs_energy(mode=mode) # ground state energy
    from .multioperatortk.staticoperator import symbolic
    h0 = symbolic(self.hamiltonian)-e0*(1.+0j) # shift Hamiltonian
    wf = self.get_gs(mode=mode) # get ground state
    low = 0. # of the lowest level, counted from the state measured
    if mode=="ED":
        # gs_energy() of ED is the lowest eigenvalue also after set_gs(),
        # and the energies are counted from the one of the state
        shift = (wf.dot(h0*wf)/wf.dot(wf)).real
        h0,e0 = h0-shift*(1.+0j),e0+shift
        low = self._ed_reader().lowest_energy()-e0
    from .vev import power_vev
    mu = power_vev(self,n=n,X=h0,wf=B*wf).real
    if bnds is None:
        from .groundstate import energy_scale
        b = 2.0*mu[-1]/mu[-2] if n>2 and mu[-2]>0.0 else 0.0
        if not b>1e-8*energy_scale(self,e0): b = 5.0*energy_scale(self,e0)
        bnds = (-0.02*b,b)
        if low<-1e-8*energy_scale(self,e0): # not the lowest state of H, so
            # there are lines below zero, and the moments give no edge
            from .algebra import algebra
            top = -algebra.lowest_eigenvalues(
                    -self._ed_reader().get_hamiltonian(),n=1)[0]-e0
            pad = 0.02*(top-low)
            bnds = (low-pad,top+pad)
    return _maxent_from_moments(mu,bnds,es)

