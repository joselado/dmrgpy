import scipy.sparse.linalg as slg
from ..algebra import kpm
from ..algebra import algebra
import numpy as np
from .edchain import State
from ..distribution import (WINDOW_FLOOR, refuse_non_hermitian,
                            refuse_unknown_keywords, window_scale)

_METHOD_KEYWORDS = {"KPM":("scale","delta","xs"),
                    "INV":("scale","delta","mode")}

def get_distribution(self,X=None,wf=None,method="KPM",T=0.,**kwargs):
    """Get a certain distribution, of the ground state or of the state wf.

    The norm of wf is kept, as on DMRG: the density integrates to
    <wf|wf>. A state of another conserved sector is refused by
    state_vector, as by vev (2026-12-13 hole hunt: a state of 2Sz=+2 read
    after set_conserved_sector(Sz=-2) gave a first moment of -0.046 for
    the true 0.356, silently). Keywords no route reads raise TypeError
    before any solve, in the words of the DMRG route."""
    if method not in _METHOD_KEYWORDS:
        raise ValueError("get_distribution: unknown method %r on ED, "
                "expected one of %s" % (method,", ".join(_METHOD_KEYWORDS)))
    refuse_unknown_keywords("get_distribution",
            {k:v for k,v in kwargs.items() if k not in _METHOD_KEYWORDS[method]})
    if T>0.: # the average over the eigenstates, of the sector if one is set
        h = self.get_hamiltonian()
        if not algebra.is_hermitian(h): raise NotImplementedError(
            "get_distribution: T>0 is implemented for a Hermitian H only")
        from .eigenblocks import all_pairs
        be = all_pairs(self)
        p = np.exp(-(be.e-np.min(be.e))/T)
        p = p/np.sum(p)
        if method=="KPM": # one axis for all of the states
            kwargs["scale"] = _kpm_scale(self.get_operator(X),
                                         kwargs.get("scale","auto"),
                                         kwargs.get("delta",1e-1))
        out = 0.
        for idx,us,_,ws in be.states(be.e,np.where(p<1e-14,0.,p)):
            for u,w in zip(us.T,ws):
                v = np.zeros(be.dim,dtype=np.complex128)
                v[idx] = u
                x,y = get_distribution(self,X=X,wf=State(v,self),
                                       method=method,**kwargs)
                out = out + w*y
        return x,out
    if wf is None: wf = self.get_gs_array() # ground state
    else: wf = self.state_vector(wf,what="get_distribution")
    X = self.get_operator(X)
    if X is not None: refuse_non_hermitian(algebra.is_hermitian(X))
    if method=="KPM":
      return distribution_kpm(wf,X=X,**kwargs)
    if method=="INV":
      return distribution_inversion(wf,X=X,**kwargs)


def _kpm_scale(M,scale,delta):
    """Half the width of the Chebyshev window of the values of M: 10, or
    wider when the largest value |x| of M needs it ("auto", the default),
    2 max|x| (None), or the one given (distribution.window_scale). It is
    WINDOW_FLOOR*delta or more in every case, which an M that is zero or
    small against delta needs."""
    edge = np.max(np.abs([algebra.hermitian_edge(M)[0],
                          algebra.hermitian_edge(M,which="LA")[0]]))
    if scale is None: return max(2.*edge,WINDOW_FLOOR*delta)
    if isinstance(scale,str): return max(10.0,edge/0.9,WINDOW_FLOOR*delta)
    return window_scale(scale,edge,delta)


def distribution_kpm(wf0,X=None,scale="auto",
        delta=1e-1,xs=None):
    """Compute P(x) = <0|delta(x-X)|0> using the KPM, a density in x that
    integrates to <0|0> = 1 on a normalized state, returned on its own
    grid or at the points xs if given. scale as in _kpm_scale."""
    if X is None: raise ValueError("distribution_kpm: operator X must be provided")
    M = X # assign
    vi = wf0 # first wavefunction
    vj = wf0 # second wavefunction
    scale = _kpm_scale(M,scale,delta)
    n = int(scale/delta) # number of polynomials
    # dm_vivj_energy returns pi/scale times the density (see its
    # docstring), so the normalization back is scale/pi, not 1/pi alone:
    # dividing by pi only used to leave a distribution integrating to
    # exactly 1/scale (0.1 at the default scale=10). With xs given it is
    # evaluated there directly, through dm_vivj_energy's own x= branch,
    # rather than interpolated off its grid; the interpolation this
    # replaces read .real twice, so the imaginary part of the result was
    # a copy of the real part. Finding 3 of
    # docs/audit_2026_09_24_hole_hunt.md.
    (xs2,ys2) = kpm.dm_vivj_energy(M,vi,vj,scale=scale,
                                npol=n*4,ne=n*10,x=xs)
    return xs2,ys2*scale/np.pi # return correlator


def distribution_inversion(wf0,X=None,scale=10.0,
        delta=2e-1,mode="full"):
  """Calculate a correlation function SiSj in a frequency window |x|<scale,
  None and "auto" as in _kpm_scale"""
  if scale is None or isinstance(scale,str): scale = _kpm_scale(X,scale,delta)
  es=np.linspace(-scale,scale,5*int(scale/delta))
  ## default method
  iden = np.identity(X.shape[0],dtype=np.complex128) # identity
  out = []
  for e in es: # loop over energies
      if mode=="full": # using exact inversion
        g1 = algebra.inv(iden*(e+1j*delta)-X)
        g2 = algebra.inv(iden*(e-1j*delta)-X)
        g = 1j*(g1-g2)/2./np.pi
        op = g # operator
        o = algebra.braket_wAw(wf0,op) # correlator
#      elif mode=="cv": # correction vector algorithm
#          o1 = solve_cv(h0,wf0,A,B,e+e0,delta=delta) # conjugate gradient
#          o2 = solve_cv(h0,wf0,A,B,e+e0,delta=-delta) # conjugate gradient
#          o = 1j*(o1 - o2)/2. # substract
      else: raise ValueError("distribution_inversion: unknown mode %r" % mode) # not recognised
      out.append(o)
  return es,np.array(out) # return result

