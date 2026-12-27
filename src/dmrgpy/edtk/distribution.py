import scipy.sparse as sp
import scipy.sparse.linalg as slg
from ..algebra import kpm
from ..algebra import algebra
import numpy as np
from ..distribution import (WINDOW_FLOOR, refuse_non_hermitian,
                            refuse_unknown_keywords, window_scale)

_METHOD_KEYWORDS = {"KPM":("scale","delta","xs","kernel","hodc_order",
                           "hodc_eta","A","B"),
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
    if method=="KPM": return distribution_kpm(self,X,wf=wf,T=T,**kwargs)
    X = _operator(self,X)
    if T>0. and not algebra.is_hermitian(self.get_hamiltonian()):
        from .nhthermal import distribution
        return distribution(self,X,T,**kwargs)
    if T>0.: # the average over the eigenstates, of the sector if one is set
        out = 0.
        for us in _thermal_vectors(self,T):
            for u in us.T:
                x,y = distribution_inversion(u,X=X,**kwargs)
                out = out + y
        return x,out
    return distribution_inversion(_vector(self,wf),X=X,**kwargs)


def _operator(self,X):
    """The matrix of X, which has to be Hermitian"""
    if X is None: raise TypeError("get_distribution: X= is required, the "
            "operator whose distribution is computed")
    X = self.get_operator(X)
    refuse_non_hermitian(algebra.is_hermitian(X))
    return X


def _vector(self,wf):
    if wf is None: return self.get_gs_array() # ground state
    return self.state_vector(wf,what="get_distribution")


# columns that one block of vectors has at most
_COLUMNS = 128


def _thermal_vectors(self,T):
    """Blocks of the vectors sqrt(p_n)|n>, whose averages add up to the
    thermal one, of the sector if one is set"""
    from .eigenblocks import all_pairs
    be = all_pairs(self)
    p = np.exp(-(be.e-np.min(be.e))/T)
    p = p/np.sum(p)
    for idx,us,_,ws in be.states(be.e,np.where(p<1e-14,0.,p)):
        for k in range(0,len(ws),_COLUMNS):
            u = us[:,k:k+_COLUMNS]*np.sqrt(ws[k:k+_COLUMNS])
            v = np.zeros((be.dim,u.shape[1]),dtype=np.complex128)
            v[idx] = u
            yield v


def distribution_moments(self,X=None,wf=None,T=0.,scale=None,delta=1e-1,
        A=None,B=None,**kwargs):
    """The raw Chebyshev moments <B wf|T_k(X/scale)|A wf> of the operator X,
    as the tuple (mus, shift, scale) of the DMRG route
    (distribution.get_distribution_moments), with A and B the identity by
    default. The default window is the band of X, as there, and one given
    with scale= is centred at zero."""
    refuse_unknown_keywords("get_distribution",kwargs)
    X = _operator(self,X)
    extrapolate = getattr(self,"kpm_extrapolate",False)
    if extrapolate: delta = delta*self.kpm_extrapolate_factor
    scale,shift = _band_window(X,scale,delta)
    n = kpm.polynomials_of_distribution(scale,delta)
    A,B = [None if O is None else self.get_operator(O) for O in (A,B)]
    M = X/scale
    if shift!=0.:
        one = sp.identity(X.shape[0],format="csr")
        M = M - shift*(one if sp.issparse(M) else one.toarray())
    mus,na,nb = 0.,0.,0.
    if not T>0.:
        v = _vector(self,wf).reshape((-1,1))
        pairs = [(v,v)]
    elif algebra.is_hermitian(self.get_hamiltonian()):
        pairs = ((v,v) for v in _thermal_vectors(self,T))
    else: # sum_s <s|rho B^dagger T_k A|s> over the basis states s
        from .nhthermal import density_matrix
        rho = density_matrix(self,T)
        pairs = [(np.eye(len(rho)),np.conjugate(rho).T)]
    for v,w in pairs:
        va = v if A is None else np.asarray(A@v)
        vb = w if B is None else np.asarray(B@w)
        na,nb = na+np.linalg.norm(va)**2,nb+np.linalg.norm(vb)**2
        mus = mus + kpm.get_moments_vivj(M,va,vb,n=n)
    if extrapolate:
        from .dynamics import extrapolate_moments
        mus = extrapolate_moments(self,mus,np.sqrt(na*nb))
    return mus,shift,scale


def _band_window(M,scale,delta):
    """(scale, shift) of the Chebyshev window of the values of M, x' =
    x/scale - shift, as kpmdmrg.scale_operator has them: the band of M on
    [-0.8,0.8] by default (None or "auto"), and the window |x|<scale of the
    one given (distribution.window_scale)"""
    lo,hi = [float(np.real(algebra.hermitian_edge(M,which=w)[0][0]))
             for w in ("SA","LA")]
    if scale is not None and not isinstance(scale,str):
        return window_scale(scale,max(abs(lo),abs(hi)),delta),0.
    scale = max((hi-lo)/1.6,WINDOW_FLOOR*delta)
    return scale,0.5*(lo+hi)/scale


def _kpm_scale(M,scale,delta):
    """Half the width of the window of method="INV": 10, or
    wider when the largest value |x| of M needs it ("auto", the default),
    2 max|x| (None), or the one given (distribution.window_scale). It is
    WINDOW_FLOOR*delta or more in every case, which an M that is zero or
    small against delta needs."""
    edge = np.max(np.abs([algebra.hermitian_edge(M)[0],
                          algebra.hermitian_edge(M,which="LA")[0]]))
    if scale is None: return max(2.*edge,WINDOW_FLOOR*delta)
    if isinstance(scale,str): return max(10.0,edge/0.9,WINDOW_FLOOR*delta)
    return window_scale(scale,edge,delta)


def distribution_kpm(self,X,xs=None,kernel="jackson",hodc_order=6,
        hodc_eta=None,**kwargs):
    """Compute P(x) = <0|delta(x-X)|0> using the KPM, a density in x that
    integrates to <0|0> = 1 on a normalized state, returned on its own
    grid or at the points xs if given. scale as in _band_window; kernel,
    hodc_order and hodc_eta (in the units of x) as on DMRG."""
    mus,shift,scale = distribution_moments(self,X,**kwargs)
    if xs is not None: xs = np.asarray(xs) - shift*scale
    if kernel=="hodc" and hodc_eta is not None: hodc_eta = hodc_eta/scale
    n = len(mus)
    if getattr(self,"kpm_extrapolate",False): # the grid of those computed
        n = int(n/self.kpm_extrapolate_factor)
    x,y = kpm.profile_of_moments(mus,scale=scale,x=xs,npol=n,kernel=kernel,
            hodc_order=hodc_order,hodc_eta=hodc_eta,cut=0.99) # as on DMRG
    return x + shift*scale,y


def distribution_inversion(wf0,X=None,scale="auto",
        delta=2e-1,mode="full"):
  """Calculate a correlation function SiSj in a frequency window |x|<scale,
  scale as in _kpm_scale"""
  scale = _kpm_scale(X,scale,delta)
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

