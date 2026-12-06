import numpy as np
from .kpmdmrg import restrict_interval
from .algebra import algebra
from .edtk import finitetemperature
from . import operatornames
from . import multioperator

# old2ampo(self) used to live here, together with the
# `else: return sc.get_operator(old2ampo(self))` branch of
# get_full_hamiltonian() below. It rebuilt a Hamiltonian out of
# self.exchange/self.fields whenever self.use_ampo_hamiltonian was False.
# Those two attributes were only ever populated by Spin_Chain's
# set_exchange()/set_fields(), both removed (see the comments in
# spinchain.py), so Many_Body_Chain.__init__ leaves them as the integer 0
# and `for c in self.exchange` could only ever die with "TypeError: 'int'
# object is not iterable" -- and the field half referenced a bare,
# undefined name `fields` (not self.fields), so it would have raised
# NameError even if the exchange list had existed. This is the same corpse
# 43d1a35 removed from meanfield.py and the 2026-09 audit round removed
# from spinchain.py::get_hamiltonian.
#
# Nothing could reach it in any case: the only class with a
# get_full_hamiltonian() is Spin_Chain, which sets
# use_ampo_hamiltonian=True in its own __init__ (and set_hamiltonian()
# sets it again), so the live branch was the only one taken. What is left
# of that dead branch is the one real condition it stood for -- no
# Hamiltonian has been set yet -- which is now reported as such.

# wrapper function for pychain

def get_full_hamiltonian(self):
    if self.hamiltonian is None:
        raise RuntimeError("get_full_hamiltonian: no Hamiltonian has been "
                "set on this chain; call set_hamiltonian() first")
    sc = get_pychain(self) # get pychain object, cached
    # through sc.get_hamiltonian (not multioperator.MO2matrix directly) so
    # that a conserved sector restricts this to its own submatrix; the
    # matrix is kept on the cached object, and a copy goes out, so that a
    # caller who changes it does not change the next answer
    return sc.get_hamiltonian().copy()


def build_pychain(self):
    """A new pychain object for this chain: its sites, its Hamiltonian and
    its conserved sector. get_ED_obj() takes one of these, and so does the
    cache of get_pychain() below, never the same one."""
    from .pychain import build
    sc = build.Spin_chain()
    # the pychain library assumes that s=1/2 is for spin one-half
    # whereas in DMRG s = 2 is for S=1/2
    sc.build((np.array(self.sites)-1.)/2.) 
    sc.hamiltonian = self.hamiltonian
    # a conserved sector is applied here rather than in
    # Spin_Chain.get_ED_obj() because get_full_hamiltonian() and the T=0
    # spin dynamical correlator below take their pychain object from
    # get_pychain(), not from that cache
    self._apply_sector_to_ed(sc)
    return sc


def _pychain_key(self):
    """What the cached pychain object was built from: the Hamiltonian
    object itself (a MultiOperator has no in-place operation, so a new
    Hamiltonian is a new object), the conserved sector and the sites"""
    sector = getattr(self,"conserved_sector",None)
    return (self.hamiltonian,dict(sector) if sector else None,
            tuple(self.sites))


def get_pychain(self):
    """The pychain object of this chain, built once and kept while the
    Hamiltonian, the conserved sector and the sites stay the same.
    restart() and set_hamiltonian() drop it. It is a different object from
    the ED object of get_ED_obj(), so a solve never reaches it."""
    key = _pychain_key(self)
    old = getattr(self,"pychain_object",None)
    if old is not None:
        okey = getattr(self,"_pychain_built_from",None)
        if okey is not None and okey[0] is key[0] and okey[1:]==key[1:]:
            return old
    sc = build_pychain(self)
    self.pychain_object = sc
    self._pychain_built_from = key
    return sc


def get_dynamical_correlator(self,T=0.0,**kwargs):
    """Return the dynamical correlator"""
    if T==0.0: # zero temperature
        sc = get_pychain(self) # get the object
        return get_dynamical_correlator_T0(sc,**kwargs)
    else: # finite temperature
        h = get_full_hamiltonian(self) # get the Hamiltonian
        sc = get_pychain(self) # get the object
        n1,n2 = operatornames.recognize(name) # return the names
        a = sc.get_operator(n1,i) # get operator
        b = sc.get_operator(n2,j) # get operator
        return finitetemperature.dynamical_correlator(h,a,b,T=T,**kwargs)




def get_dynamical_correlator_T0(self,**kwargs):
    from .edtk import dynamics
    return dynamics.get_dynamical_correlator(self,**kwargs)
#  if delta is not None: # estimate the number of polynomials
#    scale = 0.
#    for s in self.sites:
#        if s>1: scale += s**2 # spins
#        else: scale += 4. # anything else
#    npol = int(scale/(4.*delta))
#  self.to_folder() # go to temporal folder
#  h = self.get_full_hamiltonian()
#  sc = self.get_pychain()
#  from .pychain import correlator as pychain_correlator
#  if delta is None: delta = float(self.ns)/n*1.5
#  if submode=="KPM":
#    (xs,ys) = pychain_correlator.dynamical_correlator_kpm(sc,h,n=npol,
#                       namei=name[0],namej=name[1],es=es,**kwargs)
#  elif submode=="ED" or submode=="CVM":
#    if submode=="ED": mode = "full"
#    elif submode=="CVM": mode = "cv"
#    else: raise
#    (xs,ys) = pychain_correlator.dynamical_correlator(sc,h,delta=delta,
#                      namei=name[0],namej=name[1],mode=mode,es=es,
#                      **kwargs)
#  else: raise
#  self.to_origin() # go to origin folder
#  if es is None:
#    (xs,ys) = restrict_interval(xs,ys,window) # restrict the interval
#  else:
#    (xs,ys) = restrict_interval(xs,ys,[min(es),max(es)]) 
#  from scipy.interpolate import interp1d
#  fr = interp1d(xs, ys.real,fill_value=0.0,bounds_error=False)
#  fi = interp1d(xs, ys.imag,fill_value=0.0,bounds_error=False)
#  if es is None:
#      ne = int(100*(window[1] - window[0])/delta) # number of energies
#      xs = np.linspace(window[0],window[1],ne)
#  else: xs = np.array(es).copy() # copy input array
#  ys = fr(xs) + 1j*fi(xs) # evaluate the interpolator
#  np.savetxt("DYNAMICAL_CORRELATOR.OUT",np.matrix([xs.real,ys.real,ys.imag]).T)
#  return (xs,ys)


def gs_energy(self,T=0.0):
    """Return the ground state energy"""
    pyc = self.get_pychain()
    pyc.hamiltonian = self.get_hamiltonian()
    return pyc.gs_energy()
    h = get_full_hamiltonian(self)
    if T==0.0: # zero temperature
        return algebra.ground_state(h)[0] # return energy
    else: # non zero temperature
        return finitetemperature.gs_energy(h,beta=1./T) # return energy



def get_magnetization(sc,T=0.0):
    """Compute a static correlator"""
    scp = sc.get_pychain() # get pychain spinchain object
    h = get_full_hamiltonian(sc) # get Hamiltonian
    ns = sc.ns
    opx = [scp.sxi[i] for i in range(ns)]
    opy = [scp.syi[i] for i in range(ns)]
    opz = [scp.szi[i] for i in range(ns)]
    if T==0.0: # zero temperature
        wf = algebra.ground_state(h)[1] # get GS wavefunction
        mx = np.array([algebra.braket_wAw(wf,op).real for op in opx])
        my = np.array([algebra.braket_wAw(wf,op).real for op in opy])
        mz = np.array([algebra.braket_wAw(wf,op).real for op in opz])
    else: # non zero temperature
        mx = finitetemperature.measure(h,opx,beta=1./T).real
        my = finitetemperature.measure(h,opy,beta=1./T).real
        mz = finitetemperature.measure(h,opz,beta=1./T).real
    return (mx,my,mz)
