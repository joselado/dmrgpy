"""ED object of a spin chain: the spins of every site, in a product basis
whose first spin runs fastest. A single-site operator is a small matrix
on one digit of the basis index (local_operator), so in a conserved
sector the operators are built on the sector's states only
(edtk/sectorbuild.py). The full-space single-site matrices are built on
first read, under the cap maxsize."""
import scipy.sparse as sparse
import numpy as np
from .. import multioperator
from ..edtk import edchain
from .chain import local_spin_matrices

maxsize = 300000 # maximum dimension of a full-space build


def get_dimension(spins):
  size = 1
  for s in spins:
    size *= int(round(2*s+1))
  return size


_NAMES = {"X":0,"Sx":0,"Y":1,"Sy":1,"Z":2,"Sz":2}


class Spin_chain(edchain.EDchain):
  def build(self,spins):
    """Creates a spin chain, using as input the spins list"""
    self.nspins = len(spins)
    self.spins = spins
    self.localdim = [int(round(2*s+1)) for s in spins]
    self._maxdim = maxsize
    self.size = get_dimension(spins) # dimension of the full space
    self._local = dict() # spin -> (sx,sy,sz)
    self._full = dict() # (component, site) -> full-space matrix
    self.wf0 = None # ground state
    self.e0 = None # ground state energy
    self.hamiltonian = None # Hamiltonian, a MultiOperator or an MPO
  def digit_strides(self):
    """The first spin runs fastest"""
    self.check_index_range()
    st = np.ones(len(self.localdim),dtype=np.int64)
    for s in range(1,len(st)): st[s] = st[s-1]*self.localdim[s-1]
    return st
  def _spin_matrices(self,i):
    s = self.spins[i]
    if s not in self._local: self._local[s] = local_spin_matrices(s)
    return self._local[s]
  def local_operator(self,name,i):
    if name=="Id": return [[]]
    if name not in _NAMES: return None
    if not isinstance(i,(int,np.integer)) or not 0<=i<self.nspins:
      raise ValueError("the ED spin chain has no site %r" % (i,))
    return [[(int(i),self._spin_matrices(i)[_NAMES[name]])]]
  def _component(self,c,i):
    key = (c,i)
    if key not in self._full:
      self._full[key] = self.full_from_local(
              [[(int(i),self._spin_matrices(i)[c])]])
    return self._full[key]
  @property
  def sxi(self): return [self._component(0,i) for i in range(self.nspins)]
  @property
  def syi(self): return [self._component(1,i) for i in range(self.nspins)]
  @property
  def szi(self): return [self._component(2,i) for i in range(self.nspins)]
  def get_identity(self):
      self.check_full_space()
      return sparse.identity(self.size,dtype=np.complex128)
  def get_operator(self,name,i=0):
      """Return an operator"""
      if type(name)==multioperator.MultiOperator:
          # in the conserved sector when one is set, see EDchain.operator_matrix
          return self.operator_matrix(name)
      elif type(name)==edchain.EDOperator:
          # an already-built ED operator (toMPO(mode="ED")); the base
          # class understands one, and this override has to as well
          # (submode="TD", via edtk/timedependent.py::evolution_DC)
          return edchain.edoperator_matrix(self,name)
      elif name in _NAMES: return self._component(_NAMES[name],i)
      elif name=="Id": return self.get_identity()
      # a name this builder does not know, or a chain with no Hamiltonian
      # whose None reached this line, is refused by name
      elif isinstance(name,str):
          raise ValueError("the ED spin chain has no single-site "
                  "operator named %r (it builds Sx, Sy, Sz and Id, also "
                  "spelled X, Y and Z)" % (name,))
      else:
          raise TypeError("the ED spin chain cannot build an operator "
                  "from %r (%s): expected a MultiOperator, an EDOperator "
                  "or a single-site name" % (name,type(name).__name__))
