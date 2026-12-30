from __future__ import print_function
from copy import copy as _shallow_copy
import os
import numpy as np
from . import entropy
from . import multioperator

class MPS():
    """Object for an MPS, backed by an opaque in-process extension handle
    (mpscpp2/chain_session.h's MPS, see mpscpp2/bindings.cc) -- nothing is
    read from or written to disk."""
    def __init__(self,MBO=None,name="psi_GS.mps",cpp_handle=None):
        if MBO is None:
            self.path = os.getcwd() # current directory
            self.MBO = None
        else:
            self.path = MBO.path # path to the many body object folder
            self.MBO = MBO
        self.name = name # initial name
        self.cpp_handle = cpp_handle # opaque in-process extension handle
        self.mode = "DMRG" # mode of the object
        # what truncations took from it, when that is known: the amplitude of
        # the solve, in the units of its norm, and the relative one of the
        # operators applied after it (groundstate.note_dropped)
        self.dropped = None
    def set_MBO(self,MBO):
        """Set the MBO"""
        self.path = MBO.path # path to the many body object folder
        self.MBO = MBO # set the object
    def dot(self,x):
        if self.MBO is not None: return self.MBO.overlap(self,x)
        else: raise RuntimeError("MPS has no many-body object attached, cannot compute the overlap")
    def overlap(self,x):
        if self.MBO is not None: return self.MBO.overlap(self,x)
        else: raise RuntimeError("MPS has no many-body object attached, cannot compute the overlap")
    def aMb(self,M,b):
        if self.MBO is not None: return self.MBO.aMb(self,M,b)
        return self.dot(M*b) # workaround
    def __radd__(self,x): return self + x
    def __add__(self,x):
        from .mpssum import MPSSum
        if isinstance(x,MPSSum): return NotImplemented # MPSSum.__radd__
        if x==0: return self # do nothing
        if self.MBO is not None: return self.MBO.summps(self,x)
        else: raise RuntimeError("MPS has no many-body object attached, cannot add MPS")
    def __sub__(self,x):
        return self + (-1)*x
    def __neg__(self):
        return (-1)*self
    def __truediv__(self,x): return self*(1./x)
    def copy(self,name=None):
        """Copy this wavefunction"""
        if name is None:
          name = id_generator()+".mps" # create a new name
        # A shallow copy of self is enough for the C++ backends (itensor_
        # version 2/3): the opaque cpp_handle is never mutated in place
        # there (every Chain method takes wf by const reference and
        # returns a brand-new MPS, see chain_session.h), and self.MBO
        # should stay shared -- there is no reason to duplicate the whole
        # chain object just to copy one wavefunction. A real deepcopy
        # would also choke on that cpp_handle, which has no pickle/
        # deepcopy support.
        #
        # itensor_version="python" is different: its cpp_handle is a
        # mutable pyitensor.mpscontainer.MPS whose tensor list TDVP/TEBD
        # mutate in place via set_A() (tdvp.py's sweep helpers, tebd.py's
        # _apply_bond_gate) rather than returning a fresh object -- so
        # merely sharing that handle reference (what the shallow copy
        # below does on its own) leaves the "copy" aliased to the
        # original: evolving one silently evolves the other too.
        # Confirmed to actually bite in practice (not just in theory): a
        # two-Hamiltonian quench benchmark comparing TDVP against TEBD
        # from a shared initial state, and evolve_and_measure_dmrg's own
        # documented forward+backward round-trip fidelity pattern, both
        # produced silently wrong results through exactly this aliasing
        # before this fix. pyitensor's own MPS.copy() (mpscontainer.py)
        # duplicates the tensor list correctly, so use it explicitly
        # whenever the handle actually exposes one -- the C++ handles are
        # genuine opaque pybind11 objects with no Python-visible methods
        # at all (see mpscpp2/mpscpp3's bindings.cc), so hasattr() here
        # reliably tells the two cases apart.
        #
        # This unconditionally pays that cpp_handle.copy() on every call
        # for itensor_version="python", not just from TDVP/TEBD -- but
        # that copy is `list(self._tensors)` (mpscontainer.py's own
        # _Chain.copy()), a shallow list of N Python object references
        # (N = site count), not a deep duplication of any ITensor's
        # actual (bond-dimension-scaled) data: every operation in that
        # engine returns a *new* ITensor rather than mutating one in
        # place (tensor.py's own convention), so sharing the individual
        # tensor objects across the old and new tensor lists is exactly
        # as safe as it is for MPO's identical copy() -- and O(N) is
        # negligible next to any DMRG/TDVP/TEBD sweep's own O(bond_dim^3)
        # cost. No call site needs auditing for performance on that
        # basis; only for the correctness question above (does the
        # handle need to stay independent of whatever produced it).
        out = _shallow_copy(self) # __copy__ below
        out.name = name
        if self.cpp_handle is not None and hasattr(self.cpp_handle,"copy"):
            out.cpp_handle = self.cpp_handle.copy()
        return out
    def __copy__(self):
        out = self.__class__.__new__(self.__class__)
        out.__dict__.update(self.__dict__)
        return out
    def __getstate__(self):
        """A state of a v3 session pickles as its site arrays"""
        state = dict(self.__dict__)
        from . import mpsinterop
        if mpsinterop.kind(self) in (2,3):
            state["_pickled_arrays"] = (mpsinterop.export_arrays(self),
                    mpsinterop.in_sector_storage(self))
            state["cpp_handle"] = None
        return state
    def __setstate__(self,state):
        self.__dict__.update(state)
        if "_pickled_arrays" not in state: return
        # its chain may hold it, and is then restored after it
        if self.MBO.__dict__.get("_session") is None:
            self.MBO.__dict__.setdefault("_pickled_states",[]).append(self)
        else: self._restore()
    def _restore(self):
        """The handle of a pickled state, on the session of its chain"""
        from . import mpsinterop
        arrays,sector = self.__dict__.pop("_pickled_arrays")
        wf = mpsinterop._dense_from_arrays(self.MBO,arrays)
        if sector:
            try: wf = mpsinterop.native(self.MBO,wf)
            except mpsinterop.SectorWeightError: pass # of another sector
        self.cpp_handle = wf.cpp_handle
    def __deepcopy__(self,memo):
        """Defer to copy(): see the note there for why copy() itself
        already does exactly the right thing per backend (a shallow copy
        of self plus, for itensor_version="python" only, an explicit
        cpp_handle.copy() to break tensor-list aliasing) -- a real
        recursive deepcopy would also choke on the C++ backends'
        cpp_handle (no pickle/deepcopy support) and recurse needlessly
        into self.MBO."""
        return self.copy()
    def write(self,name=None,path=None):
        """No-op: the wavefunction already lives in self.cpp_handle,
        nothing to write to disk. Kept as a callable so existing call
        sites (e.g. self.execute(wf.write)) don't need special-casing."""
        pass
    def save(self,name):
        """Write this wavefunction to the file `name` (.npz is added when
        missing), to be read back with chain.load_state(name)"""
        from . import statefile
        return statefile.save_state(self,name)
    def get_fermionic_parity(self,**kwargs):
        from .fermionicparity import get_fermionic_parity
        return get_fermionic_parity(self,**kwargs) # parity of the state
    def get_entropy(self,b=None):
        """Compute entanglement entropy in a bond"""
        if b is None: # the mean over every bond, one sweep on "python" and v3
            return np.mean(entropy.all_bond_entropies(self.MBO,self))
        return self.get_bond_entropy(b)
    def get_site_entropy(self,i):
        if self.MBO is not None: return self.MBO.get_site_entropy(self,i)
        else: raise RuntimeError("MPS has no many-body object attached, cannot compute the site entropy") # not implemented
    def get_bond_entropy(self,i,j=None):
        if j is None: j = i + 1
        if self.MBO is not None: return self.MBO.get_bond_entropy(self,i,j)
        else: raise RuntimeError("MPS has no many-body object attached, cannot compute the bond entropy") # not implemented
    def get_correlation_matrix(self,**kwargs):
        from . import entanglement
        return entanglement.get_correlation_matrix(self.MBO,
                wf=self,**kwargs)
    def get_four_correlation_tensor(self,**kwargs):
        from . import entanglement
        return entanglement.get_four_correlation_tensor(self,**kwargs)
    def get_correlation_entropy(self,**kwargs):
        from . import entanglement
        return entanglement.get_correlation_entropy_from_wf(self,**kwargs)
    def get_correlation_entropy_density(self,**kwargs):
        from . import entanglement
        return entanglement.get_correlation_entropy_density(self.MBO,
                 wf=self,**kwargs)
    def get_CFT_central_charge(self):
        return entropy.central_charge(self)
    def get_pair_entropy(self,i,j):
        if self.MBO is not None: return self.MBO.get_pair_entropy(self,i,j)
        else: raise RuntimeError("MPS has no many-body object attached, cannot compute the pair entropy") # not implemented
    def get_mutual_information(self,i,j):
        if self.MBO is not None: 
            return self.MBO.get_mutual_information(self,i,j)
        else: raise RuntimeError("MPS has no many-body object attached, cannot compute the mutual information") # not implemented
    def norm(self):
        return np.sqrt(self.dot(self).real) # norm
    def get_conjugate(self):
        """Return the conjugate wavefunction"""
        from .mpsalgebra import conjugate_mps
        if self.MBO is None: raise RuntimeError("MPS has no many-body object attached, cannot conjugate it")
        return conjugate_mps(self.MBO,self)
    def normalize(self,tol=1e-8):
        """Normalize a wavefunction"""
        # This function has problems for too many sites due to
        # the orthogonality catastrophe. Probably MPS should be 
        # orthogonalized at the C++ level
        norm = np.sqrt(self.dot(self).real) # norm
        if norm>tol: return self*(1./norm)
        else: 
            print("WARNING, state is not normalizable. Returning None")
            return None
    def __rmul__(self,A):
        """Multiply by an operator"""
        if self.MBO is not None:
            if type(A)==multioperator.MultiOperator: # MO type
                return self.MBO.applyoperator(A,self) # apply the operator
            elif multioperator.isnumber(A):
                # Scalar rescale: a single-tensor operation, NOT an
                # operator application. This used to be written as
                # A*identity()*self, i.e. a full truncating MPO sweep over
                # the whole chain per scalar -- see mpsalgebra.scale_mps's
                # docstring for the measured cost of that (a third of a CVM
                # solve's wall time) and for the fallback it keeps for
                # backends without the scale_mps binding.
                return self.MBO.scale_mps(A,self)
            else: raise TypeError("Cannot multiply an MPS by an object of type %s" % type(A))
        else: raise RuntimeError("MPS has no many-body object attached, cannot multiply it")
    def __mul__(self,x):
        if multioperator.isnumber(x):
            if self.MBO is not None: return self.MBO.scale_mps(x,self)
            raise RuntimeError("MPS has no many-body object attached, cannot multiply it")
        else: raise TypeError("Cannot multiply an MPS by an object of type %s" % type(x))
    def get_dm(self,**kwargs):
        """COmpute the density matrix"""
        from .dmtk.densitymatrix import dm
        return dm(self,**kwargs)





import string
import random

def id_generator(size=20, chars=string.ascii_uppercase + string.digits):
   return ''.join(random.choice(chars) for _ in range(size))



from .randommps import random_mps
from .randommps import orthogonal_random_mps
from .randommps import random_product_state









