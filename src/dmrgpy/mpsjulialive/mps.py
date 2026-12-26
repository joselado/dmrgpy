from copy import deepcopy
import os
import numpy as np
from .. import entropy
from .. import multioperator
from .juliasession import Main as Mainjl

class MPS():
    """Object for an MPS"""
    # this is an MPS object using the
    # Julia live environment
    def __init__(self,jlmps,MBO=None):
        self.MBO = light_MBO(MBO) # clean and store
        self.jlmps = jlmps
        # as mps.MPS: set_gs() dispatches on it, and raised AttributeError
        # on every julia_live state without it
        self.mode = "DMRG"
    def set_MBO(self,MBO):
        """Set the MBO"""
        self.MBO = MBO # set the object
    def dot(self,x):
        return self.overlap(x)
    def overlap(self,x):
        # through the chain, which converts a state of another backend,
        # chain or storage first (mpsinterop.common)
        if self.MBO is not None: return self.MBO.overlap(self,x)
        return Mainjl.overlap(self.jlmps,x.jlmps)
    def aMb(self,M,b):
        """<self|M|b>, contracted exactly (mpsalgebra.jl's aMb), with no
        truncated M|b> in between"""
        if self.MBO is not None and not hasattr(b,"jlmps"):
            return self.MBO.aMb(self,M,b) # converts b (mpsinterop.native)
        if hasattr(M,"jlmpo"): jlmpo = M.jlmpo # a julia_live MPO
        elif type(M)==multioperator.MultiOperator:
            if self.MBO is None: raise RuntimeError("aMb needs a chain attached to the MPS (MBO is None)")
            from .mpo import get_MPO
            jlmpo = get_MPO(M,self.MBO)
        else: return self.dot(M*b) # anything else that acts on an MPS
        return Mainjl.aMb(self.jlmps,jlmpo,b.jlmps)
    def __radd__(self,x): return self + x
    def __add__(self,x):
        if x==0: return self # do nothing
        if self.MBO is not None:
            # through the chain, which converts a state of another backend,
            # chain or storage first (mpsinterop.common)
            return self.MBO.summps(self,x)
        else: raise RuntimeError("MPS sum needs a chain attached to the MPS (MBO is None)")
    def __sub__(self,x):
        return self + (-1)*x
    def __neg__(self):
        return (-1)*self
    def __truediv__(self,x): return self*(1./x)
    def copy(self,name=None):
        """Copy this wavefunction"""
        return MPS(self.jlmps,MBO=self.MBO)
    def write(self,name=None,path=None):
        return # dummy method
    def save(self,name):
        """Write this wavefunction to the file `name` (.npz is added when
        missing), to be read back with chain.load_state(name)"""
        from .. import statefile
        return statefile.save_state(self,name)
    def get_site_entropy(self,i):
        if self.MBO is not None: return self.MBO.get_site_entropy(self,i)
        else: raise RuntimeError("get_site_entropy needs a chain attached to the MPS (MBO is None)") # not implemented
    def get_bond_entropy(self,i,j=None):
        if j is None: j = i + 1
        if self.MBO is not None: return self.MBO.get_bond_entropy(self,i,j)
        else: raise RuntimeError("get_bond_entropy needs a chain attached to the MPS (MBO is None)") # not implemented
    def get_four_correlation_tensor(self,**kwargs):
        """<Cdag_i C_j Cdag_k C_l>, via entropytk/correlationentropy.py's
        auto-selected ctmode="explicit" (a Python loop of MultiOperator
        products + generic aMb()/.dot() -- no julia_live-specific code
        needed, unlike ctmode="full"/"sweep" which need a native
        per-element AutoMPO build/environment sweep and aren't implemented
        for this backend, so _four_correlation_tensor_default_ctmode()
        falls through to "explicit" here)."""
        from .. import entanglement
        return entanglement.get_four_correlation_tensor(self,**kwargs)
    def get_correlation_entropy(self,**kwargs):
        from .. import entanglement
        # no dmmode default here: correlationentropy._default_dmmode takes
        # correlations.jl's one-sweep matrix on spinless sites (156x faster
        # than "fast" at 32 sites) and "fast" elsewhere
        return entanglement.get_correlation_entropy_from_wf(self,**kwargs)
    def get_correlation_entropy_density(self,**kwargs):
        from .. import entanglement
        # no dmmode default here: correlationentropy._default_dmmode takes
        # correlations.jl's one-sweep matrix on spinless sites (156x faster
        # than "fast" at 32 sites) and "fast" elsewhere
        return entanglement.get_correlation_entropy_density(self.MBO,
                 wf=self,**kwargs)
    def rename(self,name): return # dummy method
    def execute(self,f): return # dummy method
    def clean(self):  return # dummy method
    def norm(self):
        return np.sqrt(self.dot(self).real) # norm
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
                from .mpo import MPO
                return MPO(A,MBO=self.MBO)*self
#                return self.MBO.applyoperator(A,self) # apply the operator
            elif multioperator.isnumber(A):
                jlmps = Mainjl.mpstimesscalar(A,self.jlmps)
                return MPS(jlmps,MBO=self.MBO)
#                return A*multioperator.identity()*self
            else: raise TypeError("Cannot multiply an MPS by an object of type %s" % type(A).__name__)
        else: raise RuntimeError("Applying an operator needs a chain attached to the MPS (MBO is None)")
    def __mul__(self,x):
        if multioperator.isnumber(x):
            return x*self
        else: raise TypeError("MPS*x needs a number x, got %s" % type(x).__name__)
    def get_fermionic_parity(self,**kwargs):
        from ..fermionicparity import get_fermionic_parity
        return get_fermionic_parity(self,**kwargs) # parity of the state
    def get_dm(self,**kwargs):
        """Compute the density matrix"""
        from ..dmtk.densitymatrix import dm
        # no dmmode=: dm_fermionic takes inds= only, so the
        # dmmode="explicit" this used to pass was a TypeError
        return dm(self,**kwargs)
    # The thin delegating methods of mps.MPS, so that a julia_live state
    # answers the same calls
    def get_entropy(self,b=None):
        """Entanglement entropy in bond b, or its mean over all bonds"""
        if b is None:
            return np.mean(entropy.all_bond_entropies(self.MBO,self))
        return self.get_bond_entropy(b)
    def get_correlation_matrix(self,**kwargs):
        from .. import entanglement
        return entanglement.get_correlation_matrix(self.MBO,
                wf=self,**kwargs)
    def get_CFT_central_charge(self):
        return entropy.central_charge(self)
    def get_pair_entropy(self,i,j):
        if self.MBO is not None: return self.MBO.get_pair_entropy(self,i,j)
        else: raise RuntimeError("get_pair_entropy needs a chain attached to the MPS (MBO is None)")
    def get_mutual_information(self,i,j):
        if self.MBO is not None:
            return self.MBO.get_mutual_information(self,i,j)
        else: raise RuntimeError("get_mutual_information needs a chain attached to the MPS (MBO is None)")
    def get_conjugate(self):
        """Return the complex conjugate wavefunction"""
        if self.MBO is None: raise RuntimeError("get_conjugate needs a chain attached to the MPS (MBO is None)")
        from ..mpsalgebra import conjugate_mps
        return conjugate_mps(self.MBO,self)


def random_mps(self):
    # inside a conserved sector ITensors draws a random QN MPS only around
    # an in-sector product state (sector.py), and at linkdims=1 it returns
    # that product state itself, with no randomization. So the link
    # dimension has a floor of 2, whatever self.maxm is: is_hermitian()
    # sets maxm=1 on a chain longer than 24 sites, and a basis-state
    # witness reads 0 for many anti-Hermitian terms (an exchange between
    # two equal spins, a loss on an empty site). The maxm=1 rule is for the
    # session backends' truncated-sum witness, which this is not.
    from . import sector
    jlmps = sector.start_state(self,max(2,min(int(self.maxm),4)))
    if jlmps is None: jlmps = Mainjl.random_state(self.jlsites)
    return MPS(jlmps,MBO=self)


def random_link_mps(self,linkdims):
    """A normalized random MPS of link dimension `linkdims` on dense sites, a
    random circuit of ITensorMPS. Its law does not change under an orthogonal
    rotation of one site, so the average of |psi><psi| is the identity over
    the dimension of the chain (manybodydos.py)."""
    return MPS(Mainjl.dmrg_start_state(self.jlsites,int(linkdims)),MBO=self)


def start_linkdims(self):
    """Link dimension of a fresh solve's start: min(maxm, bond_ramp_start),
    the first maxdim the "python" and v3 backends build their own random
    start at (Many_Body_Chain.bond_ramp_start, 10 by default), and never
    above maxm. julia_live has no ramp, so this is only the start."""
    k = min(int(self.maxm),int(getattr(self,"bond_ramp_start",10)))
    return max(1,k)


def start_mps(self):
    """The random start of a julia_live DMRG-family solve with no state of
    its own to sweep from, at link dimension start_linkdims(): see
    mpsalgebra.jl's dmrg_start_state for why this is not random_mps()
    above, a product state, which every such solve used to start from.
    Built on self.jlsites directly, not through the chain-level
    random_state(), which honours self.mode and on mode="ED" returns an
    edtk State with no .jlmps."""
    from . import sector
    jlmps = sector.start_state(self,start_linkdims(self)) # in a sector
    if jlmps is None:
        jlmps = Mainjl.dmrg_start_state(self.jlsites,start_linkdims(self))
    return MPS(jlmps,MBO=self)







def light_MBO(MBO):
    """Create an MBO object with cleaned up data"""
    return MBO
    out = MBO.copy()
    del out.wf0 # remove this
    del out.hamiltonian # remove this
    return out



class LMBO():
    """Light many-body object, with the key methods required"""
    def __init__(self,MBO):
        """Light many body-object"""
        self.nsweeps = MBO.nsweeps
        self.maxm = MBO.maxm
        self.cutoff = MBO.cutoff
        self.sites = MBO.sites
        self.jlsites = MBO.jlsites
    def toMPO(self,H):
        from .mpo import MPO
        return MPO(H,MBO=self)




