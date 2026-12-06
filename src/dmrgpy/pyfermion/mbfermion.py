from . import states
import numpy as np
from scipy.sparse import csc_matrix,identity
import scipy.sparse.linalg as slg
from ..algebra import algebra
from .. import operatornames
from .. import multioperator
from .. import funtk
from ..edtk import edchain

nmax = 20 # maximum number of levels



class MBFermion(edchain.EDchain):
    """
    Class for a many body fermionic Hamiltonian
    """
    def __init__(self,n,nf=None):
        """
        Initialize the object
        """
        super().__init__()
        if nf is not None: raise NotImplementedError("A fixed particle number nf is not implemented, got nf=%s" % (nf,))
        fconf = lambda x: True
        self.n = n # number of different levels
        if n>nmax: raise ValueError("Number of levels %d exceeds the maximum %d" % (n,nmax)) # too big system
        self.c_dict = dict() # dictionary with the annhilation operators
        # the basis is every occupation of the n levels, the first level
        # running fastest; its list and dictionary are built only when
        # read, since the operators come from bit operations (get_c)
        self._basis = None
        self._basis_dict = None
        self.nMB = 1<<self.n # dimension of many body hamiltonian
        self.h =csc_matrix(([],([],[])),shape=(self.nMB,self.nMB)) # Hamil
        self.C = [self.get_c(i) for i in range(n)]
        self.N = [self.get_density(i) for i in range(n)]
        Id = self.get_identity() # identity
        self.F = [Id - 2.*Ni for Ni in self.N] # Fermi string
        self.Cdag = [self.get_cd(i) for i in range(n)]
    def get_c(self,i):
        """
        Return the annhilation operator for site i in the many body basis
        """
        if i in self.c_dict: # if already computed
            return self.c_dict[i] # return matrix
        else: # not computed yet
            # the same matrix as states.destroy(self.basis,...), array
            # for array, without a loop over the basis states
            m = states.destroy_bits(self.n,i)
            self.c_dict[i] = m # store matrix
            return m
    @property
    def basis(self):
        """List of the occupation vectors of the basis, built on first
        read"""
        if self._basis is None:
            self._basis = states.generate_basis(self.n)
        return self._basis
    @basis.setter
    def basis(self,b):
        self._basis = b
        self._basis_dict = None
    @property
    def basis_dict(self):
        """Dictionary from an occupation vector to its index in the basis,
        built on first read"""
        if self._basis_dict is None:
            self._basis_dict = states.get_dictionary(self.basis)
        return self._basis_dict
    @basis_dict.setter
    def basis_dict(self,d):
        self._basis_dict = d
    def clean(self):
        """
        Initialize the Hamiltonian
        """
        self.h = self.get_zero()
    def get_zero(self):
        """
        Return the zero matrix
        """
        return csc_matrix(([],([],[])),shape=(self.nMB,self.nMB))
    def get_identity(self):
        """
        Return the identity
        """
        return identity(self.h.shape[0],dtype=np.complex128)
    def add_hopping(self,m):
        """
        Add a single particle term to the Hamiltonian
        """
        self.h = self.h + self.one2many(m) # add contribution
    def add_multioperator(self,m):
        """
        Add a multioperator Hamiltonian
        """
        # assembled on the full Hilbert space on purpose: self.h is the
        # raw accumulator every other term is added to, and the conserved
        # sector's restriction is applied once, in get_hamiltonian()
        self.h = self.h + multioperator.MO2matrix(m,self) # add the operator
        self.hamiltonian = m
    def get_hopping(self,m):
        """
        Return Hopping matrix
        """
        return self.one2many(m) # return the matrix
    def get_dagger(self,m):
        """Return the dagger of an operator, assuming it is a matrix"""
        return np.conjugate(m).T
    def add_hubbard(self,hubbard):
        """
        Add a Hubbard term to the hamiltonian
        """
        if hubbard is None: return
        self.h = self.h + self.hubbard(hubbard) # add Hubbard term
    def get_hamiltonian(self):
        """Return the Hamiltonian, restricted to the conserved sector if
        one is set. self.h is accumulated on the full Hilbert space (see
        add_multioperator/add_hopping/add_pairing, which is why it cannot
        simply be rebuilt from self.hamiltonian), so this is the single
        point where the restriction is applied."""
        if self.EDHamiltonian is None:
            self.EDHamiltonian = self.sector_restrict(self.h,"the Hamiltonian")
        return self.EDHamiltonian
    def get_cd(self,i):
        """
        Return the creation operator for site i in the many body basis
        """
        # kept per site like get_c: every term of a MultiOperator asks for
        # it again, and it used to be formed again each time
        d = self.__dict__.setdefault("_cd_dict",dict())
        if i not in d: d[i] = np.conjugate(self.get_c(i)).T # the dagger
        return d[i]
    def get_density(self,i):
        """
        Return the density operator
        """
        d = self.__dict__.setdefault("_n_dict",dict()) # kept, as get_cd
        if i not in d: d[i] = self.get_cd(i)@self.get_c(i)
        return d[i]
    def one2many(self,m0):
        """
        Convert a single body Hamiltonian into a many body one
        """
        m = csc_matrix(([],([],[])),shape=(self.nMB,self.nMB)) # initialize
        for i in range(len(m0)):
          for j in range(len(m0)):
              if abs(m0[i,j])>1e-7:
                m = m + self.get_cd(i)@self.get_c(j)*m0[i,j] # add contribution
        return m # return many body hamiltonian
    def get_pairing(self,fun):
        """
        Return a pairing term
        """
        m = self.get_zero() # get zero matrix
        out = funtk.fun2list(fun,self.n) # get list of pairings
        for o in out:
            i,j,delta = o[0],o[1],o[2] # get the parameters
            mt = self.get_c(i)@self.get_c(j)*delta
            m = m + mt + mt.H # add contributions
        return m # return matrix
    def add_pairing(self,fun):
        self.h = self.h + self.get_pairing(fun) # add contribution
    def hubbard(self,m0):
        """
        Return the many body matrix for certain hubbard couplings
        """
        m = csc_matrix(([],([],[])),shape=(self.nMB,self.nMB)) # initialize
        for i in range(len(m0)):
          for j in range(len(m0)):
              if abs(m0[i,j])>1e-7:
                ci = self.get_c(i)
                ni = ci.H*ci
                cj = self.get_c(j)
                nj = cj.H*cj
                m = m + ni*nj*m0[i,j] # add contribution
        return m # return many body hamiltonian
    def get_correlator(self,name="",pairs=[]):
        """
        Compute a set of correlators for a wavefunction
        """
        namei,namej = operatornames.recognize(name) # get the operator
        out = [] # empty list
        self.get_gs() # get ground state
        for p in pairs: # loop over pairs
            A = self.get_operator(namei,p[0]) # get matrix
            A = A@self.get_operator(namej,p[1]) # get matrix
            # the single-site factors above are full-Hilbert-space
            # building blocks; their product is the operator being
            # measured, so that is what the sector restricts
            out.append(algebra.braket_wAw(self.wf0,self.sector_restrict(A,name)))
        return np.array(out) # return array
    def excited_vev(self,A,**kwargs):
        m = self.get_operator(A) # return the operator
        wfs = algebra.lowest_eigenvectors(self.get_hamiltonian(),**kwargs)
        return np.array([algebra.braket_wAw(wf,m) for wf in wfs])
    def test(self):
        test_commutation(self)
    def get_gs(self,**kwargs):
        out = super().get_gs(**kwargs)
        return Fermionic_State(out,out.MBO)
    def get_operator(self,name,i=0):
        """
        Return a certain operator
        """
        if name is None: return self.get_zero() # return zero operator
        from .. import multioperator
        if type(name)==multioperator.MultiOperator:
            # restricted to the conserved sector when one is set (a no-op
            # otherwise), see EDchain.sector_restrict
            return self.sector_restrict(multioperator.MO2matrix(name,self),name)
        elif type(name)==edchain.EDOperator:
            # an already-built ED operator (toMPO(mode="ED")) -- see the
            # same branch in the base class and in pychain/build.py
            return name.SO

        elif name=="density" or name=="N": return self.get_density(i)
        elif name=="C": return self.get_c(i)
        elif name=="Id": return self.get_identity()
        elif name=="Cdag": return self.get_cd(i)
        # Flavor-resolved spinful-fermion operators, for cross-checking
        # fermionchain.Spinful_Fermionic_Chain_Native against ED: `i` is a
        # *physical* site index (one native Electron-type site per
        # orbital), mapped here onto this MBFermion's own flat two-mode-
        # per-site Fock space (mode 2*i = up, 2*i+1 = down -- same
        # convention as the interleaved Spinful_Fermionic_Chain, see
        # jordanwigner_spinful.py). No Jordan-Wigner dressing is needed
        # here (unlike the DMRG path): ED's occupation-number basis
        # already encodes fermion statistics exactly via get_c()/get_cd().
        elif name=="Cup": return self.get_c(2*i)
        elif name=="Cdagup": return self.get_cd(2*i)
        elif name=="Cdn": return self.get_c(2*i+1)
        elif name=="Cdagdn": return self.get_cd(2*i+1)
        elif name=="Nup": return self.get_density(2*i)
        elif name=="Ndn": return self.get_density(2*i+1)
        elif name=="Ntot": return self.get_density(2*i)+self.get_density(2*i+1)
        else:
            raise ValueError("Unrecognised operator %s" % (name,))





def test_commutation(self):
    """Perform a test of the commutation relations"""
    C = [self.get_operator("C",i) for i in range(self.n)]
    Cdag = [self.get_operator("Cdag",i) for i in range(self.n)]
    Id = self.get_operator("Id")
    n = len(C) # number of sites
    ntries = 8 # number of tries
    for ii in range(ntries):
        i = np.random.randint(n)
        j = np.random.randint(n)
        d = Cdag[i]@Cdag[j] + Cdag[j]@Cdag[i]
        if np.max(np.abs(d))>1e-7: 
            raise RuntimeError("Cdag,Cdag anticommutator failed for sites %d %d" % (i,j))
        d = C[i]@C[j] + C[j]@C[i]
        if np.max(np.abs(d))>1e-7: 
            raise RuntimeError("C,C anticommutator failed for sites %d %d" % (i,j))
        if i==j: d = Cdag[i]@C[j] + C[j]@Cdag[i] - Id
        else: d = Cdag[i]@C[j] + C[j]@Cdag[i] 
        if np.max(np.abs(d))>1e-7:
            raise RuntimeError("Cdag,C anticommutator failed for sites %d %d" % (i,j))
    print("Commutation test passed")



class Fermionic_State(edchain.State):
    """Special object for many-body fermions"""
    def get_dm(self,**kwargs):
        """Special fucntion to compute density matrix"""
        from ..dmtk.densitymatrix import dm_fermionic
        return dm_fermionic(self,**kwargs)
    def get_correlation_entropy_density(self,**kwargs):
        from .. import entanglement
        return entanglement.get_correlation_entropy_density(self.MBO,
                 wf=self,**kwargs)



