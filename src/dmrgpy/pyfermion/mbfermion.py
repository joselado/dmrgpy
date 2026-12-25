from . import states
import numpy as np
from scipy.sparse import csc_matrix,identity
import scipy.sparse.linalg as slg
from ..algebra import algebra
from .. import operatornames
from .. import multioperator
from ..edtk import edchain

nmax = 20 # maximum number of levels



class MBFermion(edchain.EDchain):
    """
    Class for a many body fermionic Hamiltonian
    """
    def __init__(self,n,nf=None):
        """
        Initialize the object. Nothing of the size of the full space is
        built here: the full-space operators are built on first read, and
        in a conserved sector they are never needed.
        """
        super().__init__()
        if nf is not None: raise NotImplementedError("A fixed particle number nf is not implemented, got nf=%s" % (nf,))
        self.n = n # number of different levels
        if n>62: raise ValueError("Number of levels %d exceeds 62, the "
                "most a 64-bit basis index holds" % (n,))
        self.localdim = [2]*n # one occupation digit per level
        self._maxdim = 1<<nmax # the cap of a full-space build
        self.c_dict = dict() # dictionary with the annhilation operators
        # the basis is every occupation of the n levels, the first level
        # running fastest; its list and dictionary are built only when
        # read, since the operators come from bit operations (get_c)
        self._basis = None
        self._basis_dict = None
        self.nMB = 1<<self.n # dimension of many body hamiltonian
        # levels under one site index of the Fermi string F: 1 when the
        # sites of the chain are the levels, 2 on native spinful sites;
        # None when the builder did not say
        self.levels_per_string = None
        self._h_mos = [] # the MultiOperators of the Hamiltonian
    def digit_strides(self):
        """Level k is bit k of the basis index"""
        return np.int64(1)<<np.arange(self.n,dtype=np.int64)
    def local_operator(self,name,i):
        """C_i = F_0...F_{i-1} a_i on the occupation digits, with
        F = 1-2n, the sign of states.destroy_bits"""
        a = np.array([[0.,1.],[0.,0.]],dtype=np.complex128) # a|1> = |0>
        nloc = np.diag([0.,1.]).astype(np.complex128)
        F = np.diag([1.,-1.]).astype(np.complex128)
        def string(k): return [(j,F) for j in range(k)]
        def level(k):
            if not isinstance(k,(int,np.integer)) or not 0<=k<self.n:
                raise ValueError("no level %r" % (k,))
            return int(k)
        if name=="Id": return [[]]
        if name in ("C","Cup","Cdn"):
            k = level(i if name=="C" else 2*i+(name=="Cdn"))
            return [string(k)+[(k,a)]]
        if name in ("Cdag","Cdagup","Cdagdn"):
            k = level(i if name=="Cdag" else 2*i+(name=="Cdagdn"))
            return [string(k)+[(k,a.T.copy())]]
        if name in ("N","density","Nup","Ndn"):
            k = level(i if name in ("N","density") else 2*i+(name=="Ndn"))
            return [[(k,nloc)]]
        if name=="Ntot":
            return [[(level(2*i),nloc)],[(level(2*i+1),nloc)]]
        if name=="F": return [[(level(k),F) for k in self._string_levels(i)]]
        return None
    def _string_levels(self,i):
        """The levels whose parity is F of site i"""
        m = self.levels_per_string
        if m is None:
            if getattr(self,"modes_per_site",1)!=1:
                raise ValueError("Unrecognised operator F: this ED object "
                        "does not know which levels a site holds")
            m = 1
        return range(m*i,m*i+m)
    @property
    def C(self):
        return [self.get_c(i) for i in range(self.n)]
    @property
    def Cdag(self):
        return [self.get_cd(i) for i in range(self.n)]
    @property
    def N(self):
        return [self.get_density(i) for i in range(self.n)]
    @property
    def F(self):
        """Fermi strings 1-2N on the full space"""
        Id = self.get_identity()
        return [Id - 2.*Ni for Ni in self.N]
    def get_c(self,i):
        """
        Return the annhilation operator for site i in the many body basis
        """
        if i in self.c_dict: # if already computed
            return self.c_dict[i] # return matrix
        else: # not computed yet
            self.check_full_space()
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
            self.check_full_space()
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
        self._h_mos = []
        self.EDHamiltonian = None
    def get_zero(self):
        """
        Return the zero matrix
        """
        n = self.sector_dimension()
        return csc_matrix(([],([],[])),shape=(n,n),dtype=np.complex128)
    def get_identity(self):
        """
        Return the identity on the full space
        """
        self.check_full_space()
        return identity(self.nMB,dtype=np.complex128,format="csc")
    def add_multioperator(self,m):
        """
        Add a multioperator Hamiltonian, or one given as an MPO. None is a
        chain with no Hamiltonian yet, whose operators can be built and
        whose get_hamiltonian() raises
        """
        if m is not None and not edchain.is_mpo(m):
            m.op # not an operator fails here, not later
        self._h_mos.append(m)
        self.hamiltonian = m
        self.EDHamiltonian = None
    def get_dagger(self,m):
        """Return the dagger of an operator, assuming it is a matrix"""
        return np.conjugate(m).T
    def get_hamiltonian(self):
        """Return the Hamiltonian, in the conserved sector when one is set,
        built from the MultiOperators that were added"""
        if self.EDHamiltonian is None:
            if None in self._h_mos:
                from ..groundstate import NO_HAMILTONIAN
                raise ValueError(NO_HAMILTONIAN)
            if not self._h_mos: H = self.get_zero().tocsr()
            else:
                m = self._h_mos[0]
                for mi in self._h_mos[1:]: m = m + mi
                if edchain.is_mpo(m): H = m.ed_matrix(self)
                else: H = self.operator_matrix(m,"the Hamiltonian")
            self.EDHamiltonian = H
        return self.EDHamiltonian
    def get_cd(self,i):
        """
        Return the creation operator for site i in the many body basis
        """
        # kept per site like get_c: every term of a MultiOperator asks for
        # it again, and it used to be formed again each time
        d = self.__dict__.setdefault("_cd_dict",dict())
        # stored by columns like C
        if i not in d: d[i] = np.conjugate(self.get_c(i)).T.tocsc()
        return d[i]
    def get_density(self,i):
        """
        Return the density operator
        """
        d = self.__dict__.setdefault("_n_dict",dict()) # kept, as get_cd
        if i not in d: d[i] = (self.get_cd(i)@self.get_c(i)).tocsc()
        return d[i]
    def get_correlator(self,name="",pairs=[],**kwargs):
        """
        Compute a set of correlators, of the ground state or of the state
        (wf=) or temperature (T=) that vev() takes
        """
        namei,namej = operatornames.recognize(name) # get the operator
        out = [] # empty list
        for p in pairs: # loop over pairs
            m = multioperator.MultiOperator(c=1.0)
            m.add_operator(namei,p[0])
            m.add_operator(namej,p[1])
            # in the conserved sector when one is set
            out.append(self.vev(edchain.EDOperator(m,self),**kwargs))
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
            # in the conserved sector when one is set, see EDchain.operator_matrix
            return self.operator_matrix(name)
        elif type(name)==edchain.EDOperator:
            # an already-built ED operator (toMPO(mode="ED")) -- see the
            # same branch in the base class and in pychain/build.py
            return edchain.edoperator_matrix(self,name)

        elif name=="density" or name=="N": return self.get_density(i)
        elif name=="C": return self.get_c(i)
        elif name=="Id": return self.get_identity()
        elif name=="Cdag": return self.get_cd(i)
        elif name=="F": return self.full_from_local(self.local_operator("F",i))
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



