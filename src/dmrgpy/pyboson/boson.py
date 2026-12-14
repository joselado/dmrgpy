# library to solve zn models using ED
import numpy as np
from ..edtk.one2many import one2many
from ..edtk.edchain import EDchain


class BosonChain(EDchain):
    def __init__(self,maxnb):
        """Initialize. The full-space operators are built on first read
        (get_operator), so a conserved sector never builds them."""
        self.nsites = len(maxnb) # number of sites
        self.maxnb = maxnb # list with the maximum number of bosons in each site
        EDchain.__init__(self) # parent initialization
        self.localdim = [int(n) for n in maxnb] # occupation digits
        self._maxdim = 10000 # the cap of what is built, full space or sector
    def _local(self,name,i):
        """The local d x d matrix of a single-site name, None if unknown"""
        n = self.localdim[i]
        a = np.zeros((n,n),dtype=np.complex128)
        for k in range(n-1): a[k,k+1] = np.sqrt(k+1) # A lowers n by one
        ad = np.conjugate(a).T
        if name=="A": return a
        if name=="Adag": return ad
        if name in ("N","density"): return ad@a
        # the quadratures X = A + Adag and P = i(Adag - A), the same
        # operators the DMRG backends build under these names
        if name=="X": return a + ad
        if name=="P": return 1j*(ad - a)
        if name=="Id": return np.identity(n,dtype=np.complex128)
        # "N<k>" is the projector |k><k| onto the state with exactly k
        # bosons on this site, as on the DMRG backends
        if name.startswith("N") and name[1:].isdigit():
            k = int(name[1:])
            if k>=n: return None
            p = np.zeros((n,n),dtype=np.complex128)
            p[k,k] = 1.0
            return p
        return None
    def local_operator(self,name,i):
        if not isinstance(i,(int,np.integer)) or not 0<=i<self.nsites:
            raise ValueError("no boson site %r" % (i,))
        M = self._local(name,int(i))
        if M is None: return None
        return [[(int(i),M)]]
    def get_operator(self,name,i=0):
        """A MultiOperator or an EDOperator as a (sector) matrix, or a
        single-site name at site i on the full space, built on first read"""
        if isinstance(name,str):
            key = (name,i)
            if key not in self.operators:
                lo = self.local_operator(name,i)
                if lo is None: raise KeyError(key)
                self.check_full_space()
                ids = [np.identity(n,dtype=np.complex128) for n in self.maxnb]
                self.operators[key] = one2many(ids,lo[0][0][1],int(i))
            return self.operators[key]
        return EDchain.get_operator(self,name,i)
    def get_identity(self):
        """Identity operator"""
        self.check_full_space()
        ids = [np.identity(n,dtype=np.complex128) for n in self.maxnb] # identities
        return one2many(ids)


class SpinBosonChain(EDchain):
    """Object that simultanously incorporates bosons and spins"""
    def __init__(self,sites):
        """Initialize the object"""
        # This class was never finished (the operator construction below
        # the raise does not exist), so say so up front rather than
        # falling over on the way there -- the line that used to raise
        # was `self.nsites = len(nsites)`, a TypeError on an int that
        # hid the intended message behind an unrelated traceback.
        raise NotImplementedError(
            "the ED backend for SpinBoson_Chain is not implemented yet; "
            "use mode=\"DMRG\" (itensor_version=3 or \"python\") on this "
            "chain, or Bosonic_Chain for a purely bosonic one")
        from ..bosonchain import is_boson,get_site
        nsites = len(sites) # number of sites
        idsites = [get_site(s) for s in sites] # transform the name to a number
        isboson = [is_boson(s) for s in idsites] # if this site is a boson 
        spins = [] # empty list
        bosons = [] # empty list
        for i in range(nsites): # loop over sites
            if isboson[i]: bosons.append(sites[i]) # add to bosons
            else: spins.append(sites[i]) # add to spins
        self.nsites = len(nsites) # number of sites
        raise NotImplementedError("Spin Boson Chain is not functional yet") # this is not finished
        EDchain.__init__(self) # parent initialization
        ### Now create all the operators




bosonchain = BosonChain # for backwards compatibility

