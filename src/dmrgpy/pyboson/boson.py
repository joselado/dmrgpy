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
        if name=="Id": return [[]] # of no site
        if not isinstance(i,(int,np.integer)) or not 0<=i<self.nsites:
            raise ValueError("no boson site %r" % (i,))
        M = self._local(name,int(i))
        if M is None: return None
        return [[(int(i),M)]]
    def get_operator(self,name,i=0):
        """A MultiOperator or an EDOperator as a (sector) matrix, or a
        single-site name at site i on the full space, built on first read"""
        if isinstance(name,str):
            if name=="Id": return self.get_identity()
            key = (name,i)
            if key not in self.operators:
                lo = self.local_operator(name,i)
                if lo is None: raise KeyError(key)
                self.check_full_space()
                ids = [np.identity(n,dtype=np.complex128) for n in self.maxnb]
                self.operators[key] = one2many(ids,lo[0][0][1],int(i))
            return self.operators[key]
        return EDchain.get_operator(self,name,i)

class SpinBosonChain(BosonChain):
    """ED of a chain of spins and boson modes, from the type codes of its
    sites: 2S+1 for a spin S, 100+d for a mode of d levels. A spin digit
    runs over m = S, S-1, ..., -S, a boson digit over the occupation."""
    def __init__(self,sites):
        self.isboson = [int(s)>100 for s in sites]
        BosonChain.__init__(self,[int(s)-100 if int(s)>100 else int(s)
                                  for s in sites])
    def _local(self,name,i):
        """The local matrix of a single-site name, with the names of the
        site types of the DMRG backends; None if unknown"""
        if self.isboson[i]: return BosonChain._local(self,name,i)
        from ..edtk.mixededchain import spin_matrices
        d = self.localdim[i]
        if name in ("Id","F"): return np.identity(d,dtype=np.complex128)
        sx,sy,sz,sp,sm = spin_matrices(d)
        ops = {"Sx":sx,"Sy":sy,"Sz":sz,"Sp":sp,"S+":sp,"Sm":sm,"S-":sm,
               "Sx2":sx@sx,"Sy2":sy@sy,"Sz2":sz@sz,
               "S2":sx@sx+sy@sy+sz@sz}
        return ops.get(name)


bosonchain = BosonChain # for backwards compatibility

