import numpy as np

from ..fermionchain import Fermionic_Chain, Spinful_Fermionic_Chain_Native

def dm(self,inds=[0]):
    """The one-body density matrix <a_j^dag a_i> of a wavefunction, as it is
    and not normalized, on the modes inds: the C of a fermionic chain, the
    electron modes of a mixed chain (2k up and 2k+1 down of the location k,
    as in get_gr) and the A of a chain with bosons. A chain of spins only has
    no such matrix; get_rdm() is the reduced density matrix of its sites."""
    inds = [int(k) for k in inds]
    chain = self.MBO
    if isinstance(chain,Fermionic_Chain): # fermionic object
        if getattr(chain,"conserved_sector",None): # C_k leaves the sector
            return dm_native(self,inds)
        return dm_fermionic(self,inds)
    from ..pyfermion.mbfermion import MBFermion
    if isinstance(chain,MBFermion): return dm_fermionic(self,inds) # of ED
    ops = _modes(chain)
    if ops is None:
        raise NotImplementedError("get_dm is the one-body density matrix of "
            "fermions or bosons, and %s has none; get_rdm() of the chain is "
            "the reduced density matrix of its sites" % type(chain).__name__)
    ops = [ops[k] for k in inds]
    if any(o is None for o in ops):
        raise ValueError("get_dm: a mode of inds=%s is on a spin site" % inds)
    if self.mode=="ED": # exact, one product per entry
        n = len(ops)
        out = np.zeros((n,n),dtype=np.complex128)
        # up and down modes, 2k and 2k+1, are not mixed at a fixed Sz
        spins = (hasattr(chain,"fermionic")
                 and "Sz" in (chain.conserved_sector or {}))
        for i in range(n):
            for j in range(i,n):
                if spins and (inds[i]-inds[j])%2: continue
                out[i,j] = self.aMb(ops[j].get_dagger()*ops[i],self)
                out[j,i] = np.conjugate(out[i,j])
        return out
    return dm_native(self,inds,ops)


def _modes(chain):
    """The annihilation operator of every mode that inds of get_dm counts,
    None at a site without one, for a chain or for its ED object; None for
    a chain without modes"""
    from ..mixedchain import Mixed_Spin_Fermion_Chain
    from ..bosonchain import Bosonic_Chain, SpinBoson_Chain
    from ..edtk.mixededchain import MixedSpinFermionED
    from ..pyboson.boson import BosonChain, SpinBosonChain
    from .. import multioperator
    if isinstance(chain,Spinful_Fermionic_Chain_Native): return chain.C
    if isinstance(chain,Mixed_Spin_Fermion_Chain):
        from ..fermionchain import _green_modes
        return _green_modes(chain)[0]
    if isinstance(chain,(Bosonic_Chain,SpinBoson_Chain)):
        return [a if isinstance(a,multioperator.MultiOperator) else None
                for a in chain.A]
    if isinstance(chain,BosonChain): # the ED object of the two above
        here = getattr(chain,"isboson",[True]*chain.nsites)
        return [multioperator.obj2MO([["A",i]]) if b else None
                for i,b in enumerate(here)]
    if isinstance(chain,MixedSpinFermionED):
        out = []
        for p,f in enumerate(chain.fermionic): # two sites per fermion location
            if f: out.append(multioperator.obj2MO([["C",p]]))
            else: out += [None,None]
        return out
    return None


def dm_native(self,inds=[0],operators=None):
    """The matrix of dm_fermionic from the correlation matrix, for the
    operators of the modes inds, by default the C of the chain"""
    if operators is None: operators = [self.MBO.C[k] for k in inds]
    cm = self.MBO.get_correlation_matrix(wf=self,
            operators=operators) # <a_i^dag a_j>, unit norm
    return cm.T*self.dot(self).real # that of the state as it is


def dm_fermionic(self,inds=[0]):
    """Compute the density matrix of a system"""
    inds = list(inds) # sites of the density matrix
    n = len(inds) # number of sites
    out = np.zeros((n,n),dtype=np.complex128) # complex output
    cols = getattr(self.MBO,"_sector_cols",None)
    if cols is not None: # an ED state of a sector, which C_k leaves
        v = np.zeros(self.MBO.C[0].shape[1],dtype=np.complex128)
        v[cols] = np.asarray(self.v).reshape(-1)
        w = np.array([self.MBO.C[k]@v for k in inds])
        return w@np.conjugate(w).T
    wfs = [self.MBO.C[k]*self for k in inds] # C_k |psi>, one per site
    for i in range(n):
        for j in range(n):
            out[i,j] = wfs[j].dot(wfs[i]) # <psi|Cdag_{inds[j]} C_{inds[i]}|psi>
    return out


