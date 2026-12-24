import numpy as np

from ..fermionchain import Fermionic_Chain, Spinful_Fermionic_Chain_Native

def dm(self,**kwargs):
    """Return the density matrix of a wavefunction"""
    if isinstance(self.MBO,Fermionic_Chain): # fermionic object
        return dm_fermionic(self,**kwargs)
    if isinstance(self.MBO,Spinful_Fermionic_Chain_Native):
        return dm_native(self,**kwargs)
    raise NotImplementedError("get_dm is only implemented for a "
            "fermionic chain, got "+type(self.MBO).__name__)


def dm_native(self,inds=[0]):
    """The matrix of dm_fermionic for the modes inds of a chain of native
    electron sites (2i up and 2i+1 down on site i), whose C acts with a
    string on the other sites"""
    cm = self.MBO.get_correlation_matrix(wf=self,
            operators=[self.MBO.C[k] for k in inds]) # <Cdag_i C_j>, unit norm
    return cm.T*self.dot(self).real # that of the state as it is


def dm_fermionic(self,inds=[0]):
    """Compute the density matrix of a system"""
    inds = list(inds) # sites of the density matrix
    n = len(inds) # number of sites
    out = np.zeros((n,n),dtype=np.complex128) # complex output
    wfs = [self.MBO.C[k]*self for k in inds] # C_k |psi>, one per site
    for i in range(n):
        for j in range(n):
            out[i,j] = wfs[j].dot(wfs[i]) # <psi|Cdag_{inds[j]} C_{inds[i]}|psi>
    return out


