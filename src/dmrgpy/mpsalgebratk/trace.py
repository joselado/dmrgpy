import numpy as np
from ..algebra import algebra


def trace(self,A,**kwargs):
    """Return the full trace of an operator"""
    from ..edtk.edchain import EDOperator
    if isinstance(A,EDOperator): return A.trace()
    return self.toMPO(A,**kwargs).trace() # compute the trace


def inverse_trace(self,A,mode="ED",n=10,delta=1e-2):
    """Tr(A^-1)/D, the average of the diagonal of the inverse of A over the D
    states of the space (of the conserved sector when one is set): exact
    with mode="ED", the default, and on DMRG the average over n random
    states, solved to a relative residual delta (applyinverse). ED takes
    both and has no use for them."""
    if self.get_mode(mode=mode)=="ED": return inverse_trace_ED(self,A)
    return stochastic_inverse_trace(self,A,n=n,delta=delta)


def inverse_trace_ED(self,A):
    """Return trace of the inverse of an operator"""
    M = self.toMPO(A,mode="ED").SO # extract the matrix
    L = M.shape[0] # dimension
    return algebra.trace(algebra.inv(M))/L # return the (average) trace


def stochastic_inverse_trace(self,A,n=10,delta=1e-2,mode="DMRG"):
    """Compute the inverse trace using the stochastic method"""
    from ..randommps import random_states
    wfs = random_states(self,mode=mode,n=n,orthogonal=True) # states
    n = len(wfs) # overwrite
    wBw = [wf.dot(self.applyinverse(A,wf,delta=delta)) for wf in wfs] # inverses
    from scipy.stats import tstd
#    print("Fluctuation",tstd(wBw)/np.sqrt(n))
    return np.sum(wBw)/len(wBw) # return the sum



