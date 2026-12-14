"""Local spin matrices of the ED spin chain (pychain/build.py)"""
import numpy as np


def local_spin_matrices(s):
    """Sx, Sy and Sz of a spin s in the basis of its projections
    m = -s, ..., s, the local digit being m + s"""
    dim = int(round(2*s+1))
    m = np.arange(dim) - s # projection of each local state
    sp = np.zeros((dim,dim),dtype=np.complex128)
    for a in range(dim-1): # S+|m> = sqrt(s(s+1)-m(m+1)) |m+1>
        sp[a+1,a] = np.sqrt(s*(s+1) - m[a]*(m[a]+1))
    sm = sp.T.copy()
    sx = (sp + sm)/2.
    sy = (sp - sm)/2j
    sz = np.diag(m).astype(np.complex128)
    return sx,sy,sz
