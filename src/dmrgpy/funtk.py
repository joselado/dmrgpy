# toolkit to deal with functions and matrices

import numpy as np

def fun2list(f,n):
    """
    Transforma function into a list, where the first two entries
    are the indexes and the next one is the coupling
    """
    if f is None: return [] # empty list
    out = [] # empty list
    for i in range(n):
      for j in range(n):
        o = f(i,j)
        if np.abs(o)>1e-8:
            out.append([i,j,o]) # store
    return out # return list



def obj2fun(a,shape=None):
    """
    Transform an object into a function f(i,j): a function is returned as
    it is, and a matrix (array, nested list or sparse) gives its entries.
    A matrix that does not have the given shape is refused.
    """
    if callable(a): return a
    m = a.toarray() if hasattr(a,"toarray") else np.asarray(a)
    if m.ndim!=2 or m.dtype.kind not in "biufc":
        raise ValueError("Cannot convert object of type %s into a function: "
                "expected a function f(i,j) or a matrix" % type(a))
    if shape is not None and m.shape!=tuple(shape):
        raise ValueError("the matrix of couplings has shape %s, and the "
                "operators need %s" % (m.shape,tuple(shape)))
    return lambda i,j: m[i,j].item()


def obj2mat(a):
    """
    Transform an object into a matrix
    """
    if type(a)==np.matrix: return a
    elif callable(a): raise NotImplementedError("Converting a callable into a matrix is not implemented")

