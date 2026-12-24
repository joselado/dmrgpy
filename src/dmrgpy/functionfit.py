import numpy as np
from scipy.optimize import minimize

def fit(f,x0,ntries=10,method="Powell"):
    """Fit a function several times, and estimate the error"""
    error = np.inf
    x = None
    for i in range(ntries):
        opt = minimize(f,x0,method=method) # minimize function
        fx = f(opt.x)
        if fx<error: # False for a NaN
            x = opt.x + 0. # store
            error = fx
        x0 = np.random.random(x0.shape) # new guess
    if x is None:
        raise RuntimeError("fit: the function is not finite at the end of "
                "any of the %d starts" % ntries)
    return x



