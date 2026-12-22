import numpy as np
import scipy.linalg as lg
from numpy.polynomial.polynomial import polyfit
#from statsmodels.tsa.ar_model import sarimax 


import warnings

#import pmdarima as pm

# Only the fits below are silenced (a rank-deficient polyfit, the log of a
# zero moment, statsmodels' convergence messages). Do not install a global
# filter here: this module is imported by every chain, so it would silence
# every warning of every dmrgpy script.


def power_transform(mus):
    """Return the direct and inverse transformations for a power law"""
    def f(x): 
        scale = np.array(range(len(x))) +1.# scale
        return x*scale
    def finv(x): 
        scale = np.array(range(len(x))) +1.# scale
        return x/scale
    return f,finv # return functions

def no_transform():
    """Return the direct and inverse transformations for a power law"""
    return lambda x: x,lambda x: x


def fit_power_transform(mus):
    """Fit to a power-law, and then transform"""
    y = np.abs(mus) # absolute value
    n = len(y) # number of points
    na = 3 # minimum number of points to average
    yi = [np.max(y[i:i+na]) for i in range(n-na)] # averge over several points
    yi = np.array(yi) # convert to array
    x = np.array(range(len(yi)))+1. # indexes
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        yl = np.log(yi) # logarithm
        xl = np.log(x) # logarithm
        c,stats = polyfit(xl,yl,1,full=True,w=x) # fit to a power law
    def f(x): 
        scale = np.array(range(len(x))) +1.# scale
        scale = np.power(scale,c[1]) # scaling
        return x/np.exp(c[0])/scale
    def finv(x):
        x = x*np.exp(c[0]) # scale back
        scale = np.array(range(len(x))) +1.# scale
        scale = np.power(scale,c[1]) # scaling
        return x*scale
    return f,finv





#def extrapolate_moments(mus,fac):
#    mus = extrapolate_moments_2(mus,np.sqrt(fac))
#    return extrapolate_moments_2(mus,np.sqrt(fac))

EXTRAPOLATION_MODES = ("plain","1/n","power")


def check_extrapolation_mode(mode):
    """kpm_extrapolate_mode must be one of EXTRAPOLATION_MODES; an unknown
    value used to run the whole moment computation and then fail with
    UnboundLocalError (2026-12-06 hole hunt, left open)."""
    if mode not in EXTRAPOLATION_MODES:
        raise ValueError("kpm_extrapolate_mode must be one of %s, got %r"
                         % (", ".join(repr(m) for m in EXTRAPOLATION_MODES),
                            mode))


def require_statsmodels():
    """The extrapolation fits an autoregressive model with statsmodels, an
    optional dependency (the extra dmrgpy[stats]). Checked with the mode,
    before any moment is computed: without it the whole moment
    computation ran and then failed on the import."""
    try:
        from statsmodels.tsa.ar_model import AutoReg # noqa: F401
    except ImportError as e:
        raise ImportError("kpm_extrapolate=True needs statsmodels, which "
                          "is not installed (pip install statsmodels, or "
                          "the extra dmrgpy[stats])") from e


def extrapolate_moments(mus0,fac,extrapolation_mode="1/n"):
    """The Chebyshev moments mus0 continued to int(fac*len(mus0)) moments
    by an autoregressive fit. The computed moments come back as they are.
    A moment <vj|T_k|vi> is at most ||vi|| ||vj|| in modulus, so the
    callers divide by that bound before the call and multiply it back
    after, and the predicted moments are kept within [-1,1], or within the
    largest computed moment when that is above 1 (mu_0 of a pair of equal
    vectors is the bound itself)."""
    check_extrapolation_mode(extrapolation_mode)
    mus0 = np.asarray(mus0)
    top = max(1.,np.max(np.abs(mus0))) # the bound of the predicted ones
    im = np.max(np.abs(mus0.imag))
    if im>1e-4*top: raise NotImplementedError("Moment extrapolation is not implemented for complex moments, max imaginary part %g" % im) # not implemented
    mus = mus0.real
    if extrapolation_mode=="plain":
        ftrans,ftransinv = no_transform()
    elif extrapolation_mode=="1/n": 
        ftrans,ftransinv = power_transform(mus)
    elif extrapolation_mode=="power": 
        ftrans,ftransinv = fit_power_transform(mus)
    train = ftrans(mus) # scale the moments
    T = len(mus)
    P = int(fac*T) # prediction
    out = np.array(mus0,dtype=np.complex128)
    if P<=T: return out # nothing to predict
    if not np.any(mus0): return np.zeros(P,dtype=np.complex128)
    lags = round(12*(len(train)/100.)**(1/4.))
    from statsmodels.tsa.ar_model import AutoReg
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        model = AutoReg(train,lags=lags,trend="ct").fit(cov_type="HC1") # get the model
        pred = model.predict(start=T,end=P-1) # prediction
    full = ftransinv(np.concatenate([train,pred])) # transform back
    return np.concatenate([out,np.clip(full[T:P],-top,top)])


def extrapolate_bounded(mus,bound,extrapolate):
    """extrapolate(mus), a call of extrapolate_moments, on the moments in
    units of their bound ||vi|| ||vj||, so that the result is linear in
    each of the two vectors. All the moments of a zero vector are zero."""
    mus = np.asarray(mus)
    if not bound>0.: return extrapolate(mus)
    return bound*np.asarray(extrapolate(mus/bound))






def deconvolution(es,gs,mode=None,delta0=1e-6,delta=None):
    if mode is None: return es,gs
    elif mode=="pm": # poor man deconvolution
        selfh = es - 1j/gs +1j*delta0 # finite size selfenergy
        self = es - 1j/gs - 1j*delta + 1j*delta0 # infinite selfenergy
        return es,1j/(es-self+1j*delta0) # return the sharpened one
    else: raise ValueError("Unknown deconvolution mode %s" % mode)












