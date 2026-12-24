"""exp(i t h)|wf> of a Hermitian h by its Chebyshev expansion.

With e and w the middle and the half width of the band of h, and
x = (h-e)/w,

    exp(i t h) = exp(i t e) sum_n (2 - delta_n0) i^n J_n(t w) T_n(x),

J_n the Bessel functions (H. Tal-Ezer and R. Kosloff, J. Chem. Phys. 81, 3967
(1984); with MPS, J. C. Halimeh, F. Kolley and I. P. McCulloch, Phys. Rev. B
92, 115130). The vectors T_n(x)|wf> come from the recursion of KPM, one
truncated sum 2 x|a> - |b> each, and the result is one more truncated sum of
all of them. The number of vectors is |t| w plus a few, where the factorized
Taylor polynomial applies an MPO 8 times per unit of 2 |t| w.

J_n(t w) falls faster than exponentially beyond n = |t| w, so T_n is
truncated at the error that its coefficient lets into the result, and the
last vectors, the most entangled ones, stay cheap. The time is real here: an
exponential that grows, exp(tau h) with a real tau, amplifies these errors
along the steps (1e-3 at tau w = 14, 8 sites), and keeps the Taylor steps.
"""

import numpy as np

# The largest |t| w of one step
STEP = 4.0
# The size of the terms left out of one step
TAIL = 1e-9
# The cutoff of T_n is that of the chain times LOOSE over its squared
# coefficient, at most CUTOFF_MAX and at least that of the chain
LOOSE = 1e-2
CUTOFF_MAX = 1e-4
# The band is taken this much wider, since its edges come from a solve
MARGIN = 0.01


def available(chain):
    """Whether the session of chain forms the sums of the recursion"""
    return hasattr(getattr(chain, "_session", None), "combination")


def coefficients(z):
    """The coefficients of T_0(x), T_1(x), ... in exp(i z x), z real"""
    from scipy.special import jv
    n = np.arange(int(2*abs(z)) + 40)
    c = np.where(n == 0, 1, 2)*1j**(n % 4)*jv(n, z)
    left = np.cumsum(np.abs(c[::-1]))[::-1]
    return c[:max(2, int(np.nonzero(left > TAIL)[0].max()) + 1)]


def evolve(chain, h, wf, ts, erange):
    """The states exp(i t h)|wf> for the real times ts, in any order; erange
    is the band of h. The vectors T_n of one step serve every time inside
    it."""
    from .. import mpsinterop
    from ..mps import MPS
    from ..mpsalgebra import push_sweep_params, arithmetic_params
    from ..sketchstream import sketch_stream
    ts = [float(t) for t in ts]
    eref = 0.5*(float(erange[0]) + float(erange[1]))
    w = 0.5*(float(erange[1]) - float(erange[0]))*(1. + MARGIN)
    maxm, cut = arithmetic_params(chain)

    def number(d): # of steps for the time d
        return int(np.ceil(abs(d)*w/STEP - 1e-9))

    def step(v, ds):
        """exp(i d (h-eref))|v> for the d of ds, each within one step"""
        cs = [coefficients(d*w) for d in ds]
        top = np.zeros(max(len(c) for c in cs))
        for c in cs:
            top[:len(c)] = np.maximum(top[:len(c)], np.abs(c))
        left = np.maximum.accumulate(top[::-1])[::-1] # n or a later one
        left = np.maximum(left, 1e-30) # d = 0
        cuts = np.clip(cut*LOOSE/left**2, cut, max(cut, CUTOFF_MAX))
        T, a, b = [v], [1.], [0.]
        for cn in cuts[1:]:
            s.set_sweep_params(maxm, chain.nsweeps, float(cn), chain.noise)
            T.append(s.combination(x, T[-1:-3:-1], a, b))
            a, b = [2., 0.], [0., -1.]
        push_sweep_params(chain)
        return [s.sum_mps_weighted(T[:len(c)], [complex(z) for z in c])
                for c in cs]

    wf = mpsinterop.native(chain, wf) # of another chain or sector setting
    push_sweep_params(chain) # the MPO is built at the session's mpomaxm
    x = chain.toMPO((h - eref)*(1./w)).cpp_handle
    s, v, t0, out = chain._session, wf.cpp_handle, 0., []
    with sketch_stream(chain): # one generator for all the sums
        while len(out) < len(ts):
            d = ts[len(out)] - t0
            n = number(d)
            for _ in range(n - 1):
                v = step(v, [d/n])[0]
                t0 += d/n
            group = []
            for t in ts[len(out):]:
                if number(t - t0) > 1:
                    break
                group.append(t)
            new = step(v, [t - t0 for t in group])
            out += new
            v, t0 = new[-1], group[-1]
    return [(MPS(chain, cpp_handle=y)*complex(np.exp(1j*t*eref))).copy()
            for t, y in zip(ts, out)]
