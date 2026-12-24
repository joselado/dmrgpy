"""exp(tau h)|wf> of a Hermitian h by its Chebyshev expansion.

With e and w the middle and the half width of the band of h, and
x = (h-e)/w,

    exp(tau h) = exp(tau e) [I_0(z) + 2 sum_n I_n(z) T_n(x)],  z = tau w,

for a real, imaginary or complex tau, I_n the modified Bessel functions
(H. Tal-Ezer and R. Kosloff, J. Chem. Phys. 81, 3967 (1984); with MPS,
J. C. Halimeh, F. Kolley and I. P. McCulloch, Phys. Rev. B 92, 115130). The
vectors T_n(x)|wf> come from the recursion of KPM, one truncated sum
2 x|a> - |b> each, and the result is one more truncated sum of all of them.
The number of vectors is |z| plus a few, where the factorized Taylor
polynomial applies an MPO 8 times per unit of 2|z|.

Each step has |z| at most STEP_REAL or STEP_IMAG. For a real tau the terms
of the sum are larger than the result by up to exp(|z|), and so is the
error of their truncation, so those steps are shorter.
"""

import numpy as np

# The largest |z| of one step, by the direction of tau
STEP_REAL = 1.0
STEP_IMAG = 4.0
# What the terms left out of one step may add, relative to exp(|Re z|)
TAIL = 1e-9
# The largest cutoff of a vector of the recursion
CUTOFF_MAX = 1e-4
# The band is taken this much wider, since its edges come from a solve
MARGIN = 0.01


def available(chain):
    """Whether the session of chain forms the sums of the recursion"""
    return hasattr(getattr(chain, "_session", None), "combination")


def coefficients(z, tail=TAIL):
    """The coefficients of T_0(x), T_1(x), ... in exp(z x)"""
    from scipy.special import iv
    a = abs(z)
    n = np.arange(int(2*a) + 40)
    c = np.where(n == 0, 1, 2)*iv(n, complex(z))
    left = np.cumsum(np.abs(c[::-1]))[::-1]
    m = np.nonzero(left > tail*np.exp(abs(np.real(z))))[0]
    c = c[:max(2, int(m.max()) + 1)]
    return c.real if np.imag(z) == 0 else c


def evolve(chain, h, wf, taus, erange):
    """The states exp(tau h)|wf> for the tau of the list taus, in any order;
    erange is the band of h. The vectors T_n of one step serve every tau of
    the list inside it."""
    from ..mps import MPS
    from ..mpsalgebra import push_sweep_params, arithmetic_params
    from ..sketchstream import sketch_stream
    taus = [complex(t) for t in taus]
    eref = 0.5*(float(erange[0]) + float(erange[1]))
    w = 0.5*(float(erange[1]) - float(erange[0]))*(1. + MARGIN)
    maxm, cut = arithmetic_params(chain)

    def number(d): # of steps for the distance d
        return int(np.ceil(abs(d.real)*w/STEP_REAL
                           + abs(d.imag)*w/STEP_IMAG - 1e-9))

    def step(v, ds):
        """exp(d (h-eref))|v> for the d of ds, each within one step"""
        cs = [coefficients(d*w) for d in ds]
        top = np.zeros(max(len(c) for c in cs))
        for c in cs:
            top[:len(c)] = np.maximum(top[:len(c)], np.abs(c))
        # T_n is truncated at the error that its coefficient, or that of a
        # later vector, lets into the sum
        left = np.maximum.accumulate(top[::-1])[::-1]
        T, a, b = [v], [1.], [0.]
        for cn in np.minimum(max(cut, CUTOFF_MAX), cut*(left[0]/left)**2)[1:]:
            s.set_sweep_params(maxm, chain.nsweeps, float(cn), chain.noise)
            T.append(s.combination(x, T[-1:-3:-1], a, b))
            a, b = [2., 0.], [0., -1.]
        push_sweep_params(chain)
        return [s.sum_mps_weighted(T[:len(c)], [complex(z) for z in c])
                for c in cs]

    push_sweep_params(chain) # the MPO is built at the session's mpomaxm
    x = chain.toMPO((h - eref)*(1./w)).cpp_handle
    s, v, t0, out = chain._session, wf.cpp_handle, 0j, []
    with sketch_stream(chain): # one generator for all the sums
        while len(out) < len(taus):
            d = taus[len(out)] - t0
            n = number(d)
            for _ in range(n - 1):
                v = step(v, [d/n])[0]
                t0 += d/n
            group = []
            for t in taus[len(out):]:
                if number(t - t0) > 1:
                    break
                group.append(t)
            new = step(v, [t - t0 for t in group])
            out += new
            v, t0 = new[-1], group[-1]
    return [(MPS(chain, cpp_handle=y)*complex(np.exp(t*eref))).copy()
            for t, y in zip(taus, out)]
