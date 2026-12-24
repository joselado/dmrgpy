"""The sum of the broadening kernel as a numba loop on one core
(sparse_sum), for one width per pole (zaverage._sparse_half_line_density)
and one width for all (zaverage._window_half_line_density).

The kernel of a pole is formed on the points of its window with loops that
the compiler vectorizes: the logarithm and the exponential are written out
(_logs, _exps, both within one or two units in the last place), since a
call of log or exp per entry was two thirds of the cost. The numbers are
those of the NumPy route to rounding, about 1e-15 of the peak. An entry
costs about 14 ns, against 45 ns with the calls, and nothing is stored per
entry.

This module imports numba, so it is imported only where a loop is used,
and never on the import path of a chain."""

from math import pi, sqrt

import numpy as np
from numba import njit

MANT, ONE = np.uint64(0x000FFFFFFFFFFFFF), np.uint64(0x3FF0000000000000)
BIAS, SHIFT = np.uint64(0x4330000000000000), np.uint64(52)


@njit(cache=True, error_model="numpy")
def _logs(x, frac, expo, out, n):
    """out = ln x for the n first entries of x, positive normal numbers;
    frac and expo are work arrays. It is the reduction x = 2^e m with m in
    [sqrt(1/2), sqrt(2)) and the polynomial of fdlibm in
    s = (m - 1)/(m + 1), within one unit in the last place, on unsigned
    integers and without a call, so that the compiler vectorizes it."""
    xb, fb, eb = x.view(np.uint64), frac.view(np.uint64), expo.view(np.uint64)
    for i in range(n): # m in [1, 2), and 2^52 + 1023 + e as a float
        fb[i] = (xb[i] & MANT) | ONE
        eb[i] = (xb[i] >> SHIFT) | BIAS
    for i in range(n):
        m = frac[i]
        up = 1.0 if m > 1.4142135623730951 else 0.0
        k = expo[i] - 4503599627371519.0 + up
        f = m*(1.0 - 0.5*up) - 1.0
        s = f/(2.0 + f)
        z = s*s
        R = z*(6.666666666666735130e-01 + z*(3.999999999940941908e-01
            + z*(2.857142874366239149e-01 + z*(2.222219843214978396e-01
            + z*(1.818357216161805012e-01 + z*(1.531383769920937332e-01
            + z*1.479819860511658591e-01))))))
        h = 0.5*f*f
        out[i] = k*6.93147180369123816490e-01 - (
            (h - (s*(h + R) + k*1.90821492927058770002e-10)) - f)


@njit(cache=True, error_model="numpy")
def _exps(x, work, n):
    """x = exp(x) for the n first entries of x, all of them <= 0 (below
    -700 the result is exp(-700)). The reduction is x = k ln 2 + r with
    |r| <= ln(2)/2, the Taylor series to r^13 (the next term is 4e-18),
    and 2^k from its bits; work is a work array."""
    bits = work.view(np.uint64)
    for i in range(n):
        v = max(x[i], -700.0)
        k = np.floor(v*1.4426950408889634 + 0.5)
        r = (v - k*6.93147180369123816490e-01) - k*1.90821492927058770002e-10
        work[i] = k + 4503599627371519.0 # 2^52 + 1023 + k
        x[i] = 1.0 + r*(1.0 + r*(1/2. + r*(1/6. + r*(1/24. + r*(1/120.
            + r*(1/720. + r*(1/5040. + r*(1/40320. + r*(1/362880.
            + r*(1/3628800. + r*(1/39916800. + r*(1/479001600.
            + r/6227020800.))))))))))))
    for i in range(n):
        bits[i] = bits[i] << SHIFT
    for i in range(n):
        x[i] *= work[i]


@njit(cache=True, error_model="numpy") # a division by zero gives inf or
# nan as in NumPy, not ZeroDivisionError (no caller reaches one)
def sparse_sum(xs, xp, b, h, W, i0, cnt, omega0, acc):
    """Add to acc (len(xs) x m) the kernel of the poles xp (widths b,
    crossover weights h, weights W, n x m) at the sorted points xs, pole k
    summed over xs[i0[k]:i0[k] + cnt[k]]: the entries of
    zaverage._half_line_kernel."""
    n, m = W.shape
    npts = xs.shape[0]
    out = np.zeros((m, npts)) # a contiguous row per curve
    K, t, u = np.empty(npts), np.empty(npts), np.empty(npts)
    wa, wb = np.empty(npts), np.empty(npts)
    norm, sqpi = 1.0/(omega0*sqrt(pi)), sqrt(pi)
    for k in range(n):
        p, bk, hk, c = xp[k], b[k], h[k], cnt[k]
        if c == 0:
            continue
        x = xs[i0[k]:i0[k] + c]
        if hk > 0.0 and p > 0.0: # the log-Gaussian
            for i in range(c):
                u[i] = x[i]/p
            _logs(u, wa, wb, t, c)
            for i in range(c):
                v = t[i]/bk - bk/4.0
                t[i] = -(v*v)
            _exps(t, wa, c)
            f = hk/(bk*sqpi)
            for i in range(c):
                K[i] = f*t[i]/x[i]
        else:
            for i in range(c):
                K[i] = 0.0
        if hk < 1.0: # the Gaussian and its reflection at x = 0
            f = (1.0 - hk)*norm
            for s in (-p, p):
                for i in range(c):
                    v = (x[i] + s)/omega0
                    t[i] = -(v*v)
                _exps(t, wa, c)
                for i in range(c):
                    K[i] += f*t[i]
        for j in range(m):
            w = W[k, j]
            if w == 0.0:
                continue
            o = out[j, i0[k]:i0[k] + c]
            for i in range(c):
                o[i] += w*K[i]
    for i in range(npts):
        for j in range(m):
            acc[i, j] += out[j, i]
