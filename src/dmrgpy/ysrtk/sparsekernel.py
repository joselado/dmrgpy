"""The sums of the broadening kernel as numba loops on one core:
sparse_sum with one width per pole (zaverage._sparse_half_line_density)
and window_sum with one width for all (zaverage._window_half_line_density).

sparse_sum makes the operations of the NumPy route in the same order, so
it gives the same numbers wherever NumPy and numba evaluate exp and log
alike (to the bit on a processor without AVX-512), and numbers that
differ by rounding where NumPy takes its AVX-512 exp and log (1e-15 of
the peak at most, measured on a Xeon Gold 6148). The poles go in the
chunks of the NumPy route, at most SPARSE_ENTRIES entries each. In a
chunk every pole adds its kernel at the points within its cut, pole by
pole and point by point, into a work array that starts at zero, and the
work array is then added to the result. That is what np.bincount of the
entries of the chunk does, so the sum over the poles of a point has the
same order. The kernel of an entry is the expression of the NumPy route
term by term.

What it saves is the list of entries: the NumPy route builds rows,
columns and the kernel of every entry (np.repeat, a cumulative sum and a
bincount per chunk), about 45 ns per entry, against 15 ns here, and holds
up to SPARSE_ENTRIES of them in memory at once.

window_sum takes ln(x/x') as the difference of two logarithms, formed
once per point and once per pole, so it is not the NumPy route to the bit:
the two differ by rounding, 1e-14 of the peak.

This module imports numba, so it is imported only where a loop is used,
and never on the import path of a chain."""

from math import exp, log, pi, sqrt

from numba import njit


@njit(cache=True, error_model="numpy") # a division by zero gives inf or
# nan as in NumPy, not ZeroDivisionError (no caller reaches one)
def sparse_sum(xs, xp, b, h, W, i0, cnt, omega0, norm, sqpi, chunk, acc):
    """Add to acc (len(xs) x m) the kernel of the poles xp (widths b,
    crossover weights h, weights W, n x m) at the sorted points xs, pole k
    summed over xs[i0[k]:i0[k] + cnt[k]], in the chunks of at most chunk
    entries of zaverage._sparse_half_line_density. norm is
    1/(omega0 sqrt(pi)) and sqpi sqrt(pi), both as NumPy computes them."""
    n, m = W.shape
    npts = xs.shape[0]
    work = acc.copy()
    start = 0
    while start < n:
        # the chunk of the NumPy route: the poles whose cumulative count of
        # entries from start stays within chunk, and at least one
        tot = 0
        stop = start
        while stop < n and tot + cnt[stop] <= chunk:
            tot += cnt[stop]
            stop += 1
        if stop == start:
            tot = cnt[start]
            stop = start + 1
        if tot > 0:
            for i in range(npts):
                for j in range(m):
                    work[i, j] = 0.0
            for k in range(start, stop):
                p = xp[k]
                bk = b[k]
                hk = h[k]
                on = hk > 0.0 and p > 0.0
                gs = hk < 1.0
                for i in range(i0[k], i0[k] + cnt[k]):
                    xg = xs[i]
                    K = 0.0
                    if on:
                        t = log(xg/p)/bk - bk/4.0
                        K = hk*exp(-(t*t))/(bk*xg*sqpi)
                    if gs:
                        u = (xg - p)/omega0
                        v = (xg + p)/omega0
                        K = K + (1.0 - hk)*norm*(exp(-(u*u)) + exp(-(v*v)))
                    for j in range(m):
                        work[i, j] += K*W[k, j]
            for i in range(npts):
                for j in range(m):
                    acc[i, j] += work[i, j]
        start = stop


@njit(cache=True, error_model="numpy")
def window_sum(xs, lx, ix, xp, lp, b, h, W, i0, i1, omega0, acc):
    """Add to acc (len(xs) x m) the kernel of the poles xp (widths b,
    crossover weights h, weights W, n x m) at the sorted points xs, pole k
    summed over xs[i0[k]:i1[k]]. lx, ix: ln x and 1/x of the points; lp:
    ln x' of the poles."""
    n, m = W.shape
    norm = 1.0/(omega0*sqrt(pi))
    for k in range(n):
        hk, bk, p = h[k], b[k], xp[k]
        on, gs = hk > 0.0 and p > 0.0, hk < 1.0
        ib = 1.0/bk
        c, s, g = hk*ib/sqrt(pi), lp[k]*ib + 0.25*bk, (1.0 - hk)*norm
        for i in range(i0[k], i1[k]):
            K = 0.0
            if on:
                t = lx[i]*ib - s
                K = c*exp(-t*t)*ix[i]
            if gs:
                u, v = (xs[i] - p)/omega0, (xs[i] + p)/omega0
                K += g*(exp(-u*u) + exp(-v*v))
            for j in range(m):
                acc[i, j] += K*W[k, j]
