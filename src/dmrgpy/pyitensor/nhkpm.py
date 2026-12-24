"""The recursion of the non-Hermitian KPM (Chain.nhkpm_moments), on dense
states and on charge blocks (blockkpm.py).

With w = (z-H)/E_max, h = [[0, w], [w^dagger, 0]] and D the derivative of h
with respect to w^dagger, the moment of order j is

    mu_j = <(0, b)| T'_j |(a, 0)>,

T_j the Chebyshev polynomials of h and T'_j their derivatives, which obey
T'_{j+1} = 2 D T_j + 2 h T'_j - T'_{j-1}. Only odd orders are nonzero. The
two sequences t_j = T_j (a, 0) and v_j = T'_j (a, 0) are single states, in
the upper or in the lower row by the parity of j.
"""

import numpy as np


def sequences(add, w, wd, a, order):
    """(j, t_{j-1}, t_j, v_{j-1}, v_j) for j = 2 .. order. add(*terms) is
    the compressed sum of terms (c, w, x), (c, wd, x) and (c, None, x)."""
    t0, t1, v0, v1 = a, add((1.0, wd, a)), None, a
    for j in range(2, order + 1):
        op = wd if j % 2 else w
        terms = [(2.0, op, v1)]
        if j % 2:
            terms.append((2.0, None, t1))
        if v0 is not None:
            terms.append((-1.0, None, v0))
        v0, v1 = v1, add(*terms)
        t0, t1 = t1, add((2.0, op, t1), (-1.0, None, t0))
        yield j, t0, t1, v0, v1


def moments(add, inner, w, wd, a, b, n):
    """mu_1, mu_3, .. mu_{2n-1}, with inner(x, y) = <x|y>"""
    return [inner(b, a)] + [inner(b, v) for j, _, _, _, v in
                            sequences(add, w, wd, a, 2*n - 1) if j % 2]


def doubled(add, inner, product, w, wd, a, b, n):
    """The same for w^T = w and b = c conj(a), from the vectors up to the
    order n, with product(x, y) = x^T y.

    T_{2m+1} = 2 T_{m+1} T_m - h gives
        T'_{2m+1} = 2 (T'_{m+1} T_m + T_{m+1} T'_m) - D.
    The conjugate of h is h with its two rows and its two columns swapped,
    so the vectors that start from b on the left are the conjugates of those
    that start from a, and
        mu_{2m+1} = 2 conj(c) (v_{m+1}^T t_m + t_{m+1}^T v_m) - mu_1.
    The orders up to n are read directly."""
    c = np.conj(product(b, a))/inner(a, a) # the conjugate of c
    mu = np.zeros(n, dtype=complex)  # mu[k] is of the order 2k+1
    mu[0] = inner(b, a)
    for j, t0, t1, v0, v1 in sequences(add, w, wd, a, n):
        if j % 2:
            mu[(j - 1)//2] = inner(b, v1)
        if 2*j - 1 > n:
            mu[j - 1] = 2.0*c*(product(v1, t0) + product(t1, v0)) - mu[0]
    return list(mu)
