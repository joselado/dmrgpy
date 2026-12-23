"""The (frequency, r) cells of adaptive broadening (nrgspectral._Cells)
summed by one numba loop per block pair and operator.

The NumPy route (nrgspectral._Collector.cell_index and add_indexed) makes
about fifteen array passes and three logarithms per pole, for the poles of
weight zero too, and its bincount runs over the span of the cell keys of
the pair. The loop skips the poles of weight zero and forms the cell of a
pole once.

This module imports numba, so it is imported only where the loop is used
(nrgspectral._Cells.add_poles)."""

from math import log, log10

import numpy as np
from numba import njit


@njit(cache=True, error_model="numpy")
def cell_sum(w, r, W, key, lw, lr, start, lw0, nper, w_min, nb, rmin, rmax,
             lrmin, rs, rbins, tab):
    """Add W, |W|, |W| ln|w| and |W| ln r of the poles from start on to
    the rows of tab (cells x 4) of their cells. key, lw and lr hold the
    cell, ln|w| and ln r of each pole, filled here where key is negative.
    The cell is that of _Collector.cell_index: the bin of log10|w| on the
    mesh (lw0, nper, w_min; nb bins on each side, or -1 for no top) times
    rbins plus the bin of ln r (lrmin and rs its origin and scale), with r
    clipped to [rmin, rmax]. Returns the first pole whose cell is above
    the table, or the number of poles."""
    cap, n, inv10 = tab.shape[0], W.shape[0], 1.0/log(10.0)
    for i in range(start, n):
        x = W[i]
        if x == 0.0:
            continue
        k = key[i]
        if k < 0:
            rr = min(max(r[i], rmin), rmax)
            lrr = log(rr)
            j = int((lrr - lrmin)*rs)
            j = min(max(j, 0), rbins - 1)
            a = abs(w[i])
            if a < w_min:
                f, la = 0, 0.0
            else:
                la = log(a)
                v = (la*inv10 - lw0)*nper
                d = v - np.floor(v)
                if d < 1e-7 or d > 1.0 - 1e-7: # next to the edge of a bin:
                    # the logarithm that decides it on the NumPy route
                    v = (log10(a) - lw0)*nper
                b = max(int(v), 0)
                if nb >= 0:
                    b = min(b, nb - 1)
                f = 1 + 2*b + (1 if w[i] < 0.0 else 0)
            k = f*rbins + j
            key[i], lw[i], lr[i] = k, la, lrr
        if k >= cap:
            return i
        ax = abs(x)
        tab[k, 0] += x
        tab[k, 1] += ax
        tab[k, 2] += ax*lw[i]
        tab[k, 3] += ax*lr[i]
    return n
