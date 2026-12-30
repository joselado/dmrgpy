"""One quantity of a site under the names that the other kinds of site give it.

A cell can hold sites of different kinds, and the same quantity has then more
than one name: the number of particles is "N" on a spinless or a boson site and
"Ntot" on a spinful one, which has S+ and S- but no operator "Sx". The readers of
an infinite chain go over all the sites of the cell with one name, so they read
each site through `Quantities`. The solvers and the terms of H keep the names
that each site has."""

import numpy as np

# other names of one operator
_SAME = {"N": ("Ntot",), "n": ("N", "Ntot"), "Ntot": ("N",)}
# on a site with S+ and S-, as (coefficient, name)
_LADDER = {"Sx": [(0.5, "S+"), (0.5, "S-")], "Sy": [(-0.5j, "S+"), (0.5j, "S-")],
           "ISy": [(0.5, "S+"), (-0.5, "S-")]}
_SQUARES = ("Sx2", "Sy2", "Sz2")
# on a spinful site
_SPINFUL = {"projUp": [(1.0, "Nup"), (-1.0, "Nupdn")],
            "projDn": [(1.0, "Ndn"), (-1.0, "Nupdn")]}
# what a spinful site has once per spin, so that one operator leaves out a part
_PER_SPIN = {"C": "Cup or Cdn", "Cdag": "Cdagup or Cdagdn", "A": "Aup or Adn",
             "Adag": "Adagup or Adagdn"}


def _has(st, name):
    try:
        st.matrix(name)
    except (KeyError, ValueError):
        return False
    return True


def _is_half(st):
    """Whether the site is a spin 1/2, also a purified one (dimension 4)."""
    M = np.asarray(st.matrix("Sz"))
    return np.allclose(M @ M, np.eye(len(M))/4)


def parts(st, name):
    """[(coefficient, own name)]: the operator `name` as a sum of operators that
    the site type `st` has, and [] when the site has no such quantity (a spin
    under "N"). ValueError when it has the quantity and no such sum is known,
    since a zero there would be a wrong number."""
    if _has(st, name):
        return [(1.0, name)]
    for other in _SAME.get(name, ()):
        if _has(st, other):
            return [(1.0, other)]
    spinful = _has(st, "Cup")
    if spinful and name in _PER_SPIN:
        raise ValueError("a spinful site has {!r} once per spin: give {}".format(
            name, _PER_SPIN[name]))
    if spinful and name in _SPINFUL:
        return _SPINFUL[name]
    if not _has(st, "S+"):
        return []
    if name in _LADDER:
        return _LADDER[name]
    if name in _SQUARES and _is_half(st):
        return [(0.25, "Id")]
    if name in _SQUARES and spinful:         # S^2 is 3/4 of one electron
        return [(1.0 / 3, "S2")]
    if name in _SQUARES or name in _SPINFUL:
        raise ValueError("a site with a spin in the cell has no operator {!r}"
                         .format(name))
    return []


class _Site:
    def __init__(self, st):
        self._st = st

    def matrix(self, name):
        own = parts(self._st, name)
        if not own:
            return self._st.matrix(name)      # its own error
        if own == [(1.0, name)]:
            return self._st.matrix(name)
        return sum(c * self._st.matrix(x) for c, x in own)

    def matrix_or_zero(self, name):
        """The matrix of `name`, zero on a site without this quantity."""
        return (self.matrix(name) if parts(self._st, name)
                else 0.0 * self._st.matrix("Id"))


class Quantities:
    """The sites `sites` of a cell, read by the name of a quantity."""

    def __init__(self, sites):
        self._sites = sites

    def __getattr__(self, name):              # si, dim, ...
        if name.startswith("__"):             # what copy asks for
            raise AttributeError(name)
        return getattr(self.__dict__["_sites"], name)

    def site_type(self, p):
        return _Site(self._sites.site_type(p))
