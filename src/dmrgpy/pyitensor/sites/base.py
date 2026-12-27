"""SiteType: a local Hilbert space plus its table of named single-site
operators, as a plain (dim,dim) complex matrix per operator name.

Every matrix here uses the same axis convention as the ITensor v3 site
headers it was transcribed from (mpscpp3/ITensor/itensor/mps/sites/*.h and
mpscpp3/extra/*.h): each of those files builds its operators as
`Op = ITensor(dag(s), prime(s))` and then calls `Op.set(unprimed_state,
primed_state, value)` per nonzero entry -- i.e. the *unprimed* leg is the
"input"/ket index and the *primed* leg is the "output" index, matching
mpscpp3/chain_session.h's own apply_mpo() convention of always noPrime()-ing
the physical index after an MPO application to restore it to a plain ket.
So here, `matrix(name)[a, b]` is the value ITensor's `Op.set(state(a+1),
prime(state(b+1)), value)` would have set: contracting axis 0 (unprimed)
against a ket's physical index and reading off axis 1 (primed) as the new
one reproduces the same operator.
"""

import numpy as np


def build_matrix(dim, entries):
    """entries: iterable of (in_state, out_state, value), 1-based (matching
    the site headers' own IndexVal numbering)."""
    m = np.zeros((dim, dim), dtype=complex)
    for i, j, v in entries:
        m[i - 1, j - 1] = v
    return m


class SiteType:
    dim = None
    _states = {}
    _OPS = None  # set by each subclass to a dict name -> (dim,dim) ndarray
    # Charge tables for conserved-sector mode (sector.py): quantum-number
    # name -> one integer charge per basis state, in the same 1-based basis
    # order as _states/_OPS. Names and units follow ITensor's own site
    # headers exactly ("Nf" particle number, "Sz" in integer 2*Sz units so
    # a spin-1/2 carries +-1, "Nb" boson occupation), since dmrgpy's Python
    # API spells a sector target the same way on both backends. A site type
    # with no entry here has no additive charge -- the parafermion sites.
    _QN = {}
    # The charges a sector asks for by name: name -> (n, one integer per
    # basis state), where n is the modulus of a charge defined modulo n
    # (integers in 0..n-1) and 0 for one that adds up. "Pf" is the parity of
    # the number of fermions and "T" the clock charge of the Z_n sites, as in
    # ITensor's site headers. "Nexc" is the number of excitations of a chain
    # with bosons: the bosons, the steps of every spin from its lowest state
    # and the up electrons. "Pb" is its parity, and "Ps" that of the spins
    # and the up electrons alone. They are kept apart from _QN, since every
    # reader of qn_names() adds charges as integers, and since the others
    # follow from those of _QN when H conserves them one by one.
    _MODQN = {}

    @classmethod
    def qn_names(cls):
        """The conserved quantities this site type can carry, sorted --
        the pyitensor counterpart of mpscpp3/get_sites.h's
        site_qn_names()."""
        return tuple(sorted(cls._QN))

    @classmethod
    def charges(cls, name):
        """Per-basis-state charges under quantum number `name`, as a tuple
        of dim integers (0-based state order)."""
        if name in cls._MODQN:
            return cls._MODQN[name][1]
        return cls._QN[name]

    @classmethod
    def modular_names(cls):
        """The charges by name this site type can carry, sorted"""
        return tuple(sorted(cls._MODQN))

    @classmethod
    def modulus(cls, name):
        """n for a charge defined modulo n, 0 for an additive one or one
        that this site type does not carry"""
        return cls._MODQN[name][0] if name in cls._MODQN else 0

    @classmethod
    def state(cls, name):
        """1-based index of a named basis state -- mirrors each site
        header's own state(string) method."""
        return cls._states[name]

    @classmethod
    def matrix(cls, opname):
        if opname == "Id":
            return np.eye(cls.dim, dtype=complex)
        ops = cls._OPS
        if opname in ops:
            return ops[opname]
        if opname in ("F", "FermiPhase"):
            # SiteSet::op()'s own generic fallback (siteset.h): a site type
            # that never defines "F" itself (every non-fermionic site here)
            # gets a trivial identity F, so Jordan-Wigner string threading
            # through it in a later phase is a no-op, as it should be for a
            # non-fermionic local Hilbert space.
            return np.eye(cls.dim, dtype=complex)
        raise ValueError("Operator '{}' not recognized for site type {}".format(
            opname, cls.__name__))

    @staticmethod
    def is_fermionic(opname):
        """Name-based classification, mirrors ITensor's own isFermionic()
        (mpscpp3/ITensor/itensor/mps/autompo.cc): any operator name
        starting with 'C' is fermionic for Jordan-Wigner purposes, on every
        site type, independent of what that site's own operator table
        actually contains."""
        return bool(opname) and opname[0] == "C"


def is_fermionic(opname):
    """Free-function form of SiteType.is_fermionic -- this classification
    never actually depends on which site it's evaluated at (autompo.cc's
    isFermionic(SiteTerm) only ever looks at the operator name), so a
    Phase-3 AutoMPO port can call this directly instead of routing through
    a particular site instance."""
    return SiteType.is_fermionic(opname)
