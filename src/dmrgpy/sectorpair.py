"""Dynamical correlators in a conserved sector for a pair of operators that
changes the conserved charge, by every submode but KPM and SECTOR.

The correlator of a state of a sector,

    S(w) = sum_n <0|A|n><n|B|0> delta(w - (E_n - E_0)),

is well defined also when B takes |0> out of the sector: H conserves the
charge, so nothing but the sectors that B|0> has a part in enters, and E_0
stays the energy of |0>. The sector is needed to find |0> and for nothing
after it. So the correlator runs on a copy of the chain without the sector
that holds the same state with the same energy (import_mps on DMRG, the
vector on the full space on ED). The exact sum of ED, submode="ED", averages
over a degenerate ground level, so it takes the states of the sector and not
one of them (ground_level_ed). KPM keeps its own route (kpmsector.py),
whose window is that of the sector of B|0>, and SECTOR solves its sectors
itself.
"""

import numpy as np

from .multioperatortk import charge as chargetk

# the submodes that serve such a pair themselves
OWN_ROUTE = ("KPM", "SECTOR")


def changes_charge(self, name):
    """Whether the pair name=(A,B) of a chain in a sector has an operator
    that does not keep the charges the sector fixes. A prebuilt operator
    carries no terms to read a charge from and counts as one that does."""
    sector = getattr(self, "conserved_sector", None)
    if not sector or name is None:
        return False
    from .multioperator import MultiOperator
    if not all(isinstance(x, MultiOperator) for x in name):
        return False
    names = tuple(sorted(sector))

    def keeps(op):
        q = chargetk.multioperator_charge(self, op, names)
        return q is not None and not any(q)
    return not all(keeps(op) for op in name)


def without_sector(self, mode, submode=None):
    """A copy of the chain with no conserved sector whose ground state is
    the one of the sector."""
    if submode == "EX":
        # its lowest states would be those of every sector
        raise NotImplementedError(
            "get_dynamical_correlator(submode=\"EX\"): in a conserved sector "
            "a pair that changes the charge needs the lowest states of "
            "another sector; submode=\"SECTOR\" sums over those")
    wf = self.get_gs(mode=mode) # a free read on a solved chain
    out = self.clone()
    out.set_conserved_sector()
    if mode == "DMRG":
        # a clone starts with no state: without this it would solve for the
        # global ground state
        out.set_gs(out.import_mps(wf))
        return out
    from .edtk.edchain import State
    cols = self._ed_reader()._sector_cols
    obj = out._ed_reader()
    v = np.zeros(obj.sector_dimension(), dtype=np.asarray(wf.v).dtype)
    v[cols] = np.asarray(wf.v).reshape(-1)
    out.set_gs(State(v, obj))
    return out


def _lehmann_ed(self, name, weights, es, delta):
    """The Lehmann sum of a pair that leaves the sector on ED: the initial
    states are those of the sector, weights(x) of their energies x above the
    lowest one, ascending, and the final states those of the full space"""
    from .edtk.dynamics import dynamical_sum_thermal_closed
    ed = self._ed_reader()
    out = self.clone()
    out.set_conserved_sector()
    full = out._ed_reader()
    cols = ed._sector_cols
    en, v = ed.get_diagonalized_hamiltonian()
    em, w = full.get_diagonalized_hamiltonian()
    en, em, v, w = (np.asarray(x) for x in (en, em, v, w))
    p = np.asarray(weights(en - en.min()), dtype=float)
    keep = p > 0
    en, v, p = en[keep], v[:, keep], p[keep]
    A = np.asarray(v.conj().T @ (full.get_operator(name[0]).tocsr()[cols] @ w))
    B = np.asarray(w.conj().T @ (full.get_operator(name[1]).tocsc()[:, cols]
                                 @ v))
    es = np.asarray(es, dtype=float)
    s = dynamical_sum_thermal_closed(
        en, em, es, float(delta), np.ascontiguousarray(A, dtype=complex),
        np.ascontiguousarray(B, dtype=complex), p/p.sum())
    return es, 1j*s/(2*np.pi)


def averages_ground_level(self, mode, kwargs):
    """Whether the call is the exact sum of ED at T=0 for the solved ground
    level, which averages over the states of a degenerate one"""
    from .algebra import algebra
    if (mode != "ED" or kwargs.get("submode", "KPM") != "ED"
            or kwargs.get("wf0") is not None):
        return False
    ed = self._ed_reader()
    return (not getattr(ed, "_injected_state", False)
            and algebra.is_hermitian(ed.get_hamiltonian()))


def ground_level_ed(self, name, submode="ED", wf0=None, delta=2e-2, dex=1e-5,
                    es=np.linspace(-1.0, 10.0, 600)):
    """The correlator at T=0 on ED of a pair that leaves the sector, averaged
    with equal weights over the states of the sector within dex of its lowest
    level, as edtk.dynamics.dynamical_correlator_ED does for a pair that
    keeps the charge. One state of a degenerate level is an arbitrary choice:
    on a Heisenberg triangle at Sz=1/2 the three sites had three curves."""
    from .cvm import check_delta
    from .edtk.dynamics import check_dex_sensitivity
    check_delta(delta)

    def weights(x):
        check_dex_sensitivity(x, dex, delta=delta)
        return x < dex
    return _lehmann_ed(self, name, weights, es, delta)


def thermal_ed(self, name, T, submode="KPM", delta=2e-2,
               es=np.linspace(-1.0, 10.0, 600)):
    """The correlator at T>0 on ED of a pair that leaves the sector: the
    initial states and Z are those of the sector, the final states those of
    the full space"""
    from .algebra import algebra
    from .cvm import check_delta
    check_delta(delta)
    if submode != "ED":
        raise NotImplementedError("get_dynamical_correlator: T>0 on ED is "
                                  "implemented for submode=\"ED\", got %r"
                                  % (submode,))
    if not algebra.is_hermitian(self._ed_reader().get_hamiltonian()):
        raise NotImplementedError("get_dynamical_correlator: T>0 is not "
                                  "implemented for non-Hermitian Hamiltonians")
    return _lehmann_ed(self, name, lambda x: np.exp(-x/T), es, delta)
