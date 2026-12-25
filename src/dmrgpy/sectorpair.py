"""Dynamical correlators in a conserved sector for a pair of operators that
changes the conserved charge, by every submode but KPM and SECTOR.

The correlator of a state of a sector,

    S(w) = sum_n <0|A|n><n|B|0> delta(w - (E_n - E_0)),

is well defined also when B takes |0> out of the sector: H conserves the
charge, so nothing but the sectors that B|0> has a part in enters, and E_0
stays the energy of |0>. The sector is needed to find |0> and for nothing
after it. So the correlator runs on a copy of the chain without the sector
that holds the same state with the same energy (import_mps on DMRG, the
vector on the full space on ED). KPM keeps its own route (kpmsector.py),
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


def require_conserved(self, ops, what):
    """Raise unless every operator of ops keeps the charges the sector of the
    chain fixes"""
    names = tuple(sorted(getattr(self, "conserved_sector", None) or {}))
    for x in ops if names else ():
        if chargetk.multioperator_charge(self, x, names) != (0,)*len(names):
            raise ValueError("%s has to conserve the sector %s"
                             % (what, self.conserved_sector))


def without_sector(self, mode, submode=None, wf=None):
    """A copy of the chain with no conserved sector whose ground state is
    the one of the sector, or the state wf of the sector."""
    if submode == "EX":
        # its lowest states would be those of every sector
        raise NotImplementedError(
            "get_dynamical_correlator(submode=\"EX\"): in a conserved sector "
            "a pair that changes the charge needs the lowest states of "
            "another sector; submode=\"SECTOR\" sums over those")
    if wf is None:
        wf = self.get_gs(mode=mode) # a free read on a solved chain
    out = self.clone()
    out.set_conserved_sector()
    if mode == "DMRG":
        # a clone starts with no state: without this it would solve for the
        # global ground state
        out.set_gs(out.import_mps(wf))
        return out
    from .edtk.edchain import State
    ed = self._ed_reader()
    cols = ed._sector_cols
    obj = out._ed_reader()
    x = np.asarray(ed.state_vector(wf, "wf=")).reshape(-1)
    v = np.zeros(obj.sector_dimension(), dtype=x.dtype)
    v[cols] = x
    out.set_gs(State(v, obj))
    return out


def thermal_ed(self, name, T, submode="KPM", delta=2e-2,
               es=np.linspace(-1.0, 10.0, 600)):
    """The correlator at T>0 on ED of a pair that leaves the sector: the
    initial states and Z are those of the sector, the final states those of
    the full space"""
    from .algebra import algebra
    from .cvm import check_delta
    from .edtk.dynamics import dynamical_sum_thermal_closed
    check_delta(delta)
    if submode != "ED":
        raise NotImplementedError("get_dynamical_correlator: T>0 on ED is "
                                  "implemented for submode=\"ED\", got %r"
                                  % (submode,))
    ed = self._ed_reader()
    h = ed.get_hamiltonian()
    if not algebra.is_hermitian(h):
        raise NotImplementedError("get_dynamical_correlator: T>0 is not "
                                  "implemented for non-Hermitian Hamiltonians")
    out = self.clone()
    out.set_conserved_sector()
    full = out._ed_reader()
    cols = ed._sector_cols
    en, v = algebra.eigh(h)
    em, w = algebra.eigh(full.get_hamiltonian())
    v, w = np.asarray(v), np.asarray(w)
    A = np.asarray(v.conj().T @ (full.get_operator(name[0]).tocsr()[cols] @ w))
    B = np.asarray(w.conj().T @ (full.get_operator(name[1]).tocsc()[:, cols]
                                 @ v))
    p = np.exp(-(en - en.min())/T)
    es = np.asarray(es, dtype=float)
    s = dynamical_sum_thermal_closed(
        np.asarray(en), np.asarray(em), es, float(delta),
        np.ascontiguousarray(A, dtype=complex),
        np.ascontiguousarray(B, dtype=complex), p/p.sum())
    return es, 1j*s/(2*np.pi)
