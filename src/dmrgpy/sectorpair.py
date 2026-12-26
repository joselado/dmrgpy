"""Dynamical correlators in a conserved sector for a pair of operators that
changes the conserved charge, by every submode but KPM and SECTOR.

The correlator of a state of a sector,

    S(w) = sum_n <0|A|n><n|B|0> delta(w - (E_n - E_0)),

is well defined also when B takes |0> out of the sector: H conserves the
charge, so nothing but the sectors that B|0> has a part in enters, and E_0
stays the energy of |0>. The sector is needed to find |0> and for nothing
after it. So the correlator runs on a copy of the chain without the sector
that holds the same state with the same energy (import_mps on DMRG, the
vector on the full space on ED). On ED, submode="ED" averages over the whole
ground level of the sector, as it does without one. KPM keeps its own route
(kpmsector.py), whose window is that of the sector of B|0>, and SECTOR solves
its sectors itself, for EX too.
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


def _refuse_ex():
    # its lowest states would be those of every sector
    raise NotImplementedError(
        "get_dynamical_correlator(submode=\"EX\"): in a conserved sector "
        "a pair that changes the charge needs the lowest states of "
        "another sector; submode=\"SECTOR\" sums over those")


def without_sector(self, mode, submode=None, wf0=None):
    """A copy of the chain with no conserved sector whose ground state is
    the one of the sector, or on ED the state wf0 of the sector."""
    if submode == "EX":
        _refuse_ex()
    if wf0 is None: wf0 = self.get_gs(mode=mode) # free on a solved chain
    out = self.clone()
    out.set_conserved_sector()
    if mode == "DMRG":
        # a clone starts with no state: without this it would solve for the
        # global ground state
        out.set_gs(out.import_mps(wf0))
        return out
    from .edtk.edchain import State
    ed, obj = self._ed_reader(), out._ed_reader()
    u = np.asarray(ed.state_vector(wf0, "wf0=")).reshape(-1)
    v = np.zeros(obj.sector_dimension(), dtype=u.dtype)
    v[ed._sector_cols] = u
    out.set_gs(State(v, obj))
    return out


def correlator(self, mode, **kwargs):
    """The correlator at T=0 of a pair that leaves the sector"""
    if mode == "ED" and kwargs.get("submode") == "ED" \
            and kwargs.get("wf0") is None:
        from .algebra import algebra
        ed = self._ed_reader()
        if algebra.is_hermitian(ed.get_hamiltonian()) \
                and ed.level_blocks() is not None:
            kw = {k: v for k, v in kwargs.items()
                  if k not in ("submode", "wf0")}
            return _lehmann_ed(self, **kw)
    if kwargs.get("submode") == "EX" and kwargs.get("wf0") is None:
        # the sum over the nex lowest states that the pair reaches is that
        # of SECTOR, which takes them from the sector of B|0>
        kw = {k: v for k, v in kwargs.items() if k not in ("submode", "wf0")}
        if mode == "ED":
            from . import sectordc
            if self._ed_reader().state_given():
                _refuse_ex()
            # on a copy whose sectors ED solves
            return sectordc.dynamical_correlator(
                sectordc.on_mode(self, {"mode": mode}), **kw)
        return self.get_dynamical_correlator(mode=mode, submode="SECTOR",
                                             **kw)
    # a state wf0= of the sector goes to the full space with the copy
    wf0 = kwargs.pop("wf0", None) if mode == "ED" else None
    return without_sector(self, mode, kwargs.get("submode"), wf0=wf0
                          ).get_dynamical_correlator(mode=mode, **kwargs)


def _lehmann_ed(self, name, T=0., dex=1e-5, delta=2e-2,
                es=np.linspace(-1.0, 10.0, 600)):
    """The exact Lehmann sum of a pair that leaves the sector: the initial
    states are those of the sector, the ground level below dex with equal
    weights or the thermal ensemble at T>0, and the final states those of
    the full space"""
    from .cvm import check_delta
    from .edtk.dynamics import ground_level, lehmann_density
    from .edtk.eigenblocks import all_pairs
    check_delta(delta)
    ed = self._ed_reader()
    cols = ed._sector_cols
    if T > 0.:
        be = all_pairs(ed)
        e0 = np.min(be.e)
        p = np.exp(-(be.e - e0)/T)
        initial = be.states(be.e - e0, p/np.sum(p), cols=cols)
    else:
        initial, e0 = ground_level(ed.level_blocks(), dex, delta,
                                   cols=cols)
    out = self.clone()
    out.set_conserved_sector()
    full = out._ed_reader()
    A, B = (full.get_operator(x) for x in name)
    return es, lehmann_density(initial, all_pairs(full), e0, A, B, es, delta)


def thermal_ed(self, name, T, submode="ED", full=None, **kwargs):
    """The correlator at T>0 on ED of a pair that leaves the sector: the
    initial states and Z are those of the sector, the final states those of
    the full space, or those of the chain full (thermal_ensemble)"""
    from .algebra import algebra
    from .cvm import check_delta
    from .edtk import thermaldynamics
    thermaldynamics.check_submode(submode)
    if submode == "EX":
        _refuse_ex()
    if not algebra.is_hermitian(self._ed_reader().get_hamiltonian()):
        raise NotImplementedError("get_dynamical_correlator: T>0 is not "
                                  "implemented for non-Hermitian Hamiltonians")
    if "dex" in kwargs: # the levels of T=0
        raise TypeError("get_dynamical_correlator: dex= is the width of the "
                        "ground level at T=0 and has no meaning at T>0")
    if "delta" in kwargs:
        check_delta(kwargs["delta"])
    if full is not None or submode in ("KPM", "TD", "TDZ", "ROOTN"):
        # the kernels of T=0
        kwargs.pop("rtol", None)
        ens, A, B = thermal_ensemble(self, name, T, full=full)
        return thermaldynamics.correlator(ens, A, B, submode, self, **kwargs)
    kwargs.pop("rtol", None) # of the Krylov solve of CVM at T=0
    return _lehmann_ed(self, name, T=T, **kwargs)


def thermal_moments_ed(self, name, T, delta=1e-1, full=None):
    """dynamical_correlator_moments of ED at T>0 of a pair that leaves the
    sector"""
    from .algebra import algebra
    from .cvm import check_delta
    from .edtk import thermaldynamics
    check_delta(delta)
    if not algebra.is_hermitian(self._ed_reader().get_hamiltonian()):
        raise NotImplementedError("get_dynamical_correlator_moments needs a "
                                  "Hermitian Hamiltonian")
    ens, A, B = thermal_ensemble(self, name, T, full=full)
    return thermaldynamics.thermal_moments(ens, A, B, self, delta)


def thermal_ensemble(self, name, T, full=None):
    """(Ensemble, A, B) of a pair on ED at T>0: the matrices of the pair on
    the space of the chain, or on the full space when the pair leaves the
    conserved sector, whose states stay the thermal ones. full is a chain
    with no sector whose H gives the final states, for a Spinon_Chain"""
    from .edtk.thermaldynamics import Ensemble
    ed = self._ed_reader()
    if full is not None:
        full = full._ed_reader()
    elif not changes_charge(self, name):
        full = ed
    else:
        out = self.clone()
        out.set_conserved_sector()
        full = out._ed_reader()
    A, B = (full.get_operator(x) for x in name)
    return Ensemble(ed, T, full=None if full is ed else full), A, B
