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
# two eigenvalues of H and H^dagger are one level within this part of the
# spread of the levels
LEVEL_MATCH = 1e-3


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
        if not self.is_hermitian(self.hamiltonian):
            return _nh_ex(self, mode, **kw)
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


def _nh_ex(self, mode, name, delta=2e-2, nex=20,
           es=np.linspace(-1.0, 10.0, 1000)):
    """submode="EX" for a non-Hermitian H and a pair that leaves the sector:
    <GS|A (z-H)^-1 B|GS>, as dcex._non_hermitian has it, over the nex levels
    of smallest real part of each sector that B|GS> reaches, with their right
    and left eigenvectors"""
    from .dcex import dcex
    from .kpmsector import _target
    residues = _nh_residues_ed if mode == "ED" else _nh_residues_dmrg
    names = tuple(sorted(self.conserved_sector))
    out = np.zeros(len(es), dtype=np.complex128)
    pairs = chargetk.homogeneous_pairs(self, name[0], name[1], names,
                                       "submode=\"EX\"")
    sums = []
    for A, B, dq in pairs:
        target = _target(self, names, dq)
        dim = chargetk.sector_dimension(self, target)
        if mode != "ED" and 0 < dim <= int(nex) + 2:
            # every level: the resolvent itself, and the search for excited
            # states wants a larger space than its number of states
            out += without_sector(self, mode).get_dynamical_correlator(
                name=(A, B), submode="CVM_explicit", es=es, delta=delta)[1]
        elif dim:
            sums.append((A, B, target, min(int(nex), dim)))
    for x, c1, c2 in residues(self, sums):
        out += 0.5j/np.pi*(dcex(x, c1, c2, es=es, delta=delta)[1]
                           - dcex(x, c1, c2, es=es, delta=-delta)[1])
    return es, out


def _nh_residues_ed(self, pairs):
    """(E_n - E_0, <GS|A|R_n>, <L_n|B|GS>) of each (A, B, sector, number of
    levels) on ED"""
    from .algebra import algebra
    from .kpmsector import _ed_block, _ed_target
    obj = self._ed_reader()
    v = np.asarray(obj.get_gs_array(), dtype=np.complex128).reshape(-1)
    v = v/np.linalg.norm(v)
    e0 = np.vdot(v, obj.get_hamiltonian() @ v)
    for A, B, target, n in pairs:
        to = _ed_target(self, target)
        e, R = np.linalg.eig(np.asarray(algebra.todense(
            to.get_hamiltonian())))
        kept = algebra.eigen_order(e)[:n]
        bra = _ed_block(obj, to, A.get_dagger()) @ v # its conjugate is <GS|A
        yield (e[kept] - e0, np.conjugate(bra) @ R[:, kept],
               np.linalg.solve(R, _ed_block(obj, to, B) @ v)[kept])


def _nh_residues_dmrg(self, pairs):
    """_nh_residues_ed on an MPS backend. The left states are those of
    H^dagger in the same sector, and the matrix of <L_m|R_n> joins the two
    sets. A level found by one of the two searches only is left out."""
    import warnings
    dense = without_sector(self, "DMRG")
    gs = dense.get_gs()
    gs = gs*(1.0/np.sqrt(gs.dot(gs).real))
    H = self.hamiltonian
    e0 = gs.dot(H*gs)
    for A, B, target, n in pairs:
        sets = []
        for h in (H, H.get_dagger()):
            c = self.clone()
            c.set_conserved_sector(**target)
            c.set_hamiltonian(h)
            e, wfs = c.get_excited_states(n=n)
            sets.append((np.asarray(e), [dense.import_mps(w) for w in wfs]))
        (e, right), (el, left) = sets
        near = np.abs(np.conj(el)[:, None] - e[None, :])
        tol = LEVEL_MATCH*max(np.max(np.abs(e - np.mean(e))), abs(e0 - e[0]),
                              1e-12)
        r = np.flatnonzero(np.min(near, axis=0) < tol)
        l = np.flatnonzero(np.min(near, axis=1) < tol)
        if len(r) < len(e):
            warnings.warn("submode='EX': %d of %d levels of the sector %s have "
                          "no left state in the search under H^dagger and are "
                          "left out; raise nex or maxm (now %d)"
                          % (len(e) - len(r), len(e), target, self.maxm),
                          RuntimeWarning, stacklevel=5)
        if not len(r):
            continue
        Ags, Bgs = dense.applyoperator(A.get_dagger(), gs), \
            dense.applyoperator(B, gs)
        M = np.array([[left[i].dot(right[k]) for k in r] for i in l])
        c2 = np.array([left[i].dot(Bgs) for i in l])
        yield (e[r] - e0, np.array([Ags.dot(right[k]) for k in r]),
               np.linalg.lstsq(M, c2, rcond=1e-10)[0])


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


def thermal_ed(self, name, T, submode="ED", **kwargs):
    """The correlator at T>0 on ED of a pair that leaves the sector: the
    initial states and Z are those of the sector, the final states those of
    the full space"""
    from .algebra import algebra
    from .cvm import check_delta
    from .edtk import thermaldynamics
    thermaldynamics.check_submode(submode)
    if submode == "EX":
        _refuse_ex()
    if not algebra.is_hermitian(self._ed_reader().get_hamiltonian()):
        from .edtk import nhthermal
        out = self.clone()
        out.set_conserved_sector()
        return nhthermal.correlator(self._ed_reader(), name, T,
                                    submode=submode, full=out._ed_reader(),
                                    **kwargs)
    if "dex" in kwargs: # the levels of T=0
        raise TypeError("get_dynamical_correlator: dex= is the width of the "
                        "ground level at T=0 and has no meaning at T>0")
    if "delta" in kwargs:
        check_delta(kwargs["delta"])
    if submode in ("KPM", "TD", "ROOTN"): # the kernels of T=0
        ens, A, B = thermal_ensemble(self, name, T)
        return thermaldynamics.correlator(ens, A, B, submode, self, **kwargs)
    kwargs.pop("rtol", None) # of the Krylov solve of CVM at T=0
    return _lehmann_ed(self, name, T=T, **kwargs)


def thermal_moments_ed(self, name, T, delta=1e-1):
    """dynamical_correlator_moments of ED at T>0 of a pair that leaves the
    sector"""
    from .algebra import algebra
    from .cvm import check_delta
    from .edtk import thermaldynamics
    check_delta(delta)
    if not algebra.is_hermitian(self._ed_reader().get_hamiltonian()):
        raise NotImplementedError(
            "get_dynamical_correlator_moments needs a Hermitian Hamiltonian: "
            "the moments of the non-Hermitian KPM are different at every "
            "frequency")
    ens, A, B = thermal_ensemble(self, name, T)
    return thermaldynamics.thermal_moments(ens, A, B, self, delta)


def thermal_ensemble(self, name, T):
    """(Ensemble, A, B) of a pair on ED at T>0: the matrices of the pair on
    the space of the chain, or on the full space when the pair leaves the
    conserved sector, whose states stay the thermal ones"""
    from .edtk.thermaldynamics import Ensemble
    ed = full = self._ed_reader()
    if changes_charge(self, name):
        out = self.clone()
        out.set_conserved_sector()
        full = out._ed_reader()
    A, B = (full.get_operator(x) for x in name)
    return Ensemble(ed, T, full=None if full is ed else full), A, B
