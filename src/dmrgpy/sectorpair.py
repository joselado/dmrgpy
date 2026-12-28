"""Dynamical correlators in a conserved sector for a pair of operators that
changes the conserved charge, by every submode but KPM and SECTOR, and those of
CVM, CVM_explicit and CVMimag for every pair (dense_resolvent).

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
its sectors itself, for EX too. EX of a state that the caller gave, and at
T>0, takes the lowest states of every sector that the pair reaches
(lowest_states).
"""

import weakref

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


def charges_left(self, ops):
    """The charges of the conserved sector, with their values, that every
    operator of ops keeps, or None when they keep all of them (or when the
    chain has no sector)"""
    sector = getattr(self, "conserved_sector", None) or {}
    kept = {}
    for name, value in sector.items():
        qs = [chargetk.multioperator_charge(self, op, (name,)) for op in ops]
        if all(q is not None and not any(q) for q in qs):
            kept[name] = value
    return None if len(kept) == len(sector) else kept


_wide = weakref.WeakKeyDictionary()  # the copy of wide_ed, one per chain


def wide_ed(self, kept):
    """A copy of the chain in the wider sector kept, for ED, reused while the
    Hamiltonian and the sector of the chain stay. The basis states of the
    sector are those of inside(self, copy)."""
    old, sector = _wide.get(self), dict(self.conserved_sector)
    if old is None or old[0] is not self.hamiltonian or old[1] != (sector, kept):
        out = self.clone()
        out.set_conserved_sector(**kept)
        old = _wide[self] = (self.hamiltonian, (sector, dict(kept)), out)
    return old[2]


def inside(self, wide):
    """The basis states of the ED space of wide that lie in the sector of the
    chain, as a mask"""
    cols, sub = wide.get_ED_obj()._sector_cols, self.get_ED_obj()._sector_cols
    if cols is None:
        cols = np.arange(wide.get_ED_obj().get_hamiltonian().shape[0])
    return np.isin(cols, sub)


def hermitian_beyond(self, H=None):
    """Whether H (default the Hamiltonian) is Hermitian also outside of the
    conserved sector of the chain, where a pair can lead: a two-body loss is
    zero in a sector with one particle and acts once a second one is added"""
    if H is None: H = self.hamiltonian
    if not self.is_hermitian(H): return False
    if not getattr(self, "conserved_sector", None): return True
    from .multioperator import MultiOperator
    if isinstance(H, MultiOperator) and H.is_hermitian(): return True # proven
    out = self.clone()
    out.set_conserved_sector()
    return out.is_hermitian(out.hamiltonian if H is self.hamiltonian else H)


# the submodes of the direct sweeps of cvmexplicit.py
RESOLVENT = ("CVM", "CVM_explicit", "CVMimag")


def dense_resolvent(self, mode, submode, name):
    """Whether a pair of a chain in a sector takes the direct sweeps of the
    resolvent, which run on dense sites only, on the copy without the sector.
    The solve in the sector is the conjugate gradient of CVM or BiCGSTAB,
    which are less accurate at a truncated bond."""
    from .multioperator import MultiOperator
    if mode != "DMRG" or submode not in RESOLVENT or name is None \
            or not getattr(self, "conserved_sector", None) \
            or self.itensor_version not in ("python", 3) \
            or not all(isinstance(x, MultiOperator) for x in name):
        return False
    from .cvm import resolve_cvm_solver
    if submode == "CVM" and resolve_cvm_solver(self) != "direct":
        return False # a solver asked for by name
    return self.is_hermitian(self.hamiltonian)


def require_conserved(self, ops, what):
    """Raise unless every operator of ops keeps the charges the sector of the
    chain fixes"""
    names = tuple(sorted(getattr(self, "conserved_sector", None) or {}))
    for x in ops if names else ():
        if chargetk.multioperator_charge(self, x, names) != (0,)*len(names):
            raise ValueError("%s has to conserve the sector %s"
                             % (what, self.conserved_sector))


def _to_full(full, w):
    """The state w of a sector as a state of the chain full with none"""
    from .edtk.edchain import State
    if not isinstance(w, State):
        return full.import_mps(w)
    obj = full._ed_reader()
    v = np.zeros(obj.sector_dimension(), dtype=complex)
    v[w.MBO._sector_cols] = np.asarray(w.v).reshape(-1)
    return State(v, obj)


def lowest_states(self, mode, name, T=0., wf0=None, nex=20, delta=2e-2,
                  es=np.linspace(-1.0, 10.0, 1000), weight_tol=0.9, **kwargs):
    """submode="EX" of a pair that leaves the sector: the initial state is
    wf0, or the current state of the chain, or at T>0 the nex lowest states
    of the sector with their Boltzmann weights, and the final states are the
    nex lowest ones of every sector the pair reaches. It warns when these
    hold less than weight_tol of the weight of B|0>."""
    from . import sectordc
    from .cvm import check_delta
    check_delta(delta)
    es = np.asarray(es, dtype=float)
    if not hermitian_beyond(self):
        raise NotImplementedError(
            "get_dynamical_correlator(submode=\"EX\"): a pair that changes "
            "the conserved charge needs a Hermitian Hamiltonian")
    names = tuple(sorted(self.conserved_sector))
    pairs = chargetk.homogeneous_pairs(self, *name, names, "submode=\"EX\"")
    full = self.clone()
    full.set_conserved_sector()

    def lowest(sector):
        c = self.clone()
        c.set_conserved_sector(**sector)
        n = min(int(nex), chargetk.sector_dimension(self, sector))
        e, ws = c.get_excited_states(mode=mode, n=n, **kwargs) if n else ((), ())
        return np.real(e), [_to_full(full, w) for w in ws]
    if T > 0.:
        e, initial = lowest(self.conserved_sector)
        p = np.exp(-(e - min(e))/T)
        p = p/np.sum(p)
        from .dcex import THERMAL_WEIGHT_TOL
        if p[-1] > THERMAL_WEIGHT_TOL and len(e) < chargetk.sector_dimension(
                self, self.conserved_sector):
            import warnings
            warnings.warn("submode='EX' at T=%g: the highest of the %d states "
                "has a Boltzmann weight of %.1e, so the states left out "
                "count; raise nex" % (T, len(e), p[-1]), RuntimeWarning,
                stacklevel=5)
    else:
        w = _to_full(full, self.get_gs(mode=mode) if wf0 is None else
                     _ed_state(self, wf0) if mode == "ED" else
                     self.import_mps(wf0))
        e, initial, p = [None], [w], [1.]
    total, poles, weights, found = 0., [], [], 0.
    norms = [np.real(w.dot(w)) for w in initial]
    e = [np.real(w.aMb(self.hamiltonian, w))/x if T == 0. else y
         for w, x, y in zip(initial, norms, e)]
    for A, B, dq in pairs:
        ef, final = lowest(chargetk.shifted(self, self.conserved_sector,
                                            names, dq))
        for pn, en, w, x in zip(p, e, initial, norms):
            total += pn*np.real(w.aMb(B.get_dagger()*B, w))/x
            for em, f in zip(ef, final):
                b = f.aMb(B, w)
                found += pn*abs(b)**2/x
                weights.append(pn*w.aMb(A, f)*b/x)
                poles.append(em - en)
    if total > 0.:
        sectordc._warn_truncation("get_dynamical_correlator(submode=\"EX\")",
                                  {"B|0>": found/total}, nex, weight_tol)
    return es, sectordc._lorentzian_sum(es, poles, weights, delta)


def _ed_state(self, wf0):
    """The state wf0= of the sector on the ED object of the chain"""
    from .edtk.edchain import State
    ed = self._ed_reader()
    return State(np.asarray(ed.state_vector(wf0, "wf0=")).reshape(-1), ed)


def without_sector(self, mode, wf0=None):
    """A copy of the chain with no conserved sector whose ground state is
    the one of the sector, or on ED the state wf0 of the sector."""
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
        if hermitian_beyond(self) \
                and self._ed_reader().level_blocks() is not None:
            kw = {k: v for k, v in kwargs.items()
                  if k not in ("submode", "wf0")}
            return _lehmann_ed(self, **kw)
    if kwargs.get("submode") == "EX":
        from .groundstate import state_supplied
        if kwargs.get("wf0") is not None or (
                self._ed_reader().state_given() if mode == "ED"
                else state_supplied(self)):
            kw = {k: v for k, v in kwargs.items() if k != "submode"}
            return lowest_states(self, mode, **kw)
        # the sum over the nex lowest states that the pair reaches is that
        # of SECTOR, which takes them from the sector of B|0>
        kw = {k: v for k, v in kwargs.items() if k not in ("submode", "wf0")}
        if not hermitian_beyond(self):
            return _nh_ex(self, mode, **kw)
        if mode == "ED":
            from . import sectordc
            # on a copy whose sectors ED solves
            return sectordc.dynamical_correlator(
                sectordc.on_mode(self, {"mode": mode}), **kw)
        return self.get_dynamical_correlator(mode=mode, submode="SECTOR",
                                             **kw)
    # a state wf0= of the sector goes to the full space with the copy
    wf0 = kwargs.pop("wf0", None) if mode == "ED" else None
    return without_sector(self, mode, wf0=wf0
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
        dim = to.get_hamiltonian().shape[0]
        if dim > algebra.maxsize:
            raise ValueError("submode='EX' of a non-Hermitian H on ED takes "
                             "sectors of at most %d states, got %d; use "
                             "submode='CVM'" % (algebra.maxsize, dim))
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


def thermal_ed(self, name, T, submode="ED", full=None, **kwargs):
    """The correlator at T>0 on ED of a pair that leaves the sector: the
    initial states and Z are those of the sector, the final states those of
    the full space, or those of the chain full (thermal_ensemble)"""
    from .cvm import check_delta
    from .edtk import thermaldynamics
    thermaldynamics.check_submode(submode)
    if not hermitian_beyond(self if full is None else full):
        from .edtk import nhthermal
        if full is None:
            full = self.clone()
            full.set_conserved_sector()
        return nhthermal.correlator(self._ed_reader(), name, T,
                                    submode=submode, full=full._ed_reader(),
                                    **kwargs)
    if "dex" in kwargs: # the levels of T=0
        raise TypeError("get_dynamical_correlator: dex= is the width of the "
                        "ground level at T=0 and has no meaning at T>0")
    if "delta" in kwargs:
        check_delta(kwargs["delta"])
    if submode == "EX" and full is None:
        return lowest_states(self, "ED", name, T=T, **kwargs)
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
    from .cvm import check_delta
    from .edtk import thermaldynamics
    check_delta(delta)
    if not hermitian_beyond(self if full is None else full):
        raise NotImplementedError(
            "get_dynamical_correlator_moments needs a Hermitian Hamiltonian: "
            "the moments of the non-Hermitian KPM are different at every "
            "frequency")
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
