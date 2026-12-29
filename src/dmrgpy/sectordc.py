"""Sector-resolved dynamical correlators: `submode="SECTOR"`.

The Lehmann representation of a zero-temperature dynamical correlator,

    C_AB(w) = sum_n <0|A|n> <n|B|0> * L_delta(w - (E_n - E_0)),

summed not over excited states of the whole Hilbert space (which is what
`submode="EX"`/dcex.py does) but over the lowest eigenstates of the *one
quantum-number sector that B|0> actually lands in*.

That sector is not a choice: `B` shifts every conserved charge by a fixed
amount, so `<n|B|0>` vanishes identically unless `|n>` carries the ground
state's charges plus `charge(B)`. For an electron spectral function on a
chain with N particles, `B = Cdag_i` means the intermediate states are the
N+1 eigenstates and nothing else; the hole part lives entirely in N-1. For
a spin chain with an Sz=0 ground state, `S+` reaches Sz=+1, `S-` reaches
Sz=-1 (Sz=+/-2 in the 2*Sz units the sector API uses throughout), and `Sz`
stays put.

Why bother, next to KPM/CVM/TD:

  * Every intermediate state is a separately converged DMRG eigenstate of
    a *smaller* Hilbert space. Symmetry, not an overlap penalty, is what
    keeps them out of the ground state and out of each other's charge
    channels -- they live in a different sector, so the search cannot
    collapse back into |0>. Within the target sector they are still found
    by the same overlap-penalty method `submode="EX"` uses, only in a much
    smaller space, and the usual fluctuation warning still applies to
    them. There is no broadening/resolution tradeoff, no
    expansion order, no time window and no Fourier artifact -- the poles
    come out at their converged energies with their exact weights, and
    `return_poles=True` hands them back as poles rather than as a curve.
  * The answer is resolved by quantum-number channel, which no other
    submode here is.

What it costs: only the lowest `nex` states of the sector are found, so
only the low-energy end of the response is described. That truncation is
the method's single approximation and it is measured rather than assumed
-- see the `captured` diagnostic below, which reports what fraction of the
spectral weight of B|0> the returned poles account for. When B keeps the
charges the elastic line |<0|B|0>|^2 is left out of that fraction, since
the ground state is always among the states found: for a density it is most
of <B^dag B>, and counted in it hides a missing spectrum. This is the right
tool for a few sharp low-lying excitations and the wrong one for a broad
continuum; that is exactly the opposite tradeoff to KPM.

How it is possible at all: `promote_mps` rebases a wavefunction onto the
chain's *original* dense site indices, which `set_conserved_sector` never
rebuilds (it replaces `sites_`, not `dense_sites_`). So states solved in
different sectors of one live session can be promoted onto common indices
and contracted against each other -- which is what a cross-sector matrix
element like <n^{N+1}|Cdag_i|0^N> is. That is regression-tested
independently of this module, in
tests/test_sector_promotion.py::test_states_promoted_from_different_sectors_are_comparable.

Global phases need no fixing. Each converged |n> carries an arbitrary,
genuinely run-dependent phase (v3 starts from a random in-sector state),
but it cancels exactly in the product <0|A|n><n|B|0> -- the bra
contributes exp(-i theta_n), the ket exp(+i theta_n) -- as long as both
factors are taken from the same promoted handle, which they are. Only
inside a degenerate multiplet are the *individual* pole weights
basis-dependent; the multiplet sum is not.

itensor_version=3, "python" and "julia_live" have the quantum numbers. On ED
(mode="ED", or a chain too short for v3) the two spectral functions run the
same sum on the eigenstates that ED finds in each sector, all of them where
the sector can be diagonalized whole. submode="SECTOR" itself stays a DMRG
submode: mode="ED", submode="ED" is that sum over every state.
"""

import itertools
import warnings

import numpy as np

from . import operatornames
from .multioperatortk import charge as chargetk
from .multioperatortk.staticoperator import symbolic

# How many reference-sector entries (a clone, its reference state and the
# target sectors solved against it) to keep alive at once; beyond that the
# oldest entry goes, since each pins a clone chain.
_STATE_CACHE_SIZE = 4
# How many target sectors to keep per reference entry: the four of a
# spin-resolved spectral function (both spins, particle and hole) and the
# three of the spin structure factor fit.
_TARGET_CACHE_SIZE = 8

# The elastic line of an operator that keeps the charges: the states of the
# ground level, by energy (_elastic_tolerance), and the one that is mostly
# the reference state itself. ELASTIC_TOL and ELASTIC_FLOOR are in units of
# the energy scale of H, ELASTIC_WINDOW in units of the highest pole found.
# The floor is groundstate.GS_SWEEP_TOL: no solve resolves less.
ELASTIC_TOL = 1e-8
ELASTIC_WINDOW = 1e-3
ELASTIC_FLOOR = 1e-9
# The mean energy above E_0, in units of the energy scale of H, below which
# the weight that no pole holds is counted in the ground level. It is linear
# in the error of the ground state, so it is looser than ELASTIC_TOL.
ELASTIC_MEAN = 1e-6
# An inelastic weight below this part of <B^dag B> is the error of the solves
# (B a conserved quantity, a field on a product state): nothing is missing.
INELASTIC_FLOOR = 1e-8
# How far above the ground state of the reference sector, in units of the
# energy scale of H, the state of the chain may end before SECTOR says that
# it measures another state.
HELD_TOL = 1e-5


def _resolve_operators(self, name, i, j):
    """(A,B) as MultiOperators. Normally already normalized by
    Many_Body_Chain.get_dynamical_correlator, but normalized again here so
    the module also works when called directly (dcex.py does the same)."""
    if name is None:
        raise ValueError(
            "get_dynamical_correlator(submode=\"SECTOR\"): name (the two-"
            "operator tuple, e.g. name=(fc.C[0],fc.Cdag[0])) must be given")
    name = operatornames.str2MO(self, name, i=i, j=j,
            require_symbolic_for="submode='SECTOR'")
    return name[0], name[1]


def _on_ed(self):
    """Whether the states of this chain are those of ED"""
    from .mode import resolve_mode
    return resolve_mode(self, mode="DMRG") == "ED"


def on_mode(self, kwargs):
    """The chain that a spectral function sums on, with the mode= taken out
    of kwargs: a copy pinned to ED for mode="ED" on a chain that is not"""
    from . import groundstate
    mode = kwargs.pop("mode", "DMRG")
    if self.get_mode(mode=mode) != "ED" or _on_ed(self):
        return self
    if groundstate.state_supplied(self):
        raise NotImplementedError(
            "the spectral function on mode=\"ED\" is that of the ground state "
            "of ED, and this chain holds a state set by hand; set mode=\"ED\" "
            "on the chain before it")
    out = self.clone()
    out.mode = "ED"
    return out


def correlator_on(self, mode, **kwargs):
    """dynamical_correlator on the solver mode"""
    return dynamical_correlator(on_mode(self, {"mode": mode}), **kwargs)


def _check_backend(self):
    """Refuse, rather than silently compute something else, on every
    backend/Hamiltonian this method does not apply to.

    This has to be explicit here. mode.py's own sector guard keys on
    `self.conserved_sector`, and the sector this method uses lives on an
    internal clone -- the caller's chain typically has none set, so that
    guard never fires for a submode="SECTOR" call.
    """
    ed = _on_ed(self)
    if not ed and self.itensor_version not in (3, "python", "julia_live"):
        raise NotImplementedError(
            "get_dynamical_correlator(submode=\"SECTOR\") needs conserved-"
            "sector support, which exists for itensor_version=3, \"python\" "
            "and \"julia_live\" only (this chain uses %s). Switch "
            "with setup_cpp(version=3) or setup_python(), or use "
            "submode=\"KPM\"/\"TD\"/\"CVM\", which work on every backend."
            % repr(self.itensor_version))
    from .sectorpair import hermitian_beyond
    if not hermitian_beyond(self):
        raise NotImplementedError(
            "get_dynamical_correlator(submode=\"SECTOR\") assumes a "
            "Hermitian Hamiltonian: it sums a Lehmann representation over "
            "orthogonal eigenstates of one sector, which a non-Hermitian "
            "Hamiltonian does not provide. Use submode=\"KPM\"/\"CVM\", "
            "which have non-Hermitian implementations.")


def _quantum_numbers(self, sector, conserve, state_charges=False):
    """Which quantities to conserve, and the reference sector's targets.

    Three ways the reference sector gets fixed, in order of directness:
    the caller passes it, the chain already has one set (the natural
    workflow -- solve at fixed filling, then ask for the spectral
    function there), or it is measured on the state of the chain, the one
    every other submode reads, and rounded. The measurement is a fallback
    rather than the default path because a genuinely charge-superposed
    state has no sector interpretation at all, and rounding one would
    invent an answer; that case warns loudly instead.
    """
    offered = chargetk.offered_qn_names(self) + chargetk.names_by_name(self)
    if not offered:
        raise ValueError(
            "get_dynamical_correlator(submode=\"SECTOR\"): no site of this "
            "chain carries a conserved quantum number, so there are no "
            "sectors to resolve. Use another submode.")
    if sector is not None:
        sector = {str(k): int(v) for k, v in dict(sector).items()}
    from . import groundstate
    # after promote_to_dense() the chain keeps the state of the sector it
    # left, and that sector is the reference as long as it holds the state
    chain_sector = dict(self.conserved_sector
                        or groundstate.promoted_sector(self) or {})

    if conserve is not None:
        names = tuple(conserve)
    elif sector:
        names = tuple(sector.keys())
    elif chain_sector:
        names = tuple(chain_sector.keys())
    else:
        names = chargetk.independent_names(self, chargetk.conserved_qn_names(
            self, self.hamiltonian, offered))
        if not names:
            raise ValueError(
                "get_dynamical_correlator(submode=\"SECTOR\"): this "
                "Hamiltonian conserves none of the quantum numbers its "
                "sites offer (%s), so no sector is well defined. Pass "
                "conserve=/sector= explicitly if a quantity is conserved "
                "in a way this check cannot see."
                % ", ".join(offered))
    for name in names:
        if name not in offered:
            raise ValueError(
                "get_dynamical_correlator(submode=\"SECTOR\"): no site of "
                "this chain carries the quantum number %s (this chain "
                "offers %s)" % (repr(name), ", ".join(offered) or "none"))

    targets = {}
    for name in names:
        if sector and name in sector:
            targets[name] = sector[name]
        elif name in chain_sector:
            targets[name] = chain_sector[name]
    if state_charges: # a state the caller set: its own charges
        own = _supplied_charges(self, names, targets)
        for name in names:
            if name not in targets and name in own: targets[name] = own[name]
    missing = tuple(n for n in names if n not in targets)
    if missing:
        measured = dict(zip(missing, _reference_charges(self, missing)))
        targets.update({n: q[0] for n, q in measured.items()})
        targets = _held_sector(self, targets, measured)
        for name, (target, off, text, _) in measured.items():
            if off > INDEFINITE or targets[name] != target:
                _warn_superposition(name, targets[name], text)
    return tuple(names), targets


class _SectorCache(dict):
    """The cache of the sector states of a chain (_sector_states), with the
    measured charges of its ground state beside the entries, so that both
    are dropped together and only the entries, which hold a clone each,
    count for _STATE_CACHE_SIZE."""

    def __init__(self):
        super().__init__()
        self.charges = {}


def _sector_cache(self):
    """The chain's _SectorCache, a new one when it has been dropped"""
    cache = getattr(self, "_sector_states_cache", None)
    if not isinstance(cache, _SectorCache):
        cache = _SectorCache()
        self._sector_states_cache = cache
    return cache


def _reference_charges(self, names):
    """The charge of each quantity of `names` in the state of the chain
    (_measure_charge), solved for when there is none, and read once per
    state for all the operators, sites and channels of a sweep.

    It is the state of the chain and not a new solve on a clone: a chain that
    left a sector and was swept again, or changed its backend, can still hold
    the state of that sector, and a new solve finds the global ground state,
    in another one. On a degenerate level two solves differ too."""
    state = self.get_gs()  # as every other submode reads it
    charges = _sector_cache(self).charges
    held = charges.get(names)
    if held is None or held[0] is not state:  # ED gives a new object
        held = (state, tuple(_measure_charge(self, n) for n in names))
        charges[names] = held
    return held[1]


def _measure_charge(self, name):
    """(target, off, text, mean) of one quantity in the state of the chain: the
    integer nearest to <Q>, how far <Q> is from it, what was measured, and <Q>.
    For a charge modulo n the target is the charge of largest weight and off
    the weight of the others: the mean of 0 and 2 is 1, a charge that such a
    state does not have."""
    modular = self.get_modular_charge_operators()
    if name in modular:
        w = chargetk.modular_weights(self, self.get_gs(), name)
        target = int(np.argmax(w))
        return target, 1.0 - w[target], "a weight of %.6g in %s=%d" % (
            w[target], name, target), target
    op = chargetk.charge_operator(self, name)
    if op is None:
        raise ValueError(
            "get_dynamical_correlator(submode=\"SECTOR\"): cannot work out "
            "which %s sector to start from -- this chain exposes no total-"
            "%s operator to measure it with. Say which sector explicitly, "
            "with set_conserved_sector(%s=...) on the chain or sector={%s: "
            "...} on this call." % (name, name, name, repr(name)))
    q = complex(self.vev(op)).real
    target = int(np.round(q))
    return target, abs(q - target), "<%s> = %.6g" % (name, q), q


INDEFINITE = 1e-3  # `off` of _measure_charge above which there is no charge


def _held_sector(self, targets, measured):
    """`targets`, or when no state of the chain has these charges, the nearest
    sector that has one. A combination of the two members of a doublet has
    <Sz> between -1 and 1, and the integer 0 is no Sz of an odd number of
    spins 1/2. Only the charges that the state leaves indefinite move, and Sz
    when all look definite, since equal weights of 1 and -1 have the mean 0."""
    if chargetk.sector_dimension(self, targets):
        return targets
    additive = [n for n in measured
                if n not in self.get_modular_charge_operators()]
    free = ([n for n in additive if measured[n][1] > INDEFINITE]
            or [n for n in additive if n == "Sz"])
    near = [[targets[n] + d for d in (0, -1, 1, -2, 2)] for n in free]
    for qs in sorted(itertools.product(*near), key=lambda qs: sum(
            (q - measured[n][3])**2 for q, n in zip(qs, free))):
        moved = dict(targets, **dict(zip(free, qs)))
        if chargetk.sector_dimension(self, moved):
            return moved
    return targets


def _warn_superposition(name, target, text):
    """The warning on a reference sector from a state with no definite charge"""
    warnings.warn(
        "get_dynamical_correlator(submode=\"SECTOR\"): the "
        "ground state of the chain has %s, not a definite "
        "charge -- it is a superposition of sectors, and a "
        "sector-resolved correlator of it is not well defined. "
        "Proceeding from the nearest sector, %s=%d; pass sector= "
        "explicitly if that is not what you meant." % (text, name, target))


class EmptyTargetSector(ValueError):
    """The sector B|gs> would land in holds no state, so B|gs> = 0 and the
    channel is identically zero. `info` is the info dict of a channel with
    no poles. A single channel raises it; a sum over channels adds zero."""

    def __init__(self, message, info=None):
        super().__init__(message)
        self.info = info


NEX = 20  # the states of a sector that the spectral functions sum over


def _cap_nex(self, nex, target, quiet=False):
    """`nex` clipped to the number of states the target sector actually
    holds. Without this the default (20) overshoots small sectors -- the
    N+/-1 sectors of a short chain, an Sz=+2 sector of a six-site spin
    chain -- and the overlap-penalty search then spends most of the
    runtime hunting states that do not exist, warns about every one of
    them, and has its junk quietly discarded downstream. Slow, alarming,
    and it still returns a plausible-looking spectrum. None is NEX, and
    on ED every state of a sector that is diagonalized whole."""
    dim = chargetk.sector_dimension(self, target)
    if nex is None:
        from .algebra import algebra
        nex = NEX
        if dim is not None and dim <= algebra.maxsize and _on_ed(self):
            nex = max(dim, 1)
    if dim is not None and dim <= 0:
        raise EmptyTargetSector(
            "get_dynamical_correlator(submode=\"SECTOR\"): the target "
            "sector %s is empty -- no state of this chain carries those "
            "quantum numbers, so the correlator is identically zero."
            % _sector_str(target))
    if dim is not None and nex > dim:
        if not quiet:
            warnings.warn(
                "get_dynamical_correlator(submode=\"SECTOR\"): nex=%d was "
                "reduced to %d, the dimension of the target sector %s -- "
                "that is every state it holds, so the Lehmann sum is "
                "complete rather than truncated."
                % (nex, dim, _sector_str(target)))
        nex = dim
    return max(int(nex), 1)


def _sector_str(sector):
    return ", ".join("%s=%d" % kv for kv in sorted(sector.items())) or "(none)"


def _sector_str_any(sector):
    """Same, for the one-or-many target sectors a decomposed correlator
    has (sector_lehmann turns target_sector into a list of them)."""
    if isinstance(sector, list):
        return " and ".join(_sector_str(s) for s in sector)
    return _sector_str(sector)



def _sector_states(self, clone, reference, target, nex, **kwargs):
    """The promoted ground state of `reference` and the `nex` lowest
    promoted states of `target`, all living on one session's dense site
    indices, cached on the chain.

    The cache is what makes a site sweep affordable. Nothing in the
    expensive half of this calculation depends on *which* operators are
    being correlated: one set of sector solves serves the entire matrix of
    (i,j) pairs, and a spectral function over every site of a chain would
    otherwise redo the same two DMRG solves once per site. It has two
    levels: the reference entry, keyed on the reference sector, the
    Hamiltonian's identity, the DMRG accuracy settings and the backend
    (`_reference_key`), and inside it the target solves, keyed on the
    target sector, nex and the solver keywords. All of it is dropped by
    restart()/set_hamiltonian(), same as dcex.py's excited-state cache.

    The cached clone is kept alive with the states, deliberately: an MPS
    handle only means anything inside the session that minted it (Index
    identity is per session), so caching wavefunctions without their chain
    would cache something unusable.
    """
    # One entry per reference sector, holding the clone, the ONE reference
    # state and every target sector solved against it. The particle and
    # hole halves of a spectral function (and the three channels of the
    # spin structure factor) must read the same reference state: when the
    # reference is degenerate (odd N with only Nf fixed, a Kramers
    # doublet), two separate solves land on different members, and
    # <c c^dag> + <c^dag c> was 0.67 to 1.16 instead of 1 (2026-12-13 hole
    # hunt). A dict, not a single slot: a spectral function alternates
    # between two target sectors as it sweeps sites, and a one-entry cache
    # would be evicted by every single call.
    cache = _sector_cache(self)
    rkey = _reference_key(self, reference)
    entry = cache.get(rkey)
    if entry is None:
        # -- the reference sector: ground state, promoted to dense indices
        clone.set_conserved_sector(**reference)
        e0 = float(np.real(clone.gs_energy()))
        wf0 = clone.promote_mps(clone.get_gs())
        # out of sector mode: a charge-changing operator can only be built
        # there (sector_terms rejects one inside a sector), and the
        # promoted handle still matches the session's dense sites
        clone.set_conserved_sector()
        entry = {"clone": clone, "wf0": wf0, "e0": e0, "targets": {},
                 "ground_energies": {}}
        if len(cache) >= _STATE_CACHE_SIZE:  # bounded: each entry pins a
            cache.pop(next(iter(cache)))     # whole clone chain
        cache[rkey] = entry
    clone = entry["clone"]
    tkey = (tuple(sorted(target.items())), int(nex),
            tuple(sorted(kwargs.items(), key=lambda kv: kv[0])))
    targets = entry["targets"]
    if tkey not in targets:
        # -- the target sector: the nex lowest states, promoted likewise,
        # on the clone that holds the reference state
        clone.set_conserved_sector(**target)
        try: # the cached clone must leave the sector even when the solve
            # raises, or the next call reads a charge-changing operator on
            # a clone still in a sector
            energies, wfs = clone.get_excited_states(n=nex, purify=False,
                                                     **kwargs)
            wfs = [clone.promote_mps(w) for w in wfs]
        finally:
            clone.set_conserved_sector()
        if len(targets) >= _TARGET_CACHE_SIZE:
            targets.pop(next(iter(targets)))
        targets[tkey] = (wfs, [float(np.real(e)) for e in energies])
    wfs, energies = targets[tkey]
    return clone, entry["wf0"], wfs, energies, entry["e0"]


def _reference_key(self, reference):
    """The cache key of a reference sector: everything that changes its
    ground state (the sector, the Hamiltonian's identity, the solver
    settings and the backend)."""
    from .groundstate import solver_key
    return (tuple(sorted(reference.items())), id(self.hamiltonian),
            self.itensor_version, solver_key(self),
            getattr(self, "excited_gram_schmidt", False))


def _charge_ground_energy(self, reference, sector):
    """The ground-state energy of `sector`, minimized over every charge
    the sector leaves free, solved on the clone of the cached reference
    entry when there is one and cached there."""
    cache = getattr(self, "_sector_states_cache", None)
    entry = (cache.get(_reference_key(self, reference))
             if isinstance(cache, dict) else None)
    key = tuple(sorted(sector.items()))
    if entry is not None and key in entry["ground_energies"]:
        return entry["ground_energies"][key]
    clone = entry["clone"] if entry is not None else self.clone()
    clone.set_conserved_sector(**sector)
    try:
        e = float(np.real(clone.gs_energy()))
    finally:
        clone.set_conserved_sector()
    if entry is not None:
        entry["ground_energies"][key] = e
    return e


def _supplied_state_energy(self):
    """<x|H|x> of a state the caller set on the chain (set_gs(),
    set_initial_wf()) or of the eigenvector of gs_energy_generalized(),
    None when the chain's state is a solve of its H.

    SECTOR measures the reference sector's ground state, solved on a clone,
    and never the chain's state, so after set_gs() of anything else it
    returned that ground state's spectrum without a word, 1.0485 off the set
    state's on a 1.0616 peak (2026-09-24c audit, finding 8). A set state is
    therefore taken on the chain first (get_gs(), unswept), its charges
    read from it, and _poles_for_pair accepts it only if it is that ground
    state, by energy."""
    from . import groundstate
    if _on_ed(self):
        if not (self.has_ED_obj
                and getattr(self.ED_obj, "_injected_state", False)):
            return None
        return complex(self.vev(symbolic(self.hamiltonian))).real
    if not groundstate.state_supplied(self): return None
    self.get_gs()
    if not groundstate.state_supplied(self):
        return None # stale, and now replaced by a solve of H
    return float(np.real(self.e0))


def _held_state(self, sector):
    """(E, supplied): the energy of the state that the chain holds, and
    whether the caller set it (_supplied_state_energy). None when no state
    was needed so far, on ED, and for a sector= of this call, which asks for
    that sector whatever the chain holds."""
    from . import groundstate
    e = _supplied_state_energy(self)
    if e is not None:
        return e, True
    if sector is not None or _on_ed(self) or not groundstate.gs_is_current(self):
        return None
    return float(np.real(self.e0)), False


def _check_held_state(self, held, reference, e0, quiet=False):
    """Compare the state that the chain holds, held = _held_state(), with
    the ground state of the reference sector, of energy e0, which is what
    SECTOR measures. A state of the caller that is another one is refused.
    A solve that ended above e0 (a start in another block that the sweeps
    did not leave, for example) is told, beyond the error of its
    truncation."""
    if held is None: return
    from .groundstate import energy_scale
    e, supplied = held
    if supplied:
        if abs(e - e0) > 1e-6*(1.0 + abs(e0)):
            raise NotImplementedError(
                "get_dynamical_correlator(submode=\"SECTOR\"): the state set "
                "on this chain (set_gs()/set_initial_wf()/"
                "gs_energy_generalized()) has energy %.10g, and "
                "the ground state of its sector %s, which is what SECTOR "
                "measures, has %.10g, so it is not that state. Use a submode "
                "that reads the chain's state: KPM, CVM, CVM_explicit, ROOTN, "
                "TD, TDZ or EX." % (e, _sector_str(reference), e0))
        return
    cert = self.gs_certificate or {}
    tol = max(HELD_TOL*energy_scale(self, e0), 10*(cert.get("error") or 0.0))
    if e - e0 > tol and not quiet:
        warnings.warn(
            "get_dynamical_correlator(submode=\"SECTOR\"): the state of the "
            "chain has energy %.10g, and the ground state of the sector %s, "
            "which is what SECTOR measures, has %.10g: the solve of the chain "
            "did not reach the ground state, and the other submodes measure "
            "the state it ended in. Call restart(), or raise nsweeps or maxm."
            % (e, _sector_str(reference), e0), RuntimeWarning, stacklevel=2)


def _supplied_charges(self, names, reference):
    """The set state's own charges, which must be definite and must be the
    reference sector's when that was fixed by sector= or the chain."""
    out = {}
    for name in names:
        if chargetk.charge_operator(self, name) is None: continue
        n, off, text, _ = _measure_charge(self, name)
        if off > 1e-6:
            raise NotImplementedError(
                "get_dynamical_correlator(submode=\"SECTOR\"): the state "
                "set on this chain (set_gs()/set_initial_wf()/"
                "gs_energy_generalized()) has %s, "
                "not a definite charge, and SECTOR measures the ground "
                "state of one sector. Use a submode that reads the chain's "
                "state: KPM, CVM, CVM_explicit, ROOTN, TD, TDZ or EX."
                % text)
        out[name] = n
        if name in reference and reference[name] != n:
            raise NotImplementedError(
                "get_dynamical_correlator(submode=\"SECTOR\"): the state "
                "set on this chain is in the %s=%d sector, not the "
                "reference sector %s. Use a submode that reads the chain's "
                "state: KPM, CVM, CVM_explicit, ROOTN, TD, TDZ or EX."
                % (name, n, _sector_str(reference)))
    return out


def _prepare(self, name, i, j, sector, conserve):
    """Everything the pipeline needs before any sector is touched: the two
    operators, the clone every sector switch happens on, the reference
    sector, and the energy of the state that the chain holds, if any."""
    A, B = _resolve_operators(self, name, i, j)
    _check_backend(self)
    e_supplied = _supplied_state_energy(self) # which takes a state set by hand
    clone = self.clone()  # every sector switch happens here, never on the
    # caller's chain: the pipeline ends outside the sector, and that must
    # not be a side effect the caller sees.
    names, reference = _quantum_numbers(self, sector, conserve,
            state_charges=e_supplied is not None)
    return A, B, clone, names, reference, _held_state(self, sector)


def _homogeneous_pairs(self, A, B, names):
    """The correlator as a sum of contributions with definite charge,
    multioperatortk/charge.py::homogeneous_pairs"""
    return chargetk.homogeneous_pairs(self, A, B, names,
                                      caller="submode=\"SECTOR\"")


def _algebra(clone):
    """overlap(a,b) and aMb(a,M,b) on the clone's states: the chain-level
    ones on the session backends, the Julia MPS's own on julia_live, whose
    states the chain-level MPS algebra does not take. On ED the states of a
    sector are put into the full space, where an operator can connect two
    sectors."""
    if _on_ed(clone):
        ed = clone._ed_reader()  # the clone is out of its sectors here

        def full(wf):
            cols = getattr(wf.MBO, "_sector_cols", None)
            v = np.asarray(wf.v).reshape(-1)
            if cols is None:
                return v
            out = np.zeros(ed.sector_dimension(), dtype=np.complex128)
            out[cols] = v
            return out
        return (lambda a, b: np.vdot(full(a), full(b))), (
            lambda a, M, b: np.vdot(full(a), ed.get_operator(M) @ full(b)))
    if clone.itensor_version == "julia_live":
        return (lambda a, b: a.dot(b)), (lambda a, M, b: a.aMb(M, b))
    return clone.overlap, clone.aMb


def _poles_for_pair(self, clone, names, reference, A, B, dqB, nex,
                    quiet=False, held=None, **kwargs):
    """One charge-homogeneous contribution: the poles of <0|A|n><n|B|0>
    over the states of the single sector B|gs> lands in."""
    from .groundstate import coefficient_scale, energy_scale
    target = chargetk.shifted(self, reference, names, dqB)
    try:
        nex = _cap_nex(self, nex, target, quiet=quiet)
    except EmptyTargetSector as e:
        e.info = {"reference_sector": reference, "target_sector": target,
                  "quantum_numbers": names,
                  "charge_A": tuple(-x for x in dqB), "charge_B": dqB,
                  "nex": 0, "e0": None, "energies_absolute": [],
                  "matrix_elements": np.zeros(0, dtype=np.complex128),
                  "elastic": np.zeros(0, dtype=bool),
                  "captured": 1.0, "captured_total": 1.0,
                  "ground_level_open": False,
                  "sum_rule_total": 0.0, "inelastic_total": 0.0}
        raise
    clone, wf0, wfs, energies, e0 = _sector_states(
        self, clone, reference, target, nex, **kwargs)
    _check_held_state(self, held, reference, e0, quiet=quiet)

    overlap, aMb = _algebra(clone)
    norm0 = complex(overlap(wf0, wf0)).real
    neutral = not any(dqB)  # B|gs> stays in the reference sector
    poles, weights, mel, own = [], [], [], []
    for e, wf in zip(energies, wfs):
        nn = complex(overlap(wf, wf)).real
        scale = 1.0 / np.sqrt(nn * norm0)
        a = complex(aMb(wf0, A, wf)) * scale
        b = complex(aMb(wf, B, wf0)) * scale
        poles.append(float(np.real(e)) - float(np.real(e0)))
        weights.append(a * b)
        mel.append(b)
        if neutral:
            own.append(complex(overlap(wf, wf0)) * scale)  # <n|0>

    poles, mel = np.array(poles), np.array(mel)
    total = complex(aMb(wf0, B.get_dagger() * B, wf0)).real / norm0
    elastic = np.zeros(len(mel), dtype=bool)
    amp, inelastic = mel, total
    if neutral:
        # judge (1-|0><0|)B|0>, and leave the other members of a degenerate
        # ground level, at zero energy too, out of both sides: the share
        # then does not depend on which member the reference is
        beta, own = complex(aMb(wf0, B, wf0)) / norm0, np.array(own)
        elastic = ((np.abs(poles) <= _elastic_tolerance(
                        poles, energy_scale(self, e0)))
                   | (np.abs(own) ** 2 > 0.5))
        amp = mel - own * beta
        inelastic = max(0.0, total - abs(beta) ** 2
                        - float(np.sum(np.abs(amp[elastic]) ** 2)))
    zero = 1e-12 * sum(abs(c) for c in coefficient_scale(B)) ** 2
    floor = max(zero, INELASTIC_FLOOR * total)
    # every state found is in the ground level and weight is left: the level
    # can have more members than nex, and their weight is still in
    # `inelastic`. It is all theirs when its mean energy above E_0 is zero
    is_open = bool(len(poles) and np.all(elastic) and inelastic > floor)
    h = symbolic(self.hamiltonian)
    if is_open and hasattr(h, "op"):  # H as terms
        above = complex(aMb(wf0, B.get_dagger() * (h * B),
                            wf0)).real / norm0 - float(np.real(e0)) * total
        if above <= ELASTIC_MEAN * energy_scale(self, e0) * inelastic:
            inelastic = 0.0
    captured = _share(amp[~elastic], inelastic, floor)
    info = {"reference_sector": reference, "target_sector": target,
            "quantum_numbers": names,
            "charge_A": tuple(-x for x in dqB), "charge_B": dqB,
            "nex": len(poles), "e0": float(np.real(e0)),
            "energies_absolute": [float(np.real(e)) for e in energies],
            "matrix_elements": mel, "elastic": elastic,
            "captured": captured, "ground_level_open": is_open,
            "captured_total": _share(mel, total, zero),
            "sum_rule_total": total, "inelastic_total": inelastic}
    return poles, np.array(weights), info


def _elastic_tolerance(poles, scale):
    """The distance from E_0 below which a state belongs to the ground
    level: the accuracy of the solves, ELASTIC_TOL times the energy scale of
    H, cut to ELASTIC_WINDOW of the highest pole but not below
    ELASTIC_FLOOR (every pole can be in the ground level). One large
    coupling sets the scale of H far above its low levels (the spin states
    of a Hubbard chain at large U, at 4t^2/U), and these are not elastic."""
    window = float(np.max(np.abs(poles), initial=0.0))
    return min(ELASTIC_TOL * scale,
               max(ELASTIC_WINDOW * window, ELASTIC_FLOOR * scale))


def _share(amplitudes, total, floor):
    """The part of the weight `total` that the amplitudes hold, 1 when
    total is at most `floor`: there is nothing to miss."""
    if total <= floor:
        return 1.0
    return float(np.sum(np.abs(amplitudes) ** 2) / total)


def sector_poles(self, name=None, i=0, j=0, nex=20, sector=None,
                 conserve=None, quiet=False, **kwargs):
    """The Lehmann poles of a sector-resolved dynamical correlator over
    ONE sector: `(energies, weights, info)`.

    `energies` are excitation energies E_n - E_0 (they can be negative --
    adding a particle below the chemical potential lowers the energy);
    `weights` are the complex products <0|A|n><n|B|0>; `info` carries the
    sectors used, the absolute energies, the per-state matrix elements
    <n|B|0> and the captured spectral weight: "captured" is the part of the
    inelastic weight "inelastic_total" that the poles hold, and
    "captured_total" that of all of <B^dag B>, "sum_rule_total". The two
    differ when B keeps the charges, by the elastic line, whose poles
    "elastic" marks. "ground_level_open" says that all the poles are in the
    ground level and that weight is left: nex can be smaller than the
    degeneracy, and "inelastic_total" then holds the weight of the members
    that were not found, unless they hold all of it.

    Both operators must carry a definite charge here, so that a single
    target sector exists and `info` can describe it. `sector_lehmann`
    below is the general entry point, which splits a charge-indefinite
    operator (Sx, Sy) into parts first and sums their contributions;
    `dynamical_correlator` uses that one. This function stays the
    single-sector primitive, since a caller that wants the matrix elements
    themselves -- to build S(q,w) out of them, say -- needs them attached
    to one identified sector.
    """
    A, B, clone, names, reference, held = _prepare(
        self, name, i, j, sector, conserve)
    pairs = _homogeneous_pairs(self, A, B, names)
    if len(pairs) > 1:
        raise ValueError(
            "sector_poles: this operator pair spans %d charge channels "
            "(%s) and so has no single target sector. Use "
            "sector_lehmann()/get_dynamical_correlator(submode=\"SECTOR\"), "
            "which sums them, or pass operators of definite charge."
            % (len(pairs), ", ".join(_charge_str(names, q)
                                     for _, _, q in pairs)))
    Aq, Bq, dqB = pairs[0]
    out = _poles_for_pair(self, clone, names, reference, Aq, Bq, dqB, nex,
                          quiet=quiet, held=held, **kwargs)
    self._sector_dc_info = out[2]  # readable afterwards without changing
    # the (x,y) return shape every other submode has
    return out


def _channel_poles(self, name, nex, **kwargs):
    """sector_poles of one channel of a sum over channels: no poles when
    its target sector is empty (S^+ on the polarized state, c on the
    vacuum), instead of a refusal of the whole sum."""
    try:
        return sector_poles(self, name=name, nex=nex, **kwargs)
    except EmptyTargetSector as e:
        return np.zeros(0), np.zeros(0, dtype=np.complex128), e.info


def sector_lehmann(self, name=None, i=0, j=0, nex=20, sector=None,
                   conserve=None, quiet=False, **kwargs):
    """The full sector-resolved Lehmann poles: `(energies, weights, info)`
    with the contributions of every charge channel concatenated.

    Identical to `sector_poles` for the usual case of two operators of
    definite charge. When the operators are charge-indefinite -- name=
    (Sx,Sx) being the case that matters, since that is how essentially
    every spin correlator in dmrgpy's examples is written -- they are
    split into charge components and the channels whose charges cancel are
    summed, so the answer is the same correlator, obtained from the Sz+2
    and Sz-2 sectors instead of from one. A channel whose target sector is
    empty adds nothing; EmptyTargetSector is raised when all of them are.
    """
    A, B, clone, names, reference, held = _prepare(
        self, name, i, j, sector, conserve)
    pairs = _homogeneous_pairs(self, A, B, names)
    poles, weights, channels, empty = [], [], [], None
    for Aq, Bq, dqB in pairs:
        try:
            e, w, ch = _poles_for_pair(self, clone, names, reference, Aq, Bq,
                                       dqB, nex, quiet=quiet,
                                       held=held, **kwargs)
        except EmptyTargetSector as exc:
            empty = exc
            continue
        poles.append(e)
        weights.append(w)
        channels.append(ch)
    if empty is not None and not channels:
        raise empty
    info = dict(channels[0])
    if len(channels) > 1:
        # A single "the" target sector no longer means anything, and the
        # captured weight is the weight-averaged one across channels.
        info["target_sector"] = [c["target_sector"] for c in channels]
        for key, weight in (("captured", "inelastic_total"),
                            ("captured_total", "sum_rule_total")):
            total = sum(c[weight] for c in channels)
            info[key] = (sum(c[key] * c[weight] for c in channels) / total
                         if total > 0.0 else 1.0)
            info[weight] = total
        info["ground_level_open"] = any(c["ground_level_open"]
                                        for c in channels)
        info["elastic"] = np.concatenate([c["elastic"] for c in channels])
        info["nex"] = sum(c["nex"] for c in channels)
        info["charge_A"] = [c["charge_A"] for c in channels]
        info["charge_B"] = [c["charge_B"] for c in channels]
        info["matrix_elements"] = np.concatenate(
            [c["matrix_elements"] for c in channels])
    info["channels"] = channels
    self._sector_dc_info = info
    return np.concatenate(poles), np.concatenate(weights), info


def _charge_str(names, charge):
    parts = ["%s=%+d" % (n, c) for n, c in zip(names, charge) if c != 0]
    return ", ".join(parts) or "(no charge)"


def dynamical_correlator(self, name=None, i=0, j=0, nex=20, delta=2e-2,
                         es=np.linspace(-1.0, 10.0, 1000), sector=None,
                         conserve=None, return_poles=False,
                         weight_tol=0.9, quiet=False, **kwargs):
    """Dynamical correlator from the eigenstates of one quantum-number
    sector -- see this module's docstring.

    Returns `(es, correlator)`, in exactly the convention every other
    submode uses (dcex.py's `1j*(advanced-retarded)/(2 pi)`, i.e. the
    complex array whose real part is the spectral function the ED
    reference `mode="ED", submode="ED"` returns). With
    `return_poles=True`, returns `(es, correlator, info)`, `info` also
    holding the raw poles -- which is the output this method exists for,
    since its poles are converged eigenvalues rather than features of a
    broadened curve.
    """
    poles, weights, info = sector_lehmann(
        self, name=name, i=i, j=j, nex=nex, sector=sector,
        conserve=conserve, quiet=quiet, **kwargs)
    most = max(info["captured"], info["captured_total"])
    if not quiet and most > 1.0 + 1e-3:
        # More weight than B|gs> has: the states are not as orthogonal as
        # the sum assumes, so some of it is being counted twice. The
        # overlap-penalty search is still what separates states *within*
        # the target sector, and it can return two states that overlap
        # (or a duplicate) without saying so -- this is the one way that
        # shows up in the answer rather than in a per-state warning.
        warnings.warn(
            "get_dynamical_correlator(submode=\"SECTOR\"): the poles carry "
            "%.4f of the spectral weight of B|gs>, i.e. more than all of "
            "it -- the %d states of sector %s are not mutually orthogonal "
            "to the precision this sum assumes, and some weight is "
            "double-counted. Raise nsweeps/maxm, or lower nex."
            % (most, info["nex"], _sector_str_any(info["target_sector"])))
    if (not quiet and info["ground_level_open"]
            and info["captured_total"] < weight_tol):
        warnings.warn(
            "get_dynamical_correlator(submode=\"SECTOR\"): the states found "
            "(nex=%d, sector %s) are all in the ground level and account for "
            "%.1f%% of the spectral weight of B|gs>. The rest is in other "
            "members of that level, at zero energy, or above it. Increase "
            "nex beyond the degeneracy of the ground level."
            % (info["nex"], _sector_str_any(info["target_sector"]),
               100 * info["captured_total"]))
    elif not quiet and info["captured"] < weight_tol:
        warnings.warn(
            "get_dynamical_correlator(submode=\"SECTOR\"): the %d states "
            "of sector %s account for %.1f%% of the spectral weight of "
            "B|gs>%s -- the rest sits at higher energies this truncated "
            "Lehmann sum does not describe. Increase nex, or use "
            "submode=\"KPM\"/\"TD\" if the response is a broad continuum."
            % (info["nex"], _sector_str_any(info["target_sector"]),
               100 * info["captured"], " outside the elastic line"
               if np.any(info["elastic"]) else ""))
    es = np.array(es)
    out = np.zeros(len(es), dtype=np.complex128)
    for w, dE in zip(weights, poles):
        out = out + w * (1.0 / (es - dE + 1j * delta)
                         - 1.0 / (es - dE - 1j * delta))
    out = 1j * out / (2.0 * np.pi)
    info = dict(info, energies=poles, weights=weights, delta=delta)
    if return_poles:
        return es, out, info
    return es, out


# -- Layer 2: the physics-facing spectral functions ----------------------
#
# Both of these are thin: two (or three) sector-resolved correlators and
# an assembly. They exist because "give me A(w)" should not require the
# caller to know that the hole part is a separate sector solve, nor to get
# the chemical-potential bookkeeping right by hand -- and because the
# assembly is where the two conventions that are easy to get wrong live
# (which pole goes to negative frequency, and what mu is measured from).


def _lorentzian_sum(es, poles, weights, delta):
    """The same broadening kernel every submode here uses: dcex.py's
    1j*(advanced-retarded)/(2 pi), i.e. weight * delta/pi/((w-w_n)^2+delta^2)."""
    out = np.zeros(len(es), dtype=np.complex128)
    for w, e in zip(weights, poles):
        out = out + w * (1.0 / (es - e + 1j * delta)
                         - 1.0 / (es - e - 1j * delta))
    return 1j * out / (2.0 * np.pi)


def _fermion_operators(self, spin):
    """(C, Cdag) operator lists for the requested spin channel."""
    if spin is None:
        for c, cd in (("C", "Cdag"),):
            if hasattr(self, c) and hasattr(self, cd):
                return getattr(self, c), getattr(self, cd)
        if hasattr(self, "Cup"): # one list per spin (a mixed chain)
            raise ValueError("get_spectral_function: the electrons of this "
                             "chain have a spin, pass spin=\"up\" or \"dn\"")
        raise ValueError(
            "get_spectral_function: this chain exposes no C/Cdag operators "
            "-- it is not a fermionic chain. Use get_spin_spectral_function "
            "for a spin chain.")
    if spin in ("up", "dn"):
        c, cd = "C" + spin, "Cdag" + spin
        if not hasattr(self, c):
            raise ValueError(
                "get_spectral_function(spin=%s): this chain has no %s "
                "operator -- spin= only applies to a spinful fermionic "
                "chain." % (repr(spin), c))
        return getattr(self, c), getattr(self, cd)
    raise ValueError("get_spectral_function: spin must be None, \"up\" or "
                     "\"dn\", got %s" % repr(spin))


def _warn_truncation(method, captured, nex, weight_tol):
    """The truncation warning of the dispatcher's submode="SECTOR", for
    the layer-2 methods: warn when a channel's poles capture less than
    `weight_tol` of the spectral weight of its B|gs>, the elastic line left
    out."""
    low = {k: v for k, v in captured.items() if v < weight_tol}
    if not low:
        return
    warnings.warn(
        "%s: the lowest nex=%d states of each target sector account for "
        "%s of the spectral weight (below weight_tol=%g) -- the rest sits "
        "at higher energies, or in members of the ground level beyond nex, "
        "which this truncated Lehmann sum does not describe. "
        "Increase nex, or use get_dynamical_correlator(submode=\"KPM\") if "
        "the response is a broad continuum."
        % (method, NEX if nex is None else nex, ", ".join("%.1f%% (%s)" % (100 * v, k)
                                  for k, v in captured.items()),
           weight_tol))


def _charge_sector_energy(self, info):
    """E_0 of the particle-number sector of a target sector, over every
    value of the other charges. The target sector of a spin-resolved
    call also fixes Sz (N+1 with 2Sz+1 for spin="up"), whose lowest state
    is not E_0^{N+1} once a field splits the spins; mu read off it moved
    by B/2 in opposite directions for the two spins (2026-12-13 hole
    hunt). None when no state has that particle number (N-1 of an empty
    band, N+1 of a full one)."""
    target = info["target_sector"]
    if not info["energies_absolute"]:  # an empty target sector
        if "Nf" not in target:
            return None
        sector = {"Nf": target["Nf"]}
        if not chargetk.sector_dimension(self, sector):
            return None
        # only the other charges were out of reach: spin up removed from
        # electrons that are all spin down
        return _charge_ground_energy(self, info["reference_sector"], sector)
    lowest = min(info["energies_absolute"])
    if "Nf" not in target or len(target) == 1:
        return lowest  # the target sector is already the whole N+/-1
    e = _charge_ground_energy(self, info["reference_sector"],
                              {"Nf": target["Nf"]})
    return min(e, lowest)  # both are variational upper bounds


def spectral_function(self, i=0, j=None, spin=None, nex=None, delta=2e-2,
                      es=np.linspace(-4.0, 4.0, 800), shift="mu",
                      return_poles=False, weight_tol=0.9, **kwargs):
    """The single-particle spectral function of a fermionic chain,

        A_ij(w) = sum_n <0|c_i|n^{N+1}><n^{N+1}|c_j^dag|0> L(w - w_n^+)
                + sum_m <0|c_j^dag|m^{N-1}><m^{N-1}|c_i|0> L(w - w_m^-)

    with the particle poles at w_n^+ = E_n^{N+1} - E_0^N - mu and the hole
    poles at w_m^- = -(E_m^{N-1} - E_0^N) - mu, both computed from the
    eigenstates of their own particle-number sector (see this module's
    docstring).

    The chemical potential mu = (E_0^{N+1} - E_0^{N-1})/2 is subtracted by
    default (`shift="mu"`), which is the convention the formula above is
    normally written in: particle weight then sits at w>0 and hole weight
    at w<0, separated by the gap. This is not cosmetic -- in the raw
    energies both families can land on the same side of zero, for any
    Hamiltonian carrying an explicit chemical-potential term or attractive
    interactions, and reading such a plot as "particle above, hole below"
    would be wrong. `shift=None` returns the unshifted axis; either way
    `mu` and the raw pole energies come back in the info dict. In a sector
    that does not fix the particle number mu is 0, since the chemical
    potential is then a term of H.

    On an empty or a full band one of the two terms is zero, since no
    state has N-1 or N+1 particles. mu is then not defined: `shift="mu"`
    raises ValueError, and `shift=None` returns the other term, with
    `mu` and `gap` None in the info dict.

    nex is the number of states of each target sector, by default 20, and
    all of them on ED.

    Returns `(es, A)`, or `(es, A, info)` with `return_poles=True`.
    """
    from . import cvm
    cvm.check_delta(delta)  # the dispatcher's check, before any solve
    if shift not in ("mu", None):
        raise ValueError("get_spectral_function: shift must be \"mu\" or "
                         "None, got %s" % repr(shift))
    if j is None:
        j = i
    C, Cdag = _fermion_operators(self, spin)
    try:
        part_e, part_w, part_info = _channel_poles(
            self, (C[i], Cdag[j]), nex, **kwargs)
    except chargetk.ForbiddenPair:
        # the orbitals differ in a charge (the two spins), so A_ij = 0, on the
        # axis of A_ii
        es, out, info = spectral_function(
            self, i=i, spin=spin, nex=nex, delta=delta, es=es, shift=shift,
            return_poles=True, weight_tol=weight_tol, **kwargs)
        info["weights"] = 0.0*info["weights"]
        for k in ("particle", "hole"):
            info[k]["weights"] = 0.0*info[k]["weights"]
        return (es, 0.0*out, info) if return_poles else (es, 0.0*out)
    hole_e, hole_w, hole_info = _channel_poles(
        self, (Cdag[j], C[i]), nex, **kwargs)
    if not kwargs.get("quiet", False):
        _warn_truncation("get_spectral_function",
                         {"particle": part_info["captured"],
                          "hole": hole_info["captured"]}, nex, weight_tol)
    # mu from the ground-state energies of the N+1 and N-1 sectors, not
    # from the lowest *weighted* pole: the lowest state of a sector can
    # perfectly well have zero matrix element with c|0>, and mu is a
    # property of the spectrum, not of the operator being probed.
    e_plus = _charge_sector_energy(self, part_info)
    e_minus = _charge_sector_energy(self, hole_info)
    if "Nf" not in part_info["target_sector"]:
        # no particle number is fixed (a pairing term): c and c^dag reach the
        # same parity, and w=0 is the chemical potential in H. The two
        # targets can still differ in Sz, by the Zeeman energy.
        found = [e for e in (e_plus, e_minus) if e is not None]
        e_plus = e_minus = min(found, default=None)
    # e0 of a channel that has poles; both read the same reference state
    e0 = part_info["e0"] if part_info["e0"] is not None else hole_info["e0"]
    if e_plus is None or e_minus is None:
        mu = gap = None
        if shift == "mu":
            raise ValueError(
                "get_spectral_function: the chemical potential mu = "
                "(E_0^{N+1} - E_0^{N-1})/2 is not defined, since no state of "
                "this chain has the charges %s (an empty or a full band). "
                "Pass shift=None for the spectral function on the unshifted "
                "axis." % _sector_str((part_info if e_plus is None
                                       else hole_info)["target_sector"]))
    else:
        mu = 0.5 * (e_plus - e_minus)
        gap = None if e0 is None else e_plus + e_minus - 2 * e0
    off = mu if shift == "mu" else 0.0
    es = np.array(es)
    poles = np.concatenate([part_e - off, -hole_e - off])
    weights = np.concatenate([part_w, hole_w])
    out = _lorentzian_sum(es, poles, weights, delta)
    info = {"mu": mu, "shift": shift, "poles": poles, "weights": weights,
            "particle": {"energies": part_e, "weights": part_w,
                         "captured": part_info["captured"],
                         "sector": part_info["target_sector"]},
            "hole": {"energies": hole_e, "weights": hole_w,
                     "captured": hole_info["captured"],
                     "sector": hole_info["target_sector"]},
            "reference_sector": part_info["reference_sector"],
            "e0": e0, "gap": gap}
    self._spectral_function_info = info
    if return_poles:
        return es, out, info
    return es, out


def spin_spectral_function(self, i=0, j=None, nex=None, delta=2e-2,
                           es=np.linspace(-0.5, 6.0, 800),
                           return_poles=False, weight_tol=0.9, **kwargs):
    """The dynamical spin structure factor of one site pair, resolved by
    Sz channel:

        S^{+-}_ij(w)  from the Sz+2 sector   (name=(S^-_i, S^+_j))
        S^{-+}_ij(w)  from the Sz-2 sector   (name=(S^+_i, S^-_j))
        S^{zz}_ij(w)  from the Sz sector itself

    Returns `(es, S)` with `S = S^zz + (S^{+-} + S^{-+})/2`, the same
    combination as S^xx+S^yy+S^zz, and -- with `return_poles=True` -- the
    three channels separately in the info dict. Keeping them separate is
    half the point of the method: which Sz channel a feature lives in is a
    selection rule no broadened single-curve method can show.

    Note S^zz's target sector *is* the reference sector, so its state n=0
    is the ground state itself and the channel carries an elastic w=0 pole
    of weight <0|Sz_i|0><0|Sz_j|0>. That is the correct Lehmann sum (the
    exact ED reference contains it too) rather than the connected
    structure factor; `connected=True` subtracts it, with the poles at zero
    energy of the other members of a degenerate ground level. The captured
    weight of a channel leaves that line out with either value.

    A channel whose target sector is empty (S^{+-} of a fully polarized
    state) contributes zero.
    """
    from . import cvm
    cvm.check_delta(delta)  # the dispatcher's check, before any solve
    if j is None:
        j = i
    connected = kwargs.pop("connected", False)
    Sp = operatornames.name2MO("Sp", self)
    Sm = operatornames.name2MO("Sm", self)
    Sz = operatornames.name2MO("Sz", self)
    channels, shares, info = {}, {}, {}
    for label, (A, B) in (("pm", (Sm[i], Sp[j])),
                          ("mp", (Sp[i], Sm[j])),
                          ("zz", (Sz[i], Sz[j]))):
        e, w, ch = _channel_poles(self, (A, B), nex, **kwargs)
        if connected:  # drop the elastic line; S^{+-} and S^{-+} have one
            keep = ~ch["elastic"]  # when Sz is not among the charges
            e, w = e[keep], w[keep]
        channels[label] = {"energies": e, "weights": w,
                           "captured": ch["captured"],
                           "sector": ch["target_sector"]}
        # members of the ground level that were not found are missing from
        # the curve, unless the elastic line is dropped from it
        shares[label] = (min(ch["captured"], ch["captured_total"])
                         if ch["ground_level_open"] and not connected
                         else ch["captured"])
        info.setdefault("reference_sector", ch["reference_sector"])
    if not kwargs.get("quiet", False):
        _warn_truncation("get_spin_spectral_function", shares, nex,
                         weight_tol)
    es = np.array(es)
    curves = {k: _lorentzian_sum(es, v["energies"], v["weights"], delta)
              for k, v in channels.items()}
    total = curves["zz"] + 0.5 * (curves["pm"] + curves["mp"])
    info.update({"channels": channels, "curves": curves,
                 "connected": connected})
    self._spin_spectral_function_info = info
    if return_poles:
        return es, total, info
    return es, total
