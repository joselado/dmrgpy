"""Infinite_Many_Body_Chain: a translationally-invariant chain defined by a
single n_uc-site unit cell (rather than a fixed total length), solved via
infinite DMRG (iDMRG, see pyitensor/idmrg.py for the algorithm, or
mpscpp3/chain_session.h's Chain::idmrg_ground_state for the ITensor v3 C++
port of the same algorithm). This is a deliberately independent object, NOT
a Many_Body_Chain subclass -- Many_Body_Chain's whole design (mode dispatch
between DMRG/ED, a fixed `self.ns`-length site list, KPM/dynamics/
entanglement/excited-states machinery, ...) assumes a *finite* chain
throughout, and none of the finite notions (an ED cross-check, a fixed
number of sites) have any meaning for an infinite system.
`itensor_version="python"` (default) or `3` are supported, and
`"julia_live"`, whose VUMPS (mpsjulialive/vumps.jl) hands its state to the
readers of "python" -- passing anything else raises
NotImplementedError rather than silently doing something else. `self.gs_method` (`"vumps"` by default, on EITHER
backend -- see `Infinite_Many_Body_Chain`'s own class docstring) picks
the ground-state algorithm; `vev`/`correlator` work for BOTH values on
BOTH backends: `"vumps"` via `pyitensor.vumps.onsite_expectation`/
`two_point_correlator` and `Chain::vumps_onsite_expectation`/
`vumps_two_point_correlator` (the AC/AR-based formula), `"idmrg"` via
`pyitensor.idmrg`'s and `Chain::idmrg_onsite_expectation`/
`idmrg_two_point_correlator`'s own dominant-fixed-point-based versions
over the gauge-consistent unit cell. `local_excitation_gap` and
`td_dynamical_correlator` take the state of either solver on both
backends; the excitation ansatz takes a VUMPS state, and under
`gs_method="idmrg"` it solves one on an internal copy and warns. See
`vev`'s own docstring for the full support matrix.

== Hamiltonian specification: L/C/R-suffixed operators ==

Every named operator is exposed three times, as flat suffixed attributes:
`SxC[i]` (site i of the *central* cell, i=0..n_uc-1 -- ordinary intra-cell
use, matching today's `Spin_Chain.Sx[i]`-style convention), `SxR[i]` (site i
of the *next* cell), and `SxL[i]` (site i of the *previous* cell, provided
purely as an ergonomic mirror so a coupling can be phrased in whichever
direction is physically natural, e.g. `SxL[i]*SxC[j]` instead of manually
reflecting indices into a `SxC[i]*SxR[j]` term).

A coupling longer-ranged than the three flat lists cover is written with an
integer cell offset instead: `get_operator(name, i, group=c)` puts `name` on
site `i` of the cell `c` cells to the right (`c=-1,0,1` are exactly L, C and
R), so a next-nearest-*cell* bond is `SzC[0]*ic.get_operator("Sz",0,group=2)`.

Terms on any number of sites and of any finite range are accepted (a
chirality S.(SxS), a density-assisted hopping, a ring exchange). Each is
canonicalized by translating it, as a whole, onto the cell its leftmost site
lives in, so the stored Hamiltonian is uniformly "intra-cell C terms" + "C-to-further-right
inter-cell terms", each physical bond attributed to exactly one cell --
avoiding any double-counting between a cell's own rightward terms and its
neighbors' leftward ones, the same way a user is already expected not to
redundantly write both `Sx[i]*Sx[i+1]` and `Sx[i+1]*Sx[i]` for one bond in
existing finite-chain code today.

What consumes a longer-range term is narrower than what `set_hamiltonian`
accepts. Both GROUND-STATE algorithms handle any reach, on both backends.
`gs_method="vumps"` (the default) routes a Hamiltonian whose couplings exceed
one unit cell to the *sequential* multi-site solver (`pyitensor/vumps_ms.py`,
or `Chain::vms_ground_state` on `itensor_version=3`), whose channel-resolved
environments carry one channel per site of a term's reach and so cost
linearly in it -- where the grouped reach-1 path it otherwise uses would need
the same chain rewritten on an `n_uc >= range` cell and folded into a
`d**range` supersite. `gs_method="idmrg"` handles one too, by a different
route: its growth loop consumes whatever automaton `pyitensor/idmrg.py`'s
`_build_periodic_mpo` builds, and that has always carried one pending channel
per site of a term's reach, so it needed no dispatch at all.

The readers and the excitations follow along on both backends:

* the tangent-space ansatz (`excitation_energies` and what is built on it)
  walks the pending channels of the grouped automaton in order
  (`idmrg_excitations._pending_links`).
* `vev`/`correlator` follow along on both backends, `kpm_finite` too (it
  builds its own finite window). `itensor_version=3` reads whichever
  snapshot the run actually left behind -- `Chain::vms_onsite_expectation`/
  `vms_two_point_correlator` for a sequential answer, the grouped
  `vumps_*` pair otherwise -- rather than re-deriving the solver choice
  from `n_uc`, which is what made a reach>1 chain on a short cell raise
  even though the per-site reader could answer it.
"""

import copy
import math
import warnings

import numpy as np

from . import multioperator
from .multioperator import MultiOperator
from .pyitensor.sites.base import is_fermionic


def _warn_if_growth_missed_local_ground_state(e0_fresh, e0_stored):
    """`local_excitation_gap` re-solves the stored 2-site effective
    Hamiltonian for its own ground state rather than reusing the growing
    algorithm's reported one (see
    `pyitensor.idmrg._lowest_two_eigenvalues`'s docstring for why: that
    loop's convergence test bounds the distance to *some* eigenvalue, not
    to the lowest one, so its number and a strong random-started solve here
    need not be eigenvalues of the same eigenpair). The two agree whenever
    the growth loop did find that Hamiltonian's ground state, which is the
    ordinary case.

    When they do not, the returned gap is still a genuine spectral gap of
    the stored operator, but it is no longer a gap measured above the state
    whose observables `vev`/`correlator` report: the growth loop warm-starts
    every micro-step from the previous one and so stays on the branch it
    started on, while a random-started solve of the same operator is free to
    leave it -- and with `ConserveQNs=false` (both backends) nothing confines
    that search to the converged state's own particle-number sector, so what
    it finds can be a charge-imbalanced state against the frozen environment.
    Worth a warning rather than a silent number."""
    if abs(e0_fresh - e0_stored) > 1e-6 * (1.0 + abs(e0_stored)):
        warnings.warn(
            "local_excitation_gap: the growing algorithm's own final local "
            "ground eigenvalue ({:.10g}) is above this operator's actual "
            "ground eigenvalue ({:.10g}), by {:.4g}. The returned gap is the "
            "true spectral gap of that stored 2-site effective Hamiltonian, "
            "but it is NOT a gap above the converged state vev()/correlator() "
            "describe -- with ConserveQNs=false the local spectrum also holds "
            "charge-imbalanced states against the frozen environment, which "
            "the warm-started growth loop never visits. Treat this gap as "
            "unreliable for this model.".format(
                e0_stored, e0_fresh, e0_stored - e0_fresh),
            RuntimeWarning, stacklevel=3)


# The dropped weight of a quench above which evolve_and_measure warns
QUENCH_DISCARDED = 1e-5

# The relative distance between the two leading eigenvalues of the transfer
# matrix of a thermal state below which its averages are not certified: an
# eigenvector is known to about 1e-13 over this distance per cooling step, and
# an order grows from there on
UNRESOLVED_GAP = 1e-7


def _wrap_terms(op_terms, name):
    out = MultiOperator.__new__(MultiOperator)
    out.name = name
    out.op = op_terms
    out.i = len(op_terms) - 1
    return out


def _canonicalize_hamiltonian(h, n_uc):
    """Validate and split a user-supplied unit-cell MultiOperator (built
    from SxL/SxC/SxR-style operators) into (h_intra, h_inter): h_intra
    holds every term touching only the central cell (site indices
    0..n_uc-1), h_inter holds every term touching the next cell too (some
    site index >= n_uc, and at least one site index < n_uc -- see below)
    -- see this module's docstring for why L is canonicalized away
    (shifted into C/R) before this split, and why that correctly avoids
    double-counting any bond.

    A term touching *only* R-range sites (no C touch at all -- e.g. a bare
    `SxR[i]*SxR[j]` coupling) is a pure intra-cell term of the *next* cell,
    written via R purely for the user's own convenience; it is shifted
    down by n_uc and filed under h_intra too, so idmrg.py's automaton
    builder (which requires every multi-site term's smallest site index to be
    < n_uc) never has to special-case it."""
    intra_terms, inter_terms = [], []
    for term in h.op:
        # Odd total fermion parity: the term's Jordan-Wigner string opens
        # and never closes, so it would have to run to infinity in both
        # tiling directions -- unrepresentable by either backend's
        # per-term string threading (pyitensor/idmrg.py's
        # _term_site_matrices, mpscpp3/chain_session.h's
        # idmrg_classify_terms), and not a physical (parity-conserving)
        # Hamiltonian term anyway. Both backends reject it themselves, but
        # only after set_hamiltonian has returned: the v3 one does it with
        # an ITensor Error(), which aborts the whole process rather than
        # raising into Python. Checking it here, on the raw terms every
        # backend shares, turns that into an ordinary ValueError at the
        # point where the offending term is still in front of the user.
        if sum(1 for name, _site in term[1:] if is_fermionic(name)) % 2:
            raise ValueError(
                "Infinite_Many_Body_Chain.set_hamiltonian: a term has odd "
                "total fermion parity ({}) -- its Jordan-Wigner string "
                "cannot be closed within the unit cell".format(term))
        # An "Id" next to other operators is the same on every site, so it
        # must not lengthen the term.
        factors = [f for f in term[1:] if f[0] != "Id"]
        if factors:
            term = [term[0]] + factors
        # Canonicalize the term's *position* by translating it, as a whole,
        # onto the cell its leftmost site lives in -- which is well defined
        # for a term of any reach, and reduces to this module's original
        # three-cell L/C/R rules exactly where those applied: a subset of
        # {L,C} shifts by +n_uc (L->C, C->R), a pure-R term shifts by -n_uc
        # (a bare `SxR[i]*SxR[j]` coupling is the *next* cell's own
        # intra-cell term, written via R for the user's convenience), and
        # anything already anchored in C stays put. Shifting by cells, not
        # sites, is what keeps the translation a symmetry of the tiling.
        #
        # An earlier version instead rejected any term touching both L and
        # R ("spans three cells, out of scope"). That restriction is gone:
        # the automaton builder (idmrg._build_periodic_mpo/
        # _active_channels_at) has always carried one pending channel per
        # site of a term's reach and so represents any finite range, and
        # the sequential multi-site VUMPS solver keeps the full
        # channel-resolved environments that consume it (see
        # pyitensor/vumps_ms.py, and vumps.vumps_ground_state's own
        # dispatch). gs_method="idmrg" needs no dispatch: its growth loop
        # consumes whatever automaton is handed to it.
        sites = [site for _name, site in term[1:]]
        shift = -(min(sites) // n_uc) * n_uc     # floor division: cell index
        if shift:
            term = [term[0]] + [[name, site + shift] for name, site in term[1:]]
            sites = [site + shift for site in sites]
        if max(sites) < n_uc:
            intra_terms.append(term)
        else:
            inter_terms.append(term)
    return _wrap_terms(intra_terms, "h_intra"), _wrap_terms(inter_terms, "h_inter")


def _shift_terms(op_terms, shift):
    """A copy of a MultiOperator.op-format term list with every site index
    increased by `shift` -- used by _window_hamiltonian to tile h_intra/
    h_inter (already canonicalized to a single unit cell, 0-based site
    indices) across a finite window's unit-cell repeats."""
    return [[term[0]] + [[name, site + shift] for name, site in term[1:]]
            for term in op_terms]


def _window_hamiltonian(h_intra, h_inter, n_uc, n_window):
    """A finite, open-boundary MultiOperator over n_window*n_uc sites (0-
    based), built by tiling h_intra once per cell (0..n_window-1) and
    h_inter once per cell whose own copy of the term still *fits* inside
    the window. See Infinite_Many_Body_Chain.kpm_finite's own docstring for
    why this finite tiling is used (and its approximation to the true
    infinite chain) rather than an exact infinite-size construction.

    The fit is tested per term rather than once for the whole list: an
    inter-cell term of the ordinary reach-1 kind drops only its last copy
    (there is no cell n_window for the last cell to couple to), but a
    longer-ranged one -- `get_operator(..., group=c)` with c>1, which
    `_canonicalize_hamiltonian` now accepts -- reaches further and so has
    to drop more. Shifting the whole list by a single, term-independent
    cell range instead would have placed those copies on site indices past
    the end of the window."""
    terms = []
    n_sites = n_window * n_uc
    for c in range(n_window):
        terms += _shift_terms(h_intra.op, c * n_uc)
    for term in h_inter.op:
        top = max(site for _name, site in term[1:])
        for c in range(n_window):
            if top + c * n_uc >= n_sites:
                break
            terms += _shift_terms([term], c * n_uc)
    return _wrap_terms(terms, "h_window")


def _largest(terms):
    """The largest coefficient of a list of terms, the scale of its average"""
    return max([abs(complex(t[0])) for t in terms] + [1e-300])


def _transfer_spectral_radius(Es):
    """The spectral radius of the unit-cell transfer matrix of `Es`, a
    `pyitensor.idmrg._TransferChain` (the self-overlap chain or the mixed
    one `overlap` builds, whose ket and bra bond dimensions may differ).

    Above `idmrg._DENSE_EIG_MAX` it is a matrix-free Arnoldi
    (scipy.sparse.linalg.eigs, k=1, which="LM") on a matvec that walks the
    site tensors, O(n_uc chi^3 d) per step and no chi^4 array; the dense
    `eigvals` of the composed matrix it replaces is O(chi^6) in time and
    chi^4 in memory, 4 GB at chi=128. Below that size, and when ARPACK
    does not converge, the dense route runs. The start vector is a seeded
    random one, not the identity: the mixed matrix need not be square in
    its bond legs, and a symmetric start can be orthogonal to the dominant
    eigenvector, which would return a smaller radius silently. A tied
    pair of opposite sign (a state and its spin-flipped copy) is no
    problem here, since only the modulus is read."""
    from .pyitensor import idmrg
    n_pos = len(Es)
    first, last = Es.shape(0), Es.shape(n_pos - 1)
    shape = (last[2], last[3])
    n = shape[0] * shape[1]
    closes = shape == (first[0], first[1])
    if closes and n > idmrg._DENSE_EIG_MAX:
        from scipy.sparse.linalg import ArpackError, LinearOperator, eigs

        def matvec(x):
            X = np.asarray(x).reshape(shape)
            for p in range(n_pos - 1, -1, -1):
                X = Es.apply_right(p, X)
            return X.reshape(-1)

        rng = np.random.default_rng(0)
        v0 = rng.normal(size=n) + 1j * rng.normal(size=n)
        op = LinearOperator((n, n), dtype=complex, matvec=matvec)
        try:
            w = eigs(op, k=1, which="LM", tol=0, maxiter=10000, v0=v0,
                     ncv=min(n - 1, idmrg._ARPACK_NCV),
                     return_eigenvectors=False)
            return float(np.max(np.abs(w)))
        except (ArpackError, ValueError):
            pass
    T4 = idmrg._compose_chain(Es)
    chi_ket, chi_bra = T4.shape[0], T4.shape[1]
    w = np.linalg.eigvals(T4.reshape(chi_ket * chi_bra, chi_ket * chi_bra))
    return float(np.max(np.abs(w)))


def _transfer_second_eigenvalue(cell):
    """(|lambda_1|, |lambda_2/lambda_1|) of the transfer matrix of the
    periodic tensors `cell`, plain (l, d, r) arrays. Dense up to
    `idmrg._DENSE_EIG_MAX`, Arnoldi on the site tensors above it (see
    `_transfer_spectral_radius`)."""
    from .pyitensor import idmrg
    chi = cell[-1].shape[2]
    n = chi * chi
    if n == 1:
        return 1.0, 0.0
    Es = idmrg._transfer_chain(cell, len(cell))
    w = None
    if n > idmrg._DENSE_EIG_MAX:
        from scipy.sparse.linalg import ArpackError, LinearOperator, eigs

        def matvec(x):
            X = np.asarray(x).reshape(chi, chi)
            for p in range(len(cell) - 1, -1, -1):
                X = Es.apply_right(p, X)
            return X.reshape(-1)

        rng = np.random.default_rng(0)
        v0 = rng.normal(size=n) + 1j * rng.normal(size=n)
        try:
            w = eigs(LinearOperator((n, n), dtype=complex, matvec=matvec),
                     k=4, which="LM", tol=1e-12, maxiter=10000, v0=v0,
                     ncv=min(n - 1, idmrg._ARPACK_NCV),
                     return_eigenvectors=False)
        except (ArpackError, ValueError):
            w = None
    if w is None:
        w = np.linalg.eigvals(idmrg._compose_chain(Es).reshape(n, n))
    a = np.sort(np.abs(w))[::-1]
    return float(a[0]), float(a[1] / a[0])


class _V3Uniform:
    """A grouped mixed-gauge VUMPS state of an itensor_version=3 chain as
    plain arrays: AL, AR of shape (D, d_g, D), C of shape (D, D), the
    pyitensor `sites_uc` of the cell and the norm factor `eta`. It carries
    what `overlap`, `_cell_operator_mpo` and `_cell_norm` read off a
    pyitensor state (`AL`, `sites_uc`), so they run on it unchanged."""

    def __init__(self, sites_uc, n_uc, D, d_g, AL, AR, C, eta):
        self.sites_uc, self.n_uc, self.D, self.d_g = sites_uc, n_uc, int(D), int(d_g)
        self.AL, self.AR, self.C = (np.asarray(a) for a in (AL, AR, C))
        self.eta = eta


class Infinite_Many_Body_Chain:
    """iDMRG-only counterpart of Many_Body_Chain (manybodychain.py) -- see
    this module's docstring. Exposes only a narrow subset of modes:
    `set_hamiltonian`, `gs_energy` (converged energy *per site*), static
    one-/two-point expectation values (`vev`/`correlator`), an
    open-boundary-window approximation to dynamical correlators
    (`kpm_finite`), an infinite-boundary-condition, real-time-TDVP
    dynamical correlator (`td_dynamical_correlator`, itensor_version=
    "python" only -- see its own docstring for how it differs from
    `kpm_finite`), and the iMPS algebra (`apply_operator`, `overlap`,
    `summps`, see the section comment
    above `_require_ground_state`), and the entanglement of a cut and the
    correlation length (`get_bond_entropy`, `get_entanglement_spectrum`,
    `get_correlation_length`).

    `itensor_version="python"` (default) or `3` -- the ITensor v3 C++
    backend (`mpscpp3/chain_session.h`'s `Chain::idmrg_ground_state`/
    `Chain::vumps_ground_state`) computes the energy density under either
    `gs_method`, and supports `vev`/`correlator` under either too
    (`Chain::vumps_onsite_expectation`/`vumps_two_point_correlator`, and
    `Chain::idmrg_onsite_expectation`/`idmrg_two_point_correlator`).
    `itensor_version="julia_live"` solves with a native Julia VUMPS
    (`mpsjulialive/vumps.jl`, a port of the grouped path of
    `pyitensor/vumps.py`) under `gs_method="vumps"` for `n_uc<=2` and
    nearest-cell couplings, and with the solver of "python", saying so in a
    warning, for anything else. The state comes back as the arrays that
    "python" keeps, so every reader runs on it (`_engine`).
    `itensor_version=2` and `"julia"` have no
    port at all and raise `NotImplementedError`.

    `self.gs_method`: `"vumps"` (default -- `pyitensor/vumps.py`'s/
    `Chain::vumps_ground_state`'s direct fixed-bond-dimension solver, see
    `vumps.py`'s own module docstring for the algorithm) or `"idmrg"`
    (`pyitensor/idmrg.py`'s/`Chain::idmrg_ground_state`'s growing/
    infinite-size algorithm). `vev`/`correlator` work under EITHER
    `gs_method` on `itensor_version="python"` -- `"idmrg"` dispatches to
    `pyitensor.idmrg.onsite_expectation`/`two_point_correlator` (via
    `IDMRGResult.cell_list`, the gauge-consistent unit cell, and a
    dominant-fixed-point eigenproblem), `"vumps"` to
    `pyitensor.vumps`'s own same-named functions (via `VUMPSResult`'s
    mixed-gauge `{AC, AR}` directly, no eigenproblem needed -- see those
    functions' own docstrings) -- and under EITHER `gs_method` on
    `itensor_version=3` as well, via the C++ ports of those same two
    families. `local_excitation_gap` and `td_dynamical_correlator` take the
    state of either solver: from the growing algorithm they read its last
    superblock and its environments, and from VUMPS a state in mixed gauge
    with the environments of the Hamiltonian
    (`pyitensor.idmrg_window.MixedGaugeState`, the same kernels on both
    backends). The excitation ansatz needs the mixed gauge, so under
    `gs_method="idmrg"` it solves an internal copy with VUMPS and warns. A
    cell of more than two sites is out of reach of the growing algorithm:
    setting `gs_method="idmrg"` there warns and keeps `"vumps"`."""

    def __init__(self, site_types, itensor_version="python"):
        if itensor_version not in ("python", 3, "julia_live"):
            raise NotImplementedError(
                "Infinite_Many_Body_Chain: itensor_version={!r} is not "
                "implemented -- only \"python\", 3 (the ITensor v3 C++ "
                "backend) and \"julia_live\" support infinite "
                "chains".format(itensor_version))
        self.itensor_version = itensor_version
        self.site_types = list(site_types)
        self.n_uc = len(self.site_types)
        if self.n_uc < 1:
            raise ValueError("Infinite_Many_Body_Chain: the unit cell needs "
                              "at least one site")
        # n_uc > 2 is solved by gs_method="vumps" (the default), with the
        # sequential multi-site algorithm of pyitensor/vumps_ms.py. The
        # growth loop of "idmrg" pairs sublattice p_L=mstep with
        # p_R=n_uc-1-mstep, which are adjacent sites for n_uc in {1,2}
        # only, so the setter of `gs_method` goes to "vumps" on a larger
        # cell and warns.

        self._vumps_twin = None   # (solve key, chain) of _with_vumps
        self.gs_method = "vumps"  # "vumps" (the default -- pyitensor.vumps's/
                                  # Chain::vumps_ground_state's direct
                                  # fixed-bond-dimension solver, supported
                                  # on both itensor_version="python" and 3)
                                  # or "idmrg" (pyitensor.idmrg's/
                                  # Chain::idmrg_ground_state's growing/
                                  # infinite-size algorithm) -- see
                                  # gs_energy's own comment. The
                                  # excitations run on "vumps" -- see this
                                  # class's own docstring. Mirrors
                                  # manybodychain.py's Many_Body_Chain.
                                  # tevol_method pattern (a plain attribute
                                  # picking between two algorithms for the
                                  # same public method).
        self.maxm = 30          # wavefunction bond dimension cap
        self.cutoff = 1e-12     # SVD truncation
        self.maxiter = 200      # iDMRG macro-iterations (growth steps);
                                 # gs_method="vumps": VUMPS outer-iteration
                                 # cap per bond dimension in its own D-ramp
                                 # (pyitensor.vumps.vumps_ground_state's own
                                 # `maxiter`)
        self.etol = 1e-10       # energy-density convergence tolerance;
                                 # gs_method="vumps": VUMPS's own
                                 # gauge-mismatch convergence tolerance
                                 # (`tol`).
                                 # gs_method="idmrg": meaningful down to
                                 # machine precision since idmrg.py started
                                 # subtracting a per-site energy baseline
                                 # from both growing environments
                                 # (`_subtract_energy_baseline`, the
                                 # equivalent of its ITensor reference's
                                 # `HL += -energy*IL`). Without it the
                                 # superblock eigenvalue grew extensively
                                 # while _lanczos_ground_state stopped on a
                                 # *relative* criterion, so the absolute
                                 # noise in the finite-difference density
                                 # grew linearly with the iteration count:
                                 # measured on a gapped n_uc=2 chain,
                                 # |E| = 603 after 400 macro-iterations with
                                 # the density jittering over ~9e-11 long
                                 # after it had physically converged -- right
                                 # at this etol. It is now |E| = 3.8 and
                                 # ~4e-15.
        self.vumps_nrestarts = 4  # gs_method="vumps" only: the largest
                                   # number of attempts per bond dimension
                                   # in VUMPS's own D-ramp (a rung stops
                                   # when two converged ones agree), see
                                   # pyitensor.vumps.vumps_ground_state's
                                   # own docstring for why this matters
                                   # (single-attempt VUMPS from a random
                                   # start is not reliable for D>1).
                                   # 4 is the default everywhere (here,
                                   # pyitensor.vumps.ground_state and
                                   # pyitensor.vumps_ms.ground_state) and
                                   # always has been; development.md's
                                   # residual-criterion timing table was
                                   # measured at an explicitly-set 6, not
                                   # at this default.
        self.niter = 30         # itensor_version="python": per-micro-step
                                 # Lanczos iteration count -- note
                                 # idmrg.py's _local_two_site_solve always
                                 # runs at least 200 (a validated,
                                 # load-bearing floor, see its own comment),
                                 # so any value <=200 here has no effect;
                                 # only raising it above 200 does anything.
                                 # itensor_version=3: reused as the local
                                 # 2-site solve's Arnoldi Krylov dimension
                                 # (Chain::idmrg_ground_state's krylovdim
                                 # argument).
        self.restarts = 2       # itensor_version=3 only: Arnoldi restart
                                 # count for the local 2-site solve
                                 # (Chain::idmrg_ground_state's restarts
                                 # argument) -- no equivalent knob on the
                                 # "python" backend's Lanczos solve.
        self.noise = 1e-4       # gs_method="idmrg" only: White density-matrix
                                 # noise, applied ONLY while the growing
                                 # state is still a product state (plus a
                                 # short tail), so an already-entangled model
                                 # never sees it and is unaffected. Exists
                                 # because a product state is an EXACT fixed
                                 # point of the growth loop that no amount of
                                 # solver refinement escapes -- see
                                 # pyitensor.idmrg._noise_perturbed_split and
                                 # docs/known_issue_idmrg_product_state_
                                 # collapse.md. 0 disables it entirely (and
                                 # restores the pre-fix numerics exactly).
        self.noise_iters = 40   # cap on how many macro-iterations may carry
                                 # noise, so a model whose ground state
                                 # genuinely IS a product state (a polarized
                                 # chain) stops re-arming it and still ends
                                 # on a clean, unperturbed tail.
        self.verbose = False

        self.hamiltonian = None  # user-facing MultiOperator (L/C/R indices)
        self._h_intra = None
        self._h_inter = None
        self._non_hermitian = False  # of the Hamiltonian, by set_hamiltonian
        self._evolved_state = None   # the pyitensor.itebd.State of a
                                     # non-Hermitian one
        self._reach_cells = 0   # set by set_hamiltonian; see there
        self._result = None      # pyitensor.idmrg.IDMRGResult once converged
                                  # (itensor_version="python", gs_method=
                                  # "idmrg" only -- itensor_version=3 keeps
                                  # the equivalent state inside its own C++
                                  # Chain instead, see self._session3 below,
                                  # and supports vev/correlator from it just
                                  # the same)
        self._vumps_result = None  # pyitensor.vumps.VUMPSResult once
                                    # converged (itensor_version="python",
                                    # gs_method="vumps" only -- v3's own
                                    # gs_method="vumps" result lives inside
                                    # self._session3 instead, see below)
        self.e0 = None           # converged ground-state energy per site
        self.converged = None
        self.eta = None          # norm diagnostic of a state produced by
                                  # apply_operator/summps (the dominant
                                  # self-overlap transfer eigenvalue of the
                                  # grown cell before it is renormalized, 1
                                  # for a unitary operator); None on a chain
                                  # whose state is a solved ground state
        self._state_origin = None  # None for a solved ground state; the
                                    # name of the method (apply_operator,
                                    # summps) that produced the stored
                                    # state otherwise -- such a state is
                                    # not an eigenstate, so gs_energy and
                                    # every method that reads the solver's
                                    # own environments refuse it, see
                                    # _require_ground_state
        self._branches = {}  # of the stored state, see _state_branches
        self._cell_asymmetry = None  # gs_method="idmrg", n_uc=1 only:
                                      # (L1 distance, S_0, S_1) between the
                                      # Schmidt spectra of the two bonds of
                                      # the extracted two-site cell, see
                                      # _measure_cell_asymmetry
        self._thermal_state = None   # (key, pyitensor.itebd.State) of the
                                      # last temperature, _itebd_thermal
        self._period_twin = None     # the solved chain on a longer cell, see
                                      # _solve_over_the_period
        self._is_twin = False        # this chain is such a longer cell
        self._excitation_env = None  # pyitensor.idmrg_excitations.
                                      # ExcitationEnvironment, lazily built by
                                      # excitation_energies/excitation_gap and
                                      # cached across repeated calls (e.g. a
                                      # dispersion/gap k-scan) -- invalidated
                                      # in set_hamiltonian exactly like
                                      # self._result already is.
        self._session3 = None    # itensor_version=3 only: the mpscpp3
                                  # Chain instance gs_energy() last ran a
                                  # ground-state method on, kept alive so
                                  # every observable can reuse its private
                                  # snapshots -- after idmrg_ground_state:
                                  # the converged environments
                                  # (td_dynamical_correlator), the
                                  # gauge-consistent unit cell (vev/
                                  # correlator) and the final local
                                  # superblock (local_excitation_gap);
                                  # after vumps_ground_state: the
                                  # mixed-gauge state (vev/correlator/
                                  # excitation_energies). None of these is
                                  # exposed to Python directly -- see
                                  # chain_session.h's own comments -- so a
                                  # *fresh* Chain() has none of them, and
                                  # re-running gs_energy() on a new
                                  # instance would silently lose them.
        self._solve_key = None   # the settings the stored state was solved
                                  # with (_solve_settings at the end of
                                  # gs_energy); _stored_state_holds compares
                                  # it against the current ones
        self._h_token = 0        # bumped by set_hamiltonian: the
                                  # Hamiltonian's part of that key, an
                                  # integer so it survives copy/deepcopy/
                                  # pickle (an id() would not)
        self._session3_has_vumps = False  # itensor_version=3 only: whether
                                           # self._session3 last ran
                                           # vumps_ground_state (True) or
                                           # idmrg_ground_state (False) --
                                           # excitation_energies' own v3
                                           # branch needs this (not just
                                           # "is self._session3 None") to
                                           # correctly rerun gs_energy() if
                                           # gs_method was switched to
                                           # "vumps" after an earlier
                                           # gs_method="idmrg" run already
                                           # populated self._session3 --
                                           # mirrors self._vumps_result's
                                           # own None-sentinel role for the
                                           # "python" backend above.

    def get_operator(self, name, i, group="C"):
        """A bare, symbolic 1-site MultiOperator for `name` at site `i`
        (0..n_uc-1) of cell-group `group` -- mirrors
        Many_Body_Chain.get_operator's `multioperator.obj2MO([[name,i]])`,
        just with the cell offset applied to the site index first.

        `group` is 'L', 'C' or 'R' (the previous, central and next cell,
        the three the flat SxL/SxC/SxR attribute lists cover), or an
        integer cell offset for anything further out: -1, 0 and 1 are
        exactly 'L', 'C' and 'R', and `group=2` reaches the cell after the
        next one. That integer form is how a coupling longer-ranged than
        one unit cell is written -- `SzC[0]*ic.get_operator("Sz",0,group=2)`
        is a next-nearest-cell bond -- and it is supported by
        `set_hamiltonian` and by BOTH ground-state methods, at any finite
        reach: `gs_method="vumps"` routes such a Hamiltonian to the
        sequential multi-site solver (see `pyitensor/vumps.py`'s own
        dispatch) and `gs_method="idmrg"`'s growth loop consumes whatever
        automaton `_build_periodic_mpo` hands it, which has always carried
        one pending channel per site of a term's reach. The excitation
        ansatz takes any reach too."""
        offsets = {"C": 0, "R": 1, "L": -1}
        if isinstance(group, str):
            try:
                cell = offsets[group]
            except KeyError:
                raise ValueError(
                    "get_operator: group must be 'L', 'C', 'R' or an integer "
                    "cell offset, got {!r}".format(group))
        elif isinstance(group, (int, np.integer)) and not isinstance(group, bool):
            cell = int(group)
        else:
            raise ValueError(
                "get_operator: group must be 'L', 'C', 'R' or an integer "
                "cell offset, got {!r}".format(group))
        if name == "S2" and 2 <= self.site_types[i] <= 6:
            # S(S+1), as Many_Body_Chain.get_operator writes it
            return ((self.site_types[i]**2 - 1)/4.
                    * multioperator.obj2MO([["Id", cell * self.n_uc + i]]))
        return multioperator.obj2MO([[name, cell * self.n_uc + i]])

    def set_hamiltonian(self, h):
        """h: a MultiOperator built from this chain's SxL/SxC/SxR-style
        (or get_operator(...,group=...)-built) operators -- see this
        module's docstring for the validity/canonicalization rules."""
        h = multioperator.obj2MO(h)
        self._h_intra, self._h_inter = _canonicalize_hamiltonian(h, self.n_uc)
        # How far, in unit cells, the longest-ranged term reaches past the
        # cell it is anchored on -- 0 for a purely intra-cell Hamiltonian,
        # 1 for the ordinary nearest-cell case, more for a genuinely
        # long-range one. Read off the canonicalized terms (whose leftmost
        # site is in cell 0 by construction), so it is the same number
        # idmrg._active_channels_at derives its pending-channel count from.
        # `_julia_solves` reads it.
        self._reach_cells = max(
            [0] + [max(site for _name, site in term[1:]) // self.n_uc
                   for term in self._h_inter.op])
        self.hamiltonian = h
        from .pyitensor import itebd
        self._non_hermitian = not itebd.is_hermitian(
            h.op, self._pyitensor_sites(), self.n_uc)
        self._clear_solution()
        self._h_token = getattr(self, "_h_token", 0) + 1

    def _clear_solution(self):
        """Forget the stored state and all that was read from it."""
        self._result = None
        self._vumps_result = None
        self._evolved_state = None
        self._period_twin = None
        self.e0 = None
        self.converged = None
        self.eta = None
        self._state_origin = None
        self._cell_asymmetry = None
        self._branches = {}
        self._excitation_env = None
        self._session3 = None
        self._session3_has_vumps = False
        self._solve_key = None

    @property
    def gs_method(self):
        """The ground-state solver, "vumps" or "idmrg" (see the class)."""
        return self._gs_method

    @gs_method.setter
    def gs_method(self, name):
        if name == "idmrg" and self.n_uc > 2:
            warnings.warn(
                "gs_method=\"idmrg\" covers a unit cell of 1 or 2 sites "
                "(got {}): gs_method=\"vumps\" is used, which takes any "
                "cell".format(self.n_uc), RuntimeWarning, stacklevel=2)
            name = "vumps"
        self._gs_method = name

    def _with_vumps(self, caller):
        """This chain, or under gs_method="idmrg" an internal copy of it
        that is solved by VUMPS, with a warning. The copy is kept as long as
        the settings do not change."""
        if self.gs_method != "idmrg":
            return self
        self._require_ground_state(caller)
        warnings.warn(
            "Infinite chain {}: the excitation ansatz needs the state of "
            "gs_method=\"vumps\", and the chain is solved again with it "
            "(gs_method is \"idmrg\")".format(caller), RuntimeWarning,
            stacklevel=3)
        key = self._solve_settings() + (self.vumps_nrestarts,)
        if self._vumps_twin is None or self._vumps_twin[0] != key:
            import copy
            twin = copy.copy(self)
            twin._gs_method = "vumps"
            twin._vumps_twin = twin._thermal_state = None
            twin._clear_solution()
            self._vumps_twin = (key, twin)
        return self._vumps_twin[1]

    def _solve_settings(self):
        """The settings the ground-state solve of this backend and
        gs_method reads, exactly the arguments gs_energy passes to it, plus
        the backend, the gs_method and the Hamiltonian. `verbose` is left
        out (it changes no number), and so is `cutoff` on VUMPS, which
        does not read it."""
        v, m = self.itensor_version, self.gs_method
        if self._non_hermitian:
            return ("imaginary time", self._h_token, self.maxm, self.cutoff,
                    self.maxiter, self.etol)
        key = (v, m, getattr(self, "_h_token", 0))
        if m == "idmrg":
            key += (self.maxm, self.cutoff, self.maxiter, self.etol,
                    self.niter, self.noise, self.noise_iters)
            if v == 3:
                key += (self.restarts,)
        elif v == 3:
            key += (self.maxm, self.etol, self.maxiter, self.vumps_nrestarts,
                    max(self.niter, 2))
        else:
            key += (self.maxm, self.etol, self.maxiter, self.niter,
                    self.vumps_nrestarts)
        return key

    def _has_stored_state(self):
        """Whether a state for the current backend and gs_method is
        stored, whatever settings it was solved with."""
        v, m = self._engine, self.gs_method
        if self._non_hermitian:
            return self._evolved_state is not None
        if v == "python":
            if m == "idmrg":
                return self._result is not None
            if m == "vumps":
                return self._vumps_result is not None
            return False
        if v == 3 and m in ("idmrg", "vumps"):
            return (self._session3 is not None
                    and self._session3_has_vumps == (m == "vumps"))
        return False

    def _stored_state_holds(self):
        """The one condition under which a reader uses the stored state
        instead of solving again, the infinite-chain counterpart of
        groundstate.stored_answer_holds: a state for this backend and
        gs_method is stored, and the settings it was solved with
        (_solve_settings) are the current ones. A state from
        apply_operator/summps (`_state_origin`) depends on no setting and
        always holds, since gs_energy refuses it; so does a state put in
        by hand with no key."""
        if not self._has_stored_state():
            return False
        if self._state_origin is not None or self._solve_key is None:
            return True
        return self._solve_key == self._solve_settings()

    def _ensure_ground_state(self):
        """Solve the ground state unless the stored one holds."""
        if not self._stored_state_holds():
            self.gs_energy()

    @property
    def _engine(self):
        """Where the stored state lives and which readers take it: 3 for the
        compiled session, "python" for the arrays of pyitensor. julia_live
        hands its state over as a pyitensor VUMPSResult
        (mpsjulialive/vumps.py), so every reader of "python" runs on it."""
        v = self.itensor_version
        return "python" if v == "julia_live" else v

    def _julia_solves(self):
        """Whether the VUMPS of mpsjulialive/vumps.jl takes this chain."""
        return (self.itensor_version == "julia_live"
                and self.gs_method == "vumps" and self.n_uc <= 2
                and self._reach_cells <= 1)

    def gs_energy(self):
        """Run the ground-state solver (self.maxiter iterations/macro-
        iterations at most) and return the ground-state energy *per site*
        -- the physically meaningful observable for an infinite system (a
        total energy would be unboundedly large).

        For a non-Hermitian H it is the complex energy per site of the right
        eigenstate with the lowest real part, by an evolution in imaginary
        time from a random state (pyitensor/itebd.py's `lowest_state`), on
        "python" and v3 and whatever `gs_method`. It takes at most
        20*maxiter steps. The static readers and `evolve_and_measure` read
        this state, with averages <R|O|R>.

        itensor_version="python" dispatches on `self.gs_method`:
        "vumps" (the default) runs pyitensor/vumps.py's direct fixed-bond-
        dimension solver (see its own module docstring for the algorithm
        -- in particular, its `.converged` diagnostic and general
        robustness at larger D are both less battle-tested than
        idmrg_ground_state's, a real tradeoff for defaulting to it, see
        that module's own "Convergence robustness" section), keeping the
        resulting VUMPSResult in self._vumps_result; "idmrg" instead runs
        pyitensor/idmrg.py's own growing algorithm and keeps the resulting
        IDMRGResult in self._result for vev/correlator to reuse (see those
        methods). vev/correlator
        support BOTH gs_method values here, computed directly from AC/AR
        for "vumps" (no per-sublattice U_list needed, see vev's own
        docstring). itensor_version=3 now ALSO dispatches on
        `self.gs_method`, mirroring the "python" backend: "vumps" (default)
        calls the compiled mpscpp3 backend's Chain::vumps_ground_state
        (C++ port of pyitensor/vumps.py -- see mpscpp3/chain_session.h's
        own doc comment at that method for the algorithm/scope, including
        the one simplification it takes relative to pyitensor's own
        driver); "idmrg" calls Chain::idmrg_ground_state instead. Both
        support vev/correlator on this backend -- "vumps" via
        Chain::vumps_onsite_expectation/vumps_two_point_correlator (a C++
        port of pyitensor/vumps.py's own AC/AR-based formula), "idmrg" via
        Chain::idmrg_onsite_expectation/idmrg_two_point_correlator (a C++
        port of pyitensor/idmrg.py's own transfer-matrix machinery over
        the gauge-consistent unit cell) -- see vev's own docstring for the
        full support matrix. self._result/self._vumps_result are both left
        None on the itensor_version=3 path either way (they are
        "python"-backend-only caches): everything the v3 backend's own
        observables need lives inside the C++ Chain, as private snapshots
        set by whichever ground-state method ran. self._session3 is
        therefore kept alive either way, for every reader."""
        if self._h_intra is None:
            raise RuntimeError(
                "Infinite_Many_Body_Chain.gs_energy called before set_hamiltonian")
        self._require_ground_state("gs_energy")
        if self.gs_method == "idmrg":
            # before either backend, so that both refuse alike
            if self.maxiter < 2:
                raise ValueError(
                    "Infinite_Many_Body_Chain.gs_energy: gs_method=\"idmrg\" "
                    "needs maxiter >= 2, since the energy density is a "
                    "difference between two iterations (got {})".format(
                        self.maxiter))
        self._excitation_env = None  # about to rebuild self._result; see __init__'s own comment
        self._cell_asymmetry = None
        self._branches = {}
        self._period_twin = None
        if self._non_hermitian:
            return self._solve_non_hermitian()
        if self.itensor_version == "julia_live" and not self._julia_solves():
            warnings.warn(
                "Infinite chain gs_energy: the VUMPS of itensor_version="
                "\"julia_live\" takes gs_method=\"vumps\", cells of 1 or 2 "
                "sites and couplings to the next cell. The solver of "
                "itensor_version=\"python\" is used for gs_method={!r}, "
                "n_uc={} and a reach of {} cells".format(
                    self.gs_method, self.n_uc, self._reach_cells),
                RuntimeWarning, stacklevel=2)
        if self._engine == "python" and self.gs_method == "idmrg":
            from .pyitensor import idmrg
            self._result = idmrg.idmrg_ground_state(
                self.site_types, self._h_intra.op, self._h_inter.op, self.n_uc,
                maxm=self.maxm, cutoff=self.cutoff, maxiter=self.maxiter,
                etol=self.etol, niter=self.niter, verbose=self.verbose,
                noise=self.noise, noise_iters=self.noise_iters)
            self._vumps_result = None
            self.e0 = self._result.e0
            self.converged = self._result.converged
        elif self._engine == "python" and self.gs_method == "vumps":
            if self._julia_solves():
                from .mpsjulialive import vumps
            else:
                from .pyitensor import vumps
            self._vumps_result = vumps.vumps_ground_state(
                self.site_types, self._h_intra.op, self._h_inter.op, self.n_uc,
                D=self.maxm, tol=self.etol, maxiter=self.maxiter,
                niter_lanczos=self.niter, nrestarts=self.vumps_nrestarts,
                verbose=self.verbose)
            self._result = None
            self.e0 = self._vumps_result.e0
            self.converged = self._vumps_result.converged
            self._gauge_mismatch = self._vumps_result.gauge_mismatch
        elif self._engine == "python":
            raise NotImplementedError(
                "Infinite_Many_Body_Chain.gs_energy: gs_method={!r} is not "
                "implemented -- only \"idmrg\" and \"vumps\" are supported "
                "for itensor_version=\"python\"".format(self.gs_method))
        elif self.itensor_version == 3 and self.gs_method == "idmrg":
            chain = self._make_cpp_chain()
            # jordan_wigner_transform=False: the C++ backend threads the
            # Jordan-Wigner string itself (Chain::idmrg_classify_terms, a
            # port of pyitensor/idmrg.py's _term_site_matrices), locally
            # between each term's own two endpoints, exactly like the
            # itensor_version="python" branches above -- see
            # MultiOperator.to_terms' own docstring for why the finite-chain
            # transform is wrong here.
            terms_intra = self._h_intra.to_terms(jordan_wigner_transform=False)
            terms_inter = self._h_inter.to_terms(jordan_wigner_transform=False)
            density, converged, _niter_done = chain.idmrg_ground_state(
                terms_intra, terms_inter, self.maxm, self.cutoff,
                self.maxiter, self.etol, self.niter, self.restarts,
                self.noise, self.noise_iters)
            self._session3 = chain  # kept alive for td_dynamical_correlator -- see __init__'s own comment
            self._session3_has_vumps = False
            self._result = None
            self._vumps_result = None
            self.e0 = density
            self.converged = converged
        elif self.itensor_version == 3 and self.gs_method == "vumps":
            chain = self._make_cpp_chain()
            # jordan_wigner_transform=False -- see the "idmrg" branch above
            # (vumps_ground_state classifies its terms with the very same
            # Chain::idmrg_classify_terms).
            terms_intra = self._h_intra.to_terms(jordan_wigner_transform=False)
            terms_inter = self._h_inter.to_terms(jordan_wigner_transform=False)
            # self.niter feeds the H_AC/H_C Krylov solves here exactly as
            # it does pyitensor.vumps.vumps_ground_state's own
            # niter_lanczos; it only bites once those solves are big enough
            # to go matrix-free (Chain::vx_dense_eig_max_).
            e0, converged, _niter_done, gauge_mismatch = chain.vumps_ground_state(
                terms_intra, terms_inter, self.maxm, self.etol, self.maxiter,
                self.vumps_nrestarts, max(self.niter, 2))
            self._session3 = chain  # kept alive for excitation_energies/excitation_gap
            self._session3_has_vumps = True
            self._result = None
            self._vumps_result = None
            self.e0 = e0
            self.converged = converged
            self._gauge_mismatch = gauge_mismatch
        else:  # itensor_version == 3, unknown gs_method
            raise NotImplementedError(
                "Infinite_Many_Body_Chain.gs_energy: gs_method={!r} is not "
                "implemented -- only \"idmrg\" and \"vumps\" are supported "
                "for itensor_version=3".format(self.gs_method))
        # stored before any warning, so a warning raised as an error does
        # not leave a state without its key
        self._solve_key = self._solve_settings()
        if self.gs_method == "idmrg" and self.n_uc == 1:
            self._measure_cell_asymmetry()
        if (self.gs_method == "vumps" and not self.converged
                and not self._is_twin): # a longer cell is tried only once
            self._solve_over_the_period()
        if self._cell_is_dimerized():
            self._warn_dimerized_cell("gs_energy")
        elif not self.converged:
            self._warn_not_converged()
        return self.e0

    # The state of a longer cell is taken for one that did not converge when
    # its energy per site is not higher than this, in units of the largest
    # coefficient of H.
    _SAME_ENERGY = 1e-6

    # No longer cell is tried when its grouped tensor has more entries than this
    _LARGEST_TWIN = 2**24

    def _solve_over_the_period(self, store=True):
        """When VUMPS did not converge, and its state goes through a cycle of m
        cells (an antiferromagnet on a one-site cell), solve the chain with m
        cells as one. No uniform state with a single C is a fixed point on the
        short cell: C holds the states of the cycle with weights that change
        in every iteration, and each has only a part of maxm. When the longer
        cell converges, to the same energy or a lower one, which the superposition
        of its translates has on the short cell too, the stored state becomes the
        superposition of its m translates (pyitensor.branches.translates),
        and `_period_twin` keeps the chain on the longer cell for the readers
        that need one ordered state.

        VUMPS can also stop far from any fixed point, where the state shows no
        cycle, and two cells are tried then. The longer cell is taken only when
        the translation by one cell gives another state there, also when the
        fermion parity exchanges the two: a topological superconductor with a
        positive hopping has two such states that alternate from site to site.

        With `store=False`, for a reader, only `_period_twin` is set: a reader
        does not change the energy and the averages of the stored state."""
        try:
            m = self._state_period() // self.n_uc
        except (RuntimeError, ValueError, np.linalg.LinAlgError):
            m = 1
        if m < 2:
            if self._gauge_mismatch is None or self._gauge_mismatch < 0.1:
                return
            m = 2
        sites = self._pyitensor_sites()
        d = math.prod(sites.dim(p + 1) for p in range(self.n_uc))
        if self.maxm**2 * d**m > self._LARGEST_TWIN:
            return
        twin = Infinite_Many_Body_Chain(self.site_types * m,
                                        itensor_version=self.itensor_version)
        twin._is_twin = True
        for name in ("maxm", "cutoff", "maxiter", "etol", "vumps_nrestarts",
                     "niter", "verbose"):
            setattr(twin, name, getattr(self, name))
        h = multioperator.obj2MO(self.hamiltonian)
        twin.set_hamiltonian(_wrap_terms(
            [t for j in range(m) for t in _shift_terms(h.op, j * self.n_uc)],
            "h_cells"))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            e0 = twin.gs_energy()
        if (not (twin.converged or twin._gauge_mismatch < 1e-3)
                or twin._is_superposed()
                or e0 - self.e0 > self._SAME_ENERGY * _largest(h.op)):
            return
        from .pyitensor import branches, itebd, vumps
        long = twin._python_state("gs_energy")
        dims = [long.sites_uc.dim(p + 1) for p in range(twin.n_uc)]
        sites = itebd.split_cell(np.asarray(long.AL), dims)
        cells = []
        for j in range(0, twin.n_uc, self.n_uc):
            A = sites[j]
            for B in sites[j + 1:j + self.n_uc]:
                A = np.tensordot(A, B, axes=([2], [0])).reshape(
                    A.shape[0], -1, B.shape[2])
            cells.append(A)
        here, there = (branches.Cell(x, long.C @ long.C.conj().T)
                       for x in (cells, cells[1:] + cells[:1]))
        if branches.same_state(here, there, None, max(
                branches.SAME, 100 * twin._gauge_mismatch**2)):
            return
        self._period_twin = twin
        if not store:
            warnings.warn(
                "Infinite chain: the state at maxm={} is a superposition of {} "
                "states that a translation by one cell exchanges. The "
                "excitations and the window are those of one of them, solved on "
                "a cell {} times as long, whose energy per site is {:.8g}, "
                "against {:.8g} of the stored state.".format(
                    self.maxm, m, m, e0, self.e0), RuntimeWarning,
                stacklevel=4)
            return
        AL, AR, C = branches.translates(cells, long.C)
        args = (self._pyitensor_sites(), self.n_uc, C.shape[0], AL.shape[1],
                AL, AR, C)
        if self.itensor_version == 3:
            self._session3 = self._v3_session_with(_V3Uniform(*args, 1.0))
        else:
            W = getattr(self._vumps_result, "W", None)  # H on this cell
            self._vumps_result = vumps.UniformMPS(
                *args, np.tensordot(AL, C, axes=([2], [0])), 1.0)
            self._vumps_result.W = W
        self._branches = {}
        self.e0, self.converged = e0, twin.converged
        self._gauge_mismatch = twin._gauge_mismatch
        warnings.warn(
            "Infinite chain gs_energy: the state at maxm={} repeats only after "
            "{} cells (for instance a Neel state on a one-site cell, a "
            "topological superconductor with a positive hopping, or a "
            "gapless chain, whose order vanishes with maxm), so it was "
            "solved on a cell {} times as long. The stored state is the "
            "superposition of its {} translates, and an average is the mean "
            "over them.".format(self.maxm, m, m, m), RuntimeWarning,
            stacklevel=3)

    def _solve_non_hermitian(self):
        """`gs_energy` of a non-Hermitian H"""
        from .pyitensor import itebd
        couplings = itebd.Couplings(self.hamiltonian.op,
                                    self._pyitensor_sites(), self.n_uc)
        state, e0, change, done = itebd.lowest_state(
            couplings, self.maxm, self.cutoff, self.etol, 20 * self.maxiter)
        state.blocks.period = state.blocks.n_sites  # an order can fill it
        self._evolved_state = state
        self.e0, self.converged = complex(e0), done
        self._solve_key = self._solve_settings()
        if not done:
            warnings.warn(
                "Infinite chain gs_energy: the evolution in imaginary time under "
                "the non-Hermitian Hamiltonian did not settle within {} "
                "steps (the energy moves by {:.1e} at the end): raise maxiter. Two "
                "states with the same real part of the energy never "
                "settle.".format(20 * self.maxiter, change),
                RuntimeWarning, stacklevel=3)
        elif state.discarded > QUENCH_DISCARDED:
            warnings.warn(
                "Infinite chain gs_energy: maxm={} drops a weight of {:.1e} in "
                "each step of the evolution in imaginary time: raise maxm"
                .format(self.maxm, state.discarded),
                RuntimeWarning, stacklevel=3)
        return self.e0

    # Above this L1 distance between the sorted Schmidt spectra of the two
    # bonds of the n_uc=1 iDMRG cell, the state is not translation
    # invariant. Measured (2026-10-15, maxm=16 unless noted): S=1/2
    # Heisenberg 0.84/0.78/0.73 at maxm=8/16/32 and the XX chain 0.39,
    # both dimerized; critical TFIM 3.4e-7, TFIM at g=1.5 4.8e-9, AKLT
    # 1.3e-7 and the S=1 Heisenberg chain 3.4e-4, all uniform. The
    # distance lies in [0, 2] and has no scale of its own.
    _CELL_ASYMMETRY_TOL = 1e-2

    def _measure_cell_asymmetry(self):
        """Compare the Schmidt spectra of the two bonds of the two-site
        cell that `gs_method="idmrg"` extracts on n_uc=1 (both backends,
        `pyitensor.idmrg.cell_bond_weights`/`Chain::idmrg_cell_bond_weights`).
        A translation-invariant state has the same spectrum on both.

        This is the check for what the 2026-10-15 audit found on the S=1/2
        Heisenberg chain: the growing chain's own central bond alternates
        between a strong and a weak bond from one micro-step to the next
        (-0.4721 and -0.4140 for 3<Sz Sz> at maxm=16), so the iDMRG fixed
        point at finite maxm is dimerized, the density alternates between
        macro-iterations and never meets etol, and a one-site observable
        reads only one of the two inequivalent bonds. The extraction itself
        is exact: the cell reproduces the growing chain's two bonds, AKLT
        and Majumdar-Ghosh give exact correlators, and on n_uc=2 the mean
        bond energy of the cell equals the energy density to the
        truncation error."""
        self._cell_asymmetry = None
        self._branches = {}
        try:
            if self._engine == "python":
                from .pyitensor import idmrg
                if self._result is None or self._result.cell_list is None:
                    return
                weights = idmrg.cell_bond_weights(self._result)
            else:
                weights = [np.asarray(w) for w in
                           self._session3.idmrg_cell_bond_weights()]
        except RuntimeError:
            return
        if len(weights) != 2:
            return
        n = max(len(w) for w in weights)
        a, b = (np.concatenate([w, np.zeros(n - len(w))]) for w in weights)

        def entropy(w):
            w = w[w > 1e-16]
            return float(-np.sum(w * np.log(w)))
        self._cell_asymmetry = (float(np.abs(a - b).sum()),
                                entropy(a), entropy(b))

    def _cell_is_dimerized(self):
        return (self._cell_asymmetry is not None
                and self._cell_asymmetry[0] > self._CELL_ASYMMETRY_TOL)

    def _warn_dimerized_cell(self, caller):
        """Warn that the n_uc=1 iDMRG state is not translation invariant,
        so a one-site observable reads one of two inequivalent bonds."""
        dist, s0, s1 = self._cell_asymmetry
        msg = ("Infinite chain {}: gs_method=\"idmrg\" on n_uc=1 at "
               "maxm={} ended on a state that is not translation "
               "invariant: the two bonds of its two-site cell have "
               "entanglement entropies {:.4f} and {:.4f} (Schmidt spectra "
               "{:.2e} apart). This is a dimerized state, which iDMRG can "
               "reach on a gapless chain at finite maxm; the dimerization "
               "decreases as maxm grows.".format(
                   caller, self.maxm, s0, s1, dist))
        if caller == "gs_energy" and not self.converged:
            msg += (" The energy density is the mean over the two bonds, "
                    "but it alternates between macro-iterations, so "
                    "converged=False.")
        msg += (" vev and correlator on n_uc=1 read only the first bond of "
                "the cell. Use n_uc=2 to see both bonds and their mean.")
        warnings.warn(msg, RuntimeWarning, stacklevel=3)

    def _warn_sublattice_order(self, caller, *opnames):
        """Warn when the two sites of the n_uc=1 iDMRG cell have different
        expectation values of an operator (a Neel state), which the
        Schmidt spectra of the bonds do not show. vev and correlator read
        from the first site."""
        if self._cell_asymmetry is None or self._cell_is_dimerized():
            return # not the two-site cell of n_uc=1, or warned already
        # a pair can have equal averages on both sites and still differ, as
        # Sm and Sp in a Neel state, so the local densities are read too
        code = self.site_types[0]
        densities = {0: ("N",), 1: ("Nup", "Ndn")}.get(
            code, ("Sx", "Sy", "Sz") if 2 <= code <= 6 else ())
        if caller == "vev": densities = ()
        for name in dict.fromkeys(opnames + densities):
            if is_fermionic(name): # zero by parity
                continue
            if self._engine == "python":
                from .pyitensor import idmrg
                a, b = (complex(idmrg.onsite_expectation(self._result, name,
                                                         p)) for p in (0, 1))
            else:
                a, b = (complex(self._session3.idmrg_onsite_expectation(
                    name, p)) for p in (0, 1))
            if abs(a - b) > self._CELL_ASYMMETRY_TOL:
                warnings.warn(
                    "Infinite chain {}: gs_method=\"idmrg\" on n_uc=1 ended "
                    "on a state with two inequivalent sites, <{}> = {:.4g} "
                    "and {:.4g} (for instance a Neel state). Only the first "
                    "one is read. Use n_uc=2 to see both.".format(
                        caller, name, a.real, b.real),
                    RuntimeWarning, stacklevel=3)
                return

    def _warn_unconverged_vumps_state(self, caller):
        """Warn that an observable is being read off a VUMPS state that
        did not converge. A gauge mismatch of order one means AC, C, AL and
        AR do not describe one uniform MPS, so the energy can look right
        while correlators do not: on the S=1/2 Heisenberg chain at n_uc=1,
        maxm=16 (2026-10-15 audit) both backends gave e0=-0.44284628 while
        the nearest-neighbour bond read -0.391 on itensor_version=3 and
        -0.467 on "python", with <Sz> nonzero. A warning rather than a
        refusal, matching gs_energy, since a small mismatch is just a state
        that needs more iterations."""
        if self.gs_method != "vumps" or self.converged is not False:
            return
        mismatch = getattr(self, "_gauge_mismatch", None)
        mm = (" (gauge mismatch {:.1e}, etol {:.0e})".format(
            float(mismatch), self.etol) if mismatch is not None else "")
        warnings.warn(
            "Infinite chain {}: the VUMPS ground state did not converge{}, "
            "so this observable is read off a state that is not a "
            "consistent uniform MPS. A mismatch of order one can make "
            "correlators wrong even when the energy looks right, unless "
            "maxm is only larger than the state needs (a product state at "
            "maxm>1); see the gs_energy warning for the causes (use n_uc=2 for a "
            "dimerized or Neel state, or raise maxiter).".format(caller, mm),
            RuntimeWarning, stacklevel=3)

    def _warn_not_converged(self):
        """Say, every time, that the energy just returned is not that of a
        converged state. A J1-J2 chain at J2=0.4 on a one-site cell gave
        +0.006, -0.001, +0.154 and -0.050 at maxm=4 on "python" VUMPS
        (about -0.380 converged on a two-site cell) with nothing but
        `converged=False` to tell them apart from a result: its ground
        state is dimerized, so no uniform state of a one-site cell is a
        fixed point, the gauge mismatch stays of order one and the
        iteration wanders."""
        msg = ("Infinite chain gs_energy: gs_method={!r} did not converge "
               "within maxiter={} at maxm={}".format(
                   self.gs_method, self.maxiter, self.maxm))
        if self.gs_method == "vumps":
            mismatch = getattr(self, "_gauge_mismatch", None)
            if mismatch is not None:
                msg += " (gauge mismatch {:.1e}, etol {:.0e})".format(
                    float(mismatch), self.etol)
            msg += (", so the energy is that of an unconverged state. A "
                    "mismatch of order one has two causes. Either no uniform "
                    "state of this unit cell is a fixed point, because the "
                    "ground state breaks the translation symmetry of the "
                    "cell (dimerized or Neel order on n_uc=1, or a "
                    "topological superconductor whose state changes sign "
                    "from cell to cell): then the energy is not a result, "
                    "use a cell twice as long. "
                    "Or maxm is larger than the state needs (a product "
                    "state at maxm>1): then the energy can still be exact, "
                    "compare a smaller maxm. A small mismatch means the "
                    "state is close: raise maxiter.")
        else:
            msg += (". For a gapless model the energy can already be "
                    "accurate; compare a larger maxiter or maxm.")
        warnings.warn(msg, RuntimeWarning, stacklevel=3)

    def _make_cpp_chain(self):
        """A fresh mpscpp3 Chain for this unit cell -- shared setup
        (backend-availability check + verbosity) for gs_energy's own
        itensor_version=3 branches (gs_method="idmrg"/"vumps")."""
        from . import cppext
        backend = cppext.get_backend(3)
        if backend is None:
            raise RuntimeError(
                "Infinite_Many_Body_Chain.gs_energy: itensor_version=3 "
                "requested but the mpscpp3 (ITensor v3) extension is "
                "not compiled -- run install.py --itensor-version=3 "
                "first, or use itensor_version=\"python\" instead")
        chain = backend.Chain(self.site_types)
        chain.set_verbose(self.verbose)
        return chain

    def vev(self, opname, p=None, group="C", T=0.):
        """<opname> at site p, or the average of an operator, at temperature
        T.

        vev(op) with a MultiOperator, a sum of terms on the operators of the
        chain, each on any number of sites (the current of a bond, a
        three-spin product, the Hamiltonian itself), is <op>. T > 0 gives
        the thermal average of the infinite chain, grand canonical with the
        chemical potential that H contains, by a purified state cooled in
        imaginary time (`_itebd_thermal`) at the bond dimension maxm. Both
        run on itensor_version="python" and 3 with either gs_method.

        The rest is on vev(opname, p) at T=0,
        <opname> at site p (0..n_uc-1) of cell-group `group` -- by
        translational invariance this is identical for every group, `group`
        is accepted purely so callers can write whichever reads most
        naturally (SxL/SxC/SxR all describe the same infinite chain).

        On "python" (and "julia_live", whose state is read the same way)
        and 3, all four (backend, gs_method) combinations are supported:
        gs_method="idmrg" dispatches to pyitensor.idmrg.onsite_expectation
        for itensor_version="python" and to
        Chain::idmrg_onsite_expectation for itensor_version=3;
        gs_method="vumps" to pyitensor.vumps.onsite_expectation and
        Chain::vumps_onsite_expectation respectively (via VUMPSResult's
        mixed-gauge AC directly -- see those functions' own docstrings).

        gs_method="idmrg"'s static observables tile the gauge-consistent
        unit cell extracted from a single micro-step's theta
        (pyitensor/idmrg.py's `_theta_cell` / IDMRGResult.cell_list, and
        Chain::idmrg_theta_cell on the C++ side), NOT the raw per-
        micro-step per-sublattice factors. Tiling those -- which is what
        this did before that extraction existed -- put <Sz> at -0.13
        against an exact 0 and <Sz(0)Sz(1)> at +0.028 against an exact
        -0.101 (the wrong sign) on the XX chain; it now reproduces both to
        the bond dimension's own truncation error.

        A fermionic operator (C, Cdag, Cup, ...) has the average 0 on every
        backend, since H conserves the fermion parity. In a topological
        phase the MPS is one of the two ordered states of the spin
        language, and its matrix element of C is that order parameter and
        no average of the fermions."""
        if group not in ("L", "C", "R"):
            raise ValueError("vev: group must be 'L', 'C' or 'R', got {!r}".format(group))
        if not isinstance(opname, str):
            if p is not None:
                raise ValueError("vev: an operator already names its sites, "
                                 "so p= is not read")
            return self._average(opname, T=T)
        if p is None:
            raise ValueError("vev: give the site p of the cell")
        if not (0 <= p < self.n_uc):
            raise ValueError("vev: p must be in 0..{} (n_uc-1), got {!r}".format(
                self.n_uc - 1, p))
        if is_fermionic(opname): # zero by parity, once the site has it
            self._ensure_ground_state()
            self._pyitensor_sites().site_type(p + 1).matrix(opname)
            return 0j
        if T != 0 or self._non_hermitian:
            return self._average(self.get_operator(opname, p), T=T)
        if self._engine == "python" and self.gs_method == "idmrg":
            self._ensure_ground_state()
            if self._cell_is_dimerized():
                self._warn_dimerized_cell("vev")
            self._warn_sublattice_order("vev", opname)
            self._warn_superposition("vev")
            from .pyitensor import idmrg
            return idmrg.onsite_expectation(self._result, opname, p)
        if self.gs_method == "vumps" and self._is_superposed():
            return self._average(self.get_operator(opname, p))
        if self._engine == "python" and self.gs_method == "vumps":
            self._ensure_ground_state()
            self._warn_unconverged_vumps_state("vev")
            from .pyitensor import vumps
            return vumps.onsite_expectation(self._vumps_result, opname, p)
        if self.itensor_version == 3 and self.gs_method == "vumps":
            self._ensure_ground_state()
            self._warn_unconverged_vumps_state("vev")
            # Which of the two snapshots the run left behind (grouped, or
            # the per-site one the sequential solver keeps) is the C++
            # side's own dispatch decision, so it picks the reader too --
            # this used to test `n_uc > 2` here, which is only half of
            # that rule and sent a reach>1 chain on a short cell to the
            # grouped reader that had nothing to read.
            return self._session3.vumps_onsite_expectation(opname, p)
        if self.itensor_version == 3 and self.gs_method == "idmrg":
            self._ensure_ground_state()
            if self._cell_is_dimerized():
                self._warn_dimerized_cell("vev")
            self._warn_sublattice_order("vev", opname)
            self._warn_superposition("vev")
            return self._session3.idmrg_onsite_expectation(opname, p)
        raise NotImplementedError(
            "Infinite_Many_Body_Chain.vev: only itensor_version=\"python\" "
            "and itensor_version=3, each with gs_method \"idmrg\" or "
            "\"vumps\", support static correlators -- got "
            "itensor_version={!r}, gs_method={!r}".format(
                self.itensor_version, self.gs_method))

    def correlator(self, opname_i, p_i, opname_j, r, T=0.):
        """<opname_i(site p_i) opname_j(site p_i + r)>, r measured in
        physical sites (r>=0) -- see pyitensor.idmrg.two_point_correlator/
        pyitensor.vumps.two_point_correlator for the r=0 (same-site)
        convention.

        Same backend/gs_method support matrix as vev's own docstring
        (all four combinations of itensor_version in ("python", 3) with
        gs_method in ("idmrg", "vumps")), including its note on which
        tensors gs_method="idmrg" actually tiles.

        Fermionic operators: the Jordan-Wigner string is threaded across
        every site strictly between the two endpoints on every backend, so
        <Cdag_i C_j> here is the physical fermionic correlator, not a
        stringless product of two bare matrices."""
        if not (0 <= p_i < self.n_uc):
            raise ValueError("correlator: p_i must be in 0..{} (n_uc-1), got {!r}".format(
                self.n_uc - 1, p_i))
        if r < 0:
            # Checked here, not only per backend: the pyitensor paths raise
            # ValueError for this themselves, while the C++ ones raise an
            # ITError that pybind11 surfaces as a bare RuntimeError -- so
            # without this the same bad argument produced a different
            # exception type depending on itensor_version.
            raise ValueError(
                "Infinite_Many_Body_Chain.correlator: r must be >= 0 (use r "
                "and swap the operator order for the mirror separation), "
                "got {!r}".format(r))
        if (is_fermionic(opname_i) != is_fermionic(opname_j)):
            # Odd total fermion parity: the Jordan-Wigner string opened by
            # this pair is never closed, so it would have to run to infinity.
            # Such a correlator vanishes identically in any parity-conserving
            # state anyway; the backends reject it themselves (both C++
            # paths via Chain::idmrg_correlator_endpoints' own ITError), so
            # catch it here to give a clear ValueError on every backend.
            raise ValueError(
                "Infinite_Many_Body_Chain.correlator: the operator pair "
                "({!r}, {!r}) has odd total fermion parity -- its "
                "Jordan-Wigner string cannot be closed".format(
                    opname_i, opname_j))
        if (T != 0 or self._non_hermitian
                or (self.gs_method == "vumps" and self._is_superposed())):
            cell, p_j = divmod(p_i + r, self.n_uc)
            return self._average(self.get_operator(opname_i, p_i)
                                 * self.get_operator(opname_j, p_j, group=cell),
                                 T=T, caller="correlator")
        if self._engine == "python" and self.gs_method == "idmrg":
            self._ensure_ground_state()
            if self._cell_is_dimerized():
                self._warn_dimerized_cell("correlator")
            self._warn_sublattice_order("correlator", opname_i, opname_j)
            self._warn_superposition("correlator")
            from .pyitensor import idmrg
            return idmrg.two_point_correlator(self._result, opname_i, p_i, opname_j, r)
        if self._engine == "python" and self.gs_method == "vumps":
            self._ensure_ground_state()
            self._warn_unconverged_vumps_state("correlator")
            from .pyitensor import vumps
            return vumps.two_point_correlator(self._vumps_result, opname_i, p_i, opname_j, r)
        if self.itensor_version == 3 and self.gs_method == "vumps":
            self._ensure_ground_state()
            self._warn_unconverged_vumps_state("correlator")
            # See vev for why the snapshot, not n_uc, picks the reader.
            return self._session3.vumps_two_point_correlator(opname_i, p_i, opname_j, r)
        if self.itensor_version == 3 and self.gs_method == "idmrg":
            self._ensure_ground_state()
            if self._cell_is_dimerized():
                self._warn_dimerized_cell("correlator")
            self._warn_sublattice_order("correlator", opname_i, opname_j)
            self._warn_superposition("correlator")
            return self._session3.idmrg_two_point_correlator(
                opname_i, p_i, opname_j, r)
        raise NotImplementedError(
            "Infinite_Many_Body_Chain.correlator: only itensor_version="
            "\"python\" and itensor_version=3, each with gs_method "
            "\"idmrg\" or \"vumps\", support static correlators -- got "
            "itensor_version={!r}, gs_method={!r}".format(
                self.itensor_version, self.gs_method))

    # -- quenches and thermal states (pyitensor/itebd.py) --

    def evolve_and_measure(self, operator=None, nt=1000, dt=1e-2, h=None,
                           T=0., maxdim=None, cutoff=None, info=False):
        """Global quench of the infinite chain: (ts, values) with
        values[n] = <psi(t_n)|operator|psi(t_n)>, t_n = n dt,
        psi(t) = exp(-i h t)|GS>, and GS the ground state of this chain's
        own Hamiltonian. Everything is in the thermodynamic limit, with no
        edge and no recurrence.

        operator: a sum of terms on the operators of the chain (SzC[0],
        SzC[0]*SzR[0], get_operator(name, i, group=r)), each on any number
        of sites. The value is that of the sum as it is written, so a term
        on one site gives the average on that site. A list of operators
        gives an array of shape (len(operator), nt) from one evolution.
        h: the Hamiltonian after the quench, written like the one of
        set_hamiltonian, one term that is repeated in every cell. A term can
        touch any number of sites here. Default: the chain's own.
        T: for T > 0 the evolution starts from the thermal state of the
        chain's own Hamiltonian, and the values are Tr[rho(0) O(t)].
        For a non-Hermitian h the state is normalized at every time.

        maxdim (default maxm) is the largest bond dimension and cutoff
        (default self.cutoff) the weight that one truncation may drop. The
        entanglement grows linearly after a quench, so maxdim sets the time
        that can be reached. A warning says from which time the dropped
        weight is above 1e-5. dt is only the time between measurements:
        the splitting error of the evolution is kept below 1e-6 by substeps.

        info=True returns a dict as third output: "discarded", the weight
        dropped up to each time; "energy", the energy of h per site, which a
        Hermitian h conserves, so that its drift is a check; "entropy", the
        entanglement entropy of the cut between two cells; "loschmidt", the rate
        -log|<psi(0)|psi(t)>|^2/L, whose kinks are the dynamical quantum
        phase transitions (T=0 only, else None; from a VUMPS ground state
        that breaks a symmetry it is the rate of that one broken state);
        "log_norm", log <psi|psi> per site under a non-Hermitian h;
        "maxdim", "substeps" and "converged", which for T > 0 counts also
        the truncation of the thermal state.

        The method is iTEBD (pyitensor/itebd.py) on the state of either
        solver and of either backend, itensor_version="python" or 3."""
        from .pyitensor import itebd
        if self.hamiltonian is None:
            raise RuntimeError("Infinite_Many_Body_Chain.evolve_and_measure "
                               "called before set_hamiltonian")
        if operator is None:
            raise ValueError("evolve_and_measure: give the operator")
        single = not isinstance(operator, (list, tuple))
        operators = [multioperator.obj2MO(o).op
                     for o in ([operator] if single else operator)]
        terms = multioperator.obj2MO(self.hamiltonian if h is None else h).op
        if maxdim is None:
            maxdim = self.maxm
        if cutoff is None:
            cutoff = self.cutoff
        sites_uc, n_uc = self._pyitensor_sites(), self.n_uc
        if T < 0:
            raise ValueError("evolve_and_measure: T must be >= 0")
        thermal = 0.0           # the weight dropped on the way down to T
        if T == 0:
            couplings = itebd.Couplings(terms, sites_uc, n_uc,
                                        period=self._state_period())
            state = self._itebd_state(couplings.blocks, "evolve_and_measure")
        else:
            state = self._itebd_thermal(T, maxdim, cutoff, terms).copy()
            couplings = itebd.Couplings(terms, sites_uc, n_uc, state.blocks)
            thermal = self._thermal_state[1].discarded
        start = state.copy()
        blocks = state.blocks
        observables = [itebd.Observable(o, blocks) for o in operators]
        for o, op in zip(observables, operators):
            self._warn_inequivalent_cells("evolve_and_measure",
                                          o.by_cell(state), "mean",
                                          _largest(op))
        n = couplings.substeps(dt)
        gates = couplings.gates(-1j * dt / n)
        n_sites = blocks.n_sites
        parity = self._block_parities(blocks)
        state.discarded = state.log_norm = 0.0
        values = np.zeros((len(observables), nt), dtype=complex)
        log = dict(discarded=np.zeros(nt), entropy=np.zeros(nt),
                   energy=np.zeros(nt, dtype=complex), log_norm=np.zeros(nt),
                   loschmidt=np.zeros(nt) if T == 0 else None)
        for i in range(nt):
            if i:
                state.step(gates, n, cutoff, maxdim, couplings.hermitian)
            for k, o in enumerate(observables):
                values[k, i] = o(state)
            log["discarded"][i] = state.discarded
            if info:
                log["entropy"][i] = state.entropy()
                log["energy"][i] = couplings.energy(state)
                log["log_norm"][i] = state.log_norm / n_sites
                if T == 0:
                    f = itebd.overlap_per_period(state, start, parity)
                    log["loschmidt"][i] = -2 * np.log(f) / n_sites
        late = np.flatnonzero(log["discarded"] > QUENCH_DISCARDED)
        if late.size:
            warnings.warn(
                "evolve_and_measure: from t = {:.3g} on the truncation to "
                "maxdim={} has dropped a weight above {:g}, so the values "
                "at later times are not converged: raise maxdim or "
                "maxm".format(late[0] * dt, maxdim, QUENCH_DISCARDED),
                RuntimeWarning, stacklevel=2)
        ts = dt * np.arange(nt)
        out = (ts, values[0] if single else values)
        if info:
            if couplings.hermitian:
                log["energy"] = log["energy"].real
            log.update(maxdim=state.maxdim, substeps=n,
                       converged=(not late.size
                                  and thermal <= QUENCH_DISCARDED))
            out += (log,)
        return out

    def _block_parities(self, blocks):
        """The diagonal of the fermion parity of every block of an
        itebd.Blocks, or None on a chain without fermionic sites."""
        from .pyitensor.idmrg_excitations import cell_parity
        if cell_parity(self._pyitensor_sites(), self.n_uc) is None:
            return None
        return blocks.diagonals("F")

    def _state_period(self):
        """The number of sites after which the stored state repeats, or, for a
        superposition of ordered states, after which each of them does. It is
        a multiple of the cell, and longer than the cell in a state that breaks
        the translation by one cell. Every reader that goes over a cell has to
        go over this period instead."""
        self._ensure_ground_state()
        if self._non_hermitian:
            return self._evolved_state.blocks.period
        if self.gs_method == "vumps" and not self._is_superposed():
            return self.n_uc
        n = len(self._state_branches("evolve_and_measure")[0][1].tensors)
        return n if self.gs_method == "idmrg" else n * self.n_uc

    def _site_blocks(self):
        """The blocks of one site on the period of the stored state"""
        from .pyitensor import itebd
        return itebd.Blocks(self._pyitensor_sites(), self.n_uc,
                            period=self._state_period())

    def _itebd_state(self, blocks, caller):
        """The ground state as an itebd.State on the blocks `blocks`, whose
        period has to be `_state_period()`."""
        from .pyitensor import itebd
        if self._non_hermitian:
            self._ensure_ground_state()
            return self._evolved_state.regrouped(blocks)
        self._warn_superposition(caller)
        return itebd.State.superposition(self._ordered_states(caller, blocks))

    def _ordered_states(self, caller, blocks):
        """[(weight, itebd.State)] on `blocks` of the ordered states that the
        stored state is a superposition of. Each one is brought to its
        canonical form by itself: the transfer matrix of the whole has one
        leading eigenvalue per state, and no solver tells them apart."""
        from .pyitensor import branches, itebd
        parts = self._state_branches(caller)
        dims = blocks.site_dims[:self.n_uc]
        out = []
        for weight, cell, _Q in parts:
            if self.gs_method == "vumps" and len(parts) == 1:
                state = self._python_state(caller)
                C = np.asarray(state.C)
                state = itebd.State.from_mixed_gauge(
                    np.asarray(state.AR), C / np.linalg.norm(C), blocks)
            else:
                tensors = cell.tensors
                if self.gs_method == "vumps": # grouped cells
                    tensors = [B for A in tensors
                               for B in itebd.split_cell(A, dims)]
                state = itebd.State.from_sites(tensors, blocks, rho=cell.rho)
            out.append((weight, state))
        if self.gs_method == "vumps" and self._state_origin is None:
            self._warn_unconverged_vumps_state(caller)
        elif self._cell_is_dimerized():
            self._warn_dimerized_cell(caller)
        return out

    def _warn_inequivalent_cells(self, caller, values, returned, scale=1.0):
        """Warn when `values`, the numbers that a reader would give on each
        cell of the period of the state, differ: the state breaks the
        translation by one cell (a Neel state on a one-site cell). `returned`
        says what the reader gives, the "mean" or the "first"."""
        values = np.asarray(values)
        if self._cell_is_dimerized():
            return                        # warned already
        spread = max(float(np.max(np.abs(v - values[0]))) for v in values)
        if spread <= self._CELL_ASYMMETRY_TOL * scale:
            return
        shown = (" ({})".format(", ".join("{:.4g}".format(complex(v).real)
                                          for v in values))
                 if values.ndim == 1 else "")
        warnings.warn(
            "Infinite chain {}: the state repeats only after {} cells (for "
            "instance a Neel state on a one-site cell), and the result differs "
            "between them by up to {:.3g}{}. {} is returned. Use a cell {} "
            "times as long to see each one.".format(
                caller, len(values), spread, shown,
                "The mean over them" if returned == "mean"
                else "That of the first one", len(values)),
            RuntimeWarning, stacklevel=3)

    def _itebd_thermal(self, T, maxdim, cutoff, terms=()):
        """The thermal state of the chain's own Hamiltonian at T > 0 as an
        itebd.State, with blocks that fit `terms` too: the purified identity,
        each block with its copy as ancilla, evolved to beta/2 in imaginary
        time. The state of the last call is kept."""
        from .pyitensor import itebd
        key = (self.itensor_version, getattr(self, "_h_token", 0), float(T),
               maxdim, cutoff)
        kept = self._thermal_state
        if (kept and kept[0] == key
                and itebd.runs_on(terms, kept[1].blocks)):
            state = kept[1]
        else:
            couplings = itebd.Couplings(
                multioperator.obj2MO(self.hamiltonian).op,
                self._pyitensor_sites(), self.n_uc, also=terms)
            if not couplings.hermitian:
                raise ValueError("a thermal state of an infinite chain needs "
                                 "a Hermitian Hamiltonian")
            state = itebd.State.infinite_temperature(couplings.blocks)
            n = couplings.substeps(0.5 / T)
            state.step(couplings.gates(-0.5 / T / n), n, cutoff, maxdim,
                       False)
            self._thermal_state = (key, state)
        if state.discarded > QUENCH_DISCARDED:
            warnings.warn(
                "the thermal state at T = {:.3g} is truncated: maxdim={} "
                "dropped a weight of {:.2g} on the way from infinite "
                "temperature: raise maxm".format(T, maxdim, state.discarded),
                RuntimeWarning, stacklevel=3)
        if state.gap < UNRESOLVED_GAP:
            warnings.warn(
                "the correlation length of the thermal state at T = {:.3g} is "
                "beyond what rounding resolves, so the average of an order "
                "parameter, zero without a field, can come out as in the "
                "ordered state: read the order from a correlator, or raise T"
                .format(T), RuntimeWarning, stacklevel=3)
        return state

    def _average(self, op, T=0., caller="vev"):
        """<op> for a MultiOperator on the cells of the chain, each term on
        any number of sites, in the stored state or in the thermal state."""
        from .pyitensor import itebd
        if T < 0:
            raise ValueError("vev: T must be >= 0")
        state = (self._itebd_thermal(T, self.maxm, self.cutoff) if T > 0
                 else self._itebd_state(self._site_blocks(), caller))
        terms = multioperator.obj2MO(op).op
        observable = itebd.Observable(terms, state.blocks)
        self._warn_inequivalent_cells(
            caller, observable.by_cell(state), "mean", _largest(terms))
        return complex(observable(state))

    # -- readers of the state: profiles, entanglement, correlation length --

    def get_magnetization(self, T=0.):
        """(<Sx>, <Sy>, <Sz>) on the sites of the unit cell at temperature
        T, an array of shape (3, n_uc), as `Spin_Chain.get_magnetization`
        gives it per site of a finite chain. For spin sites and spinful
        fermions (site code 1), and zero on a site without a spin. `vev` one by
        one, with its warnings."""
        rows, held = [], self._sites_with("get_magnetization", "Sz")
        for p in range(self.n_uc):
            if p not in held:
                rows.append([0.0] * 3)
            elif self.site_types[p] == 1: # S+ = c^dag_up c_dn on this site
                sp = complex(self.vev("S+", p, T=T))
                rows.append((sp.real, sp.imag,
                             complex(self.vev("Sz", p, T=T)).real))
            else:
                rows.append([complex(self.vev(name, p, T=T)).real
                             for name in ("Sx", "Sy", "Sz")])
        return np.array(rows, dtype=float).T

    def get_density(self, T=0.):
        """The number of particles on each site of the unit cell at
        temperature T, summed over the spin on a spinful site: an array of
        n_uc numbers, zero on a site that holds none (a spin). Without such
        sites its mean is the filling per site."""
        out = []
        names = ["Ntot" if t == 1 else "N" for t in self.site_types]
        held = self._sites_with("get_density", names)
        for p, name in enumerate(names):
            out.append(complex(self.vev(name, p, T=T)).real if p in held else 0.0)
        return np.array(out)

    def set_filling(self, filling, T=0., tol=1e-4):
        """Find the chemical potential mu for which the number of particles
        per site, over the sites that hold particles (in a Kondo lattice the
        electronic ones), is `filling` within `tol`. H is replaced by
        H - mu N, with N the number of particles, and mu is returned. The
        density grows with mu, so mu is bracketed and found by Brent's
        method, with one ground state or one thermal state per step (about
        10).

        At T=0 every mu inside a gap gives the filling of the insulator, and
        one of them is returned. A metal at T=0 is slow, since VUMPS converges
        slowly there, and a low T is the faster way to its filling. A filling
        inside a jump of the density (a phase separation, or a `maxm` too
        small for a metal) cannot be reached: a warning gives the closest
        one."""
        from scipy.optimize import brentq
        if self.hamiltonian is None:
            raise RuntimeError("set_filling called before set_hamiltonian")
        most, N, count = 0.0, 0, 0
        for p, t in enumerate(self.site_types):
            name = "Ntot" if t == 1 else "N"
            try:
                M = self._pyitensor_sites().site_type(p + 1).matrix(name)
            except (KeyError, ValueError):       # a spin
                continue
            most, count = most + np.diag(M).real.max(), count + 1
            N = N + self.get_operator(name, p)
        if not count:
            raise ValueError("set_filling: no site of the cell holds particles")
        most = most / count
        if not 0 < filling < most:
            raise ValueError("set_filling: the filling must be between 0 and "
                             "{:g}, got {!r}".format(most, filling))
        h = self.hamiltonian
        # beyond this |mu| the chain is empty or full
        edge = 40.0 * T + 1.0 + 2.0 * most * sum(
            abs(complex(t[0])) for t in multioperator.obj2MO(h).op)
        found = {-edge: -filling, edge: most - filling}

        class Reached(Exception):
            pass

        def closest():
            return min(found, key=lambda mu: abs(found[mu]))

        def off(mu):
            if mu not in found:
                self.set_hamiltonian(h - mu * N)
                found[mu] = float(np.real(self.vev(N, T=T))) / count - filling
                if abs(found[mu]) < tol:
                    raise Reached
            return found[mu]
        try:
            brentq(off, -edge, edge, xtol=1e-9 * edge, rtol=1e-12, maxiter=60)
        except Reached:
            return closest()
        mu = closest()
        self.set_hamiltonian(h - mu * N)
        warnings.warn(
            "set_filling: the closest filling to {:g} is {:.6g}, at mu = {:.6g}, "
            "since the density jumps there: raise maxm, or the chain "
            "separates into two phases".format(
                filling, filling + found[mu], mu), RuntimeWarning,
            stacklevel=2)
        return mu

    def get_free_energy(self, T):
        """The free energy per site of the thermal state, -T log(Z)/L, from
        the norm that the purified state gains on the way from infinite
        temperature. The energy per site is e = vev(H, T=T)/n_uc, and the
        entropy per site (e - f)/T."""
        if self.hamiltonian is None:
            raise RuntimeError("get_free_energy called before set_hamiltonian")
        if not T > 0:
            raise ValueError("get_free_energy: T must be > 0")
        state = self._itebd_thermal(T, self.maxm, self.cutoff)
        dims = self._pyitensor_sites()
        states = sum(math.log(dims.dim(p + 1)) for p in range(self.n_uc))
        return -T * (states / self.n_uc
                     + state.log_norm / state.blocks.n_sites)

    def get_spectral_function(self, ks=None, es=None, n_window=None,
                              name="C", delta=0.2, dt=None, nt=None, T=0.,
                              **kwargs):
        """The one-particle spectral function of a fermionic chain in the
        thermodynamic limit,

            A(k,w) = 1/L sum_ij e^{-ik(i-j)} A_ij(w),
            A_ij(w) = sum_n [<0|c_i|n><n|c_j^+|0> delta(w - E_n + E_0)
                            + <0|c_j^+|n><n|c_i|0> delta(w + E_n - E_0)],

        measured by ARPES (w < 0) and inverse photoemission (w > 0), as
        (ks, es, A) with A of shape (len(ks), len(es)). w = 0 is the
        chemical potential that H contains, k is in radians per site, and each
        level has a Lorentzian of half width `delta`. The integral over w is
        1 per spin and momentum. For a cell of n_uc sites A(k,w) is the
        unfolded function, on k from -pi to pi per site. i, j are the L sites
        that hold this fermion, so the spins of a Kondo lattice do not count.

        name: the annihilation operator. The default "C" is the sum over
        both spins on spinful sites, "Cup" or "Cdn" takes one.
        n_window, dt, nt and the other keywords are those of
        `td_dynamical_correlator`, which runs twice for each site of the
        cell. The time nt*dt is 6/delta by default, with a dt that resolves the
        lines. The window has to hold
        the light cone of that time, so by default it has 2 t r nt dt sites
        on each side, with t the largest coupling between two sites and r
        its reach. The cost grows as 1/delta^2. A smaller window or a larger
        `delta` makes it cheaper."""
        if self.hamiltonian is None:
            raise RuntimeError(
                "get_spectral_function called before set_hamiltonian")
        names = [name]
        if name == "C" and 1 in self.site_types:
            if 0 in self.site_types:
                raise ValueError(
                    "get_spectral_function: the cell has spinless and spinful "
                    "sites, and \"C\" would leave out the spinful ones: give "
                    "name=\"Cup\" or \"Cdn\"")
            names = ["Cup", "Cdn"]
        held = self._sites_with("get_spectral_function", names[0])
        ks = np.linspace(-np.pi, np.pi, 101) if ks is None else np.asarray(ks)
        es = np.linspace(-4, 4, 401) if es is None else np.asarray(es)
        if n_window is None: # a default dt is at most 0.1
            step = 0.1 if dt is None else dt
            n_window = self._light_cone_window(step * (
                int(np.ceil(6.0 / delta / step)) if nt is None else nt))
        far = max(1, (n_window // 2 - 1) * self.n_uc)
        kwargs.setdefault("x_values", range(-far, far + 1))
        A = np.zeros((len(ks), len(es)))
        for p in held:
            for c in names:
                cdag = c.replace("C", "Cdag", 1)
                for a, b, sign in ((c, cdag, 1), (cdag, c, -1)):
                    order = np.argsort(sign * es)
                    S = self.td_dynamical_correlator(
                        a, p, b, n_window, dt=dt, nt=nt, T=T, delta=delta,
                        ks=sign * ks, es=(sign * es)[order], **kwargs)[2]
                    A[:, order] += np.real(S) / len(held)
        return ks, es, A

    def _light_cone_window(self, time):
        """The cells of a window that holds a light cone up to `time`, with
        the largest hopping t and the largest reach r of H: the velocity
        of free fermions, 2 t r, on both sides."""
        speed = reach = 0
        for t in multioperator.obj2MO(self.hamiltonian).op:
            sites = [int(f[1]) for f in t[1:]]
            r = max(sites) - min(sites) if sites else 0
            reach, speed = max(reach, r), max(speed, 2 * abs(complex(t[0])) * r)
        cells = int(np.ceil((speed * time + 4 * reach) / self.n_uc))
        return 2 * max(2, cells) + 1   # a cell on each side of the center's

    def _branch_states(self, caller, T):
        """[(weight, itebd.State)] on blocks of one site: the thermal state
        for T > 0, and at T = 0 the ordered states that the stored one is a
        superposition of."""
        from .pyitensor import itebd
        if T < 0:
            raise ValueError("{}: T must be >= 0".format(caller))
        if T > 0:
            state = self._itebd_thermal(T, self.maxm, self.cutoff)
            return [(1.0, state.on_sites())]
        if self._non_hermitian:
            return [(1.0, self._itebd_state(self._site_blocks(), caller))]
        return self._ordered_states(caller, self._site_blocks())

    def _first_cell(self, caller, T, read):
        """The weighted mean over the ordered states of read(state, c), an
        array read from the cell c of the period on, for c = 0. It warns when
        the other cells give another one, and when the state is a
        superposition."""
        states = self._branch_states(caller, T)
        if T == 0 and not self._non_hermitian:
            self._warn_superposition(caller)
        blocks = states[0][1].blocks
        values = [sum(weight * read(state, c) for weight, state in states)
                  for c in range(blocks.period // self.n_uc)]
        self._warn_inequivalent_cells(caller, values, "first")
        return values[0]

    def get_structure_factor(self, name, qs, T=0.):
        """The static structure factor of the operator `name` of the sites,

            S(q) = 1/L sum_ij e^{iq(j-i)} (<A_i^+ A_j> - <A_i^+><A_j>),

        with i, j over the L sites that have this quantity (the electrons of a
        Kondo lattice for "Cup" or "N", all of its sites for "Sx"), in the ground
        state or, with T > 0, in the thermal state, for the wave vectors `qs` in
        radians per site (a number gives a number). A site can have the quantity
        under another name (`pyitensor.sites.quantities`).
        S(q) is real and >= 0. The Bragg peaks of a state with an order are
        in <A_i^+><A_j> and are not part of it. The sites i run over the whole
        period of the state, also when this is longer than the cell, and a
        superposition of ordered states gives the mean over them.

        A fermionic operator carries its Jordan-Wigner string, so S(q) of
        "C" is the occupation n(-q) of the momentum -q, and that of "Cdag"
        is 1-n(q). The sum runs over all distances, at the `maxm` of the
        state: a divergence of a gapless chain (a Fermi step) is rounded at
        q below 1/xi. Both `gs_method`, on "python" and v3."""
        from .pyitensor import itebd
        self._sites_with("get_structure_factor", name)
        q = np.atleast_1d(np.asarray(qs, dtype=float))
        out, done = np.zeros(len(q)), True
        for weight, state in self._branch_states("get_structure_factor", T):
            S, converged = itebd.structure_factor(state, name, q,
                                                  self._read_sites())
            out, done = out + weight * S, done and converged
        if not done:
            warnings.warn(
                "get_structure_factor: the connected correlator has not decayed "
                "after {} sites, so S(q) is that of the shorter distances"
                .format(itebd.SUM_SITES), RuntimeWarning, stacklevel=2)
        return out if np.ndim(qs) else float(out[0])

    def get_rdm(self, i=0, n=1, T=0.):
        """The reduced density matrix of the n sites i, i+1, ... (i counts
        from the start of a unit cell), in the ground state or, with T > 0,
        in the thermal state, with trace 1. The element [a, b] is <a|rho|b>,
        with the local states in the order of `get_rdm` of a finite chain
        and the site i the slowest index. On fermions the product states are
        those of the Jordan-Wigner order of these sites, and the elements
        between states of different fermion parity are zero.

        -Tr(rho log rho) is the entanglement entropy of a block of n sites.
        The matrix has the dimension of the block, at most 4096. In a
        superposition of ordered states it is the mean over them, with a
        warning. In a state whose period is longer than the cell (a Neel
        state on a one-site cell) it is that of the block that starts in the
        first cell, with a warning too. Both `gs_method`, on "python" and
        v3."""
        from .pyitensor import itebd
        if n < 1 or int(n) != n:
            raise ValueError("get_rdm: n must be a positive integer")
        i, n = int(i) % self.n_uc, int(n)
        sites = self._pyitensor_sites()
        dim = math.prod(sites.dim((i + k) % self.n_uc + 1) for k in range(n))
        if dim > 4096:
            raise ValueError("get_rdm: {} sites have {} states, above 4096"
                             .format(n, dim))
        parity = 1.0
        for k in range(n):
            parity = np.kron(parity, np.real(np.diag(sites.site_type(
                (i + k) % self.n_uc + 1).matrix("F"))))
        return self._first_cell(
            "get_rdm", T, lambda state, c: itebd.even_part(
                itebd.density_matrix(state, i + c * self.n_uc, n), parity))

    def _pair_rdm(self, caller, i, j, T):
        """The density matrix of the sites i < j, with the state of i the slow
        index, as (d_i d_j, d_i d_j) and the two dimensions"""
        from .pyitensor import itebd
        i, j = sorted((int(i), int(j)))
        if i == j:
            raise ValueError("{}: the two sites are the same".format(caller))
        first, sites = i % self.n_uc, self._pyitensor_sites()
        F = [np.real(np.diag(sites.site_type(k % self.n_uc + 1).matrix("F")))
             for k in (i, j)]
        di, dj = len(F[0]), len(F[1])
        rho = self._first_cell(caller, T, lambda state, c: itebd.even_part(
            itebd.pair_density_matrix(
                state, first + c * self.n_uc, j - i).reshape(di * dj, di * dj),
            np.kron(*F)))
        return rho, di, dj

    def get_site_entropy(self, i=0, T=0.):
        """The von Neumann entropy (natural logarithm) of the density matrix of
        one site, `get_rdm(i, 1)`."""
        from .entropy import entropy_dm
        return float(entropy_dm(self.get_rdm(i, 1, T=T)))

    def get_pair_entropy(self, i, j, T=0.):
        """The von Neumann entropy (natural logarithm) of the density matrix of
        the two sites i and j, with the rest of the chain traced out. The sites
        are counted along the chain from the start of a cell, so j=n_uc is the
        site 0 of the next cell. On fermions the Jordan-Wigner string of the
        sites between them is included. In the ground state or, with T > 0, in
        the thermal state. Superpositions and long periods are read as in
        `get_rdm`. Both `gs_method`, on "python" and v3."""
        from .entropy import entropy_dm
        return float(entropy_dm(self._pair_rdm("get_pair_entropy", i, j, T)[0]))

    def get_mutual_information(self, i=0, j=1, T=0.):
        """The mutual information S_i + S_j - S_ij of the sites i and j, with
        S_ij their `get_pair_entropy`. It is zero only when no correlator
        joins the two sites, and it bounds the square of every connected
        one."""
        from .entropy import entropy_dm
        rho, di, dj = self._pair_rdm("get_mutual_information", i, j, T)
        r = rho.reshape(di, dj, di, dj)
        return float(entropy_dm(np.einsum("abcb->ac", r))
                     + entropy_dm(np.einsum("abac->bc", r)) - entropy_dm(rho))

    def get_string_correlator(self, opname_i, p_i, opname_j, r, string="Sz",
                              angle=np.pi, T=0.):
        """The string correlator of the sites i = p_i and j = p_i + r,

            <A_i exp(i angle sum_{i<k<j} O_k) B_j>,

        with O the Hermitian operator `string` of each site between them, in the
        ground state or, with T > 0, in the thermal state. For A = B = O = "Sz"
        and angle = pi it is the string order of the Haldane phase, which goes
        to a constant at large r (-4/9 in the AKLT state) where every
        correlator decays. `string="N"` gives the parity of the particles
        between the two sites, and `string="Sz"` with A = B = "Id" the disorder
        operator of a magnet. Between two fermionic operators the
        Jordan-Wigner string is included too. Both `gs_method`, on "python" and
        v3."""
        from .pyitensor import itebd
        caller = "get_string_correlator"
        if not (0 <= p_i < self.n_uc):
            raise ValueError("{}: p_i must be in 0..{} (n_uc-1), got {!r}"
                             .format(caller, self.n_uc - 1, p_i))
        if r < 1:
            raise ValueError("{}: r must be >= 1, got {!r}".format(caller, r))
        odd = is_fermionic(opname_i)
        if odd != is_fermionic(opname_j) or is_fermionic(string):
            raise ValueError("{}: the operators ({!r}, {!r}) with the string "
                             "{!r} change the fermion parity".format(
                                 caller, opname_i, opname_j, string))
        p_j = (p_i + r) % self.n_uc
        self._require_site_operator(caller, opname_i, p_i)
        self._require_site_operator(caller, opname_j, p_j)
        kinds = [self._read_sites().site_type(p + 1) for p in range(self.n_uc)]
        self._sites_with(caller, string)     # one at least
        U = [None] * self.n_uc
        for p in {(p_i + k) % self.n_uc for k in range(1, r)}:
            O = np.asarray(kinds[p].matrix_or_zero(string), dtype=complex)
            if not np.allclose(O, O.conj().T):
                raise ValueError("{}: the operator {!r} of the string is not "
                                 "Hermitian".format(caller, string))
            e, V = np.linalg.eigh(O)
            U[p] = (V * np.exp(1j * angle * e)) @ V.conj().T
            if odd:
                U[p] = U[p] @ kinds[p].matrix("F")
        A, B = (np.asarray(kinds[p].matrix(name), dtype=complex)
                for p, name in ((p_i, opname_i), (p_j, opname_j)))
        if odd: # A_i carries the string of its own site
            A = np.asarray(kinds[p_i].matrix("F")) @ A
        return complex(self._first_cell(
            caller, T, lambda state, c: np.asarray(itebd.string_correlator(
                state, p_i + c * self.n_uc, A, U, B, int(r)))))

    def get_counting_statistics(self, name, n, i=0, T=0.):
        """The full counting statistics (m, P) of the operator `name` summed
        over the n sites i, i+1, ... (i counts from the start of a unit
        cell): P[k] is the probability to measure the value m[k] of
        sum_j name_j, in the ground state or, with T > 0, in the thermal
        state. "N" gives the number of particles in a block, over the spinless
        and the spinful sites, "Sz" its magnetization. The mean of m over n is
        the density, and its variance over n goes to S(q=0) for a long block. The operator has to be
        Hermitian and local, without a Jordan-Wigner string. Superpositions
        and long periods are read as in `get_rdm`. Both `gs_method`, on
        "python" and v3."""
        from .pyitensor import itebd
        if n < 1 or int(n) != n:
            raise ValueError("get_counting_statistics: n must be a positive "
                             "integer")
        i, sites, projectors = int(i) % self.n_uc, self._read_sites(), []
        held = self._sites_with("get_counting_statistics", name)
        for p in range(self.n_uc):
            if p not in held:                # it adds nothing to the sum
                projectors.append([(0.0, np.eye(sites.dim(p + 1)))])
                continue
            M = np.asarray(sites.site_type(p + 1).matrix(name))
            if itebd.is_fermionic(name) or not np.allclose(M, M.conj().T):
                raise ValueError("get_counting_statistics: {!r} is not a "
                                 "Hermitian local operator".format(name))
            e, V = np.linalg.eigh(M)
            projectors.append([
                (x, V[:, abs(e - x) < 1e-9] @ V[:, abs(e - x) < 1e-9].conj().T)
                for x in np.unique(np.round(e, 9))])
        m = {0.0}                       # every value of the sum
        for j in range(i, i + int(n)):
            m = {round(a + x, 8) + 0.0 for a in m
                 for x, _P in projectors[j % self.n_uc]}
        m = sorted(m)

        def read(state, c):
            P = itebd.counting(state, projectors, i + c * self.n_uc, int(n))
            return np.array([P.get(x, 0.0) for x in m])
        return np.array(m), self._first_cell("get_counting_statistics", T, read)

    def _sites_with(self, caller, name):
        """The sites p of the cell that have the quantity `name` (or name[p]),
        under this name or another one, since the sites of a cell can be of
        different kinds. ValueError when there is none."""
        names = [name] * self.n_uc if isinstance(name, str) else name
        found = [p for p, x in enumerate(names)
                 if self._operator_parts(caller, x, p)]
        if not found:
            raise ValueError("Infinite_Many_Body_Chain.{}: no site of the unit "
                             "cell has the operator {!r}".format(caller, names[0]))
        return found

    def _read_sites(self):
        """The sites of the unit cell for a reader that goes over all of them
        with one name: a site gives the operator also when it has it under
        another name."""
        from .pyitensor.sites.quantities import Quantities
        return Quantities(self._pyitensor_sites())

    def _operator_parts(self, caller, name, p):
        """`quantities.parts` of the operator `name` on site p of the cell."""
        from .pyitensor.sites.quantities import parts
        try:
            return parts(self._pyitensor_sites().site_type(p + 1), name)
        except ValueError as e:
            raise ValueError("Infinite_Many_Body_Chain.{}: the operator {!r} on "
                             "site {} of the unit cell: {}".format(
                                 caller, name, p, e)) from None

    def _require_site_operator(self, caller, name, p):
        """Raise ValueError when site p of the cell has no operator `name`."""
        if not self._operator_parts(caller, name, p):
            raise ValueError(
                "Infinite_Many_Body_Chain.{}: site {} of the unit cell has no "
                "operator {!r}".format(caller, p, name))

    def _bond_weights(self, caller, p):
        """The Schmidt weights (squared Schmidt values, sum 1, decreasing)
        of the cut between site p of the cell and the next one."""
        if not (0 <= p < self.n_uc):
            raise ValueError("{}: p must be in 0..{} (n_uc-1), got {!r}".format(
                caller, self.n_uc - 1, p))
        self._ensure_ground_state()
        if self._non_hermitian:
            state = self._evolved_state.on_sites()
            return state.s[(p + 1) % len(state.s)]**2
        if self.gs_method == "idmrg":
            if self._cell_is_dimerized():
                self._warn_dimerized_cell(caller)
            self._warn_superposition(caller)
            if self.itensor_version == 3:
                w = self._session3.idmrg_cell_bond_weights()[p]
            else:
                from .pyitensor import idmrg
                w = idmrg.cell_bond_weights(self._result)[p]
        elif self._is_superposed():
            self._warn_superposition(caller)
            blocks = self._site_blocks()
            w = np.concatenate([x * state.s[(p + 1) % blocks.n]**2 for x, state
                                in self._ordered_states(caller, blocks)])
        else:
            self._warn_unconverged_vumps_state(caller)
            state = (self._v3_tensors() if self.itensor_version == 3
                     else self._vumps_result)
            if isinstance(state.C, (list, tuple)): # one tensor per site
                M = state.C[p]
            elif p == self.n_uc - 1:
                M = state.C
            else: # a cut inside the grouped site
                dl = int(np.prod([state.sites_uc.dim(q + 1)
                                  for q in range(p + 1)]))
                AC = np.tensordot(state.AL, state.C, axes=([2], [0]))
                M = AC.reshape(AC.shape[0] * dl, -1)
            w = np.linalg.svd(np.asarray(M), compute_uv=False)**2
        w = np.maximum(np.asarray(w, dtype=float), 0.0)
        return np.sort(w / w.sum())[::-1]

    def get_entanglement_spectrum(self, p=0):
        """The eigenvalues of the reduced density matrix of the half of the
        chain to the left of the cut between site `p` of the unit cell and
        the next site, in decreasing order and with sum 1. The cut between
        two cells is `p=n_uc-1`. Both `gs_method`, on "python" and v3.

        In a topological superconductor the MPS is one of the two states
        that the fermion parity exchanges, and a warning says so: a state
        of definite parity has every eigenvalue twice, at half its value."""
        w = self._bond_weights("get_entanglement_spectrum", p)
        self._warn_broken_parity("get_entanglement_spectrum")
        return w

    def get_bond_entropy(self, p=0):
        """The von Neumann entropy -sum_i w_i log(w_i) (natural logarithm)
        of `get_entanglement_spectrum(p)`, the infinite-chain counterpart of
        the `get_bond_entropy` of a finite chain. At a critical point it
        grows with `maxm` as (c/6) log(xi), with xi from
        `get_correlation_length` and c the central charge."""
        w = self._bond_weights("get_bond_entropy", p)
        self._warn_broken_parity("get_bond_entropy")
        w = w[w > 1e-16]
        return float(max(0.0, -np.sum(w * np.log(w))))

    def _transfer_cell(self, caller):
        """(tensors, sites): the tensors whose tiling is the state, without
        the bond directions that carry no weight, and the number of
        physical sites that they cover."""
        from .pyitensor import idmrg
        state = self._python_state(caller)
        if self.gs_method == "idmrg":
            cell, n_cell = idmrg._correlator_cell(state)
            return [idmrg._as_lpr(A) for A in cell], n_cell
        return [np.asarray(state.AL)], self.n_uc

    def _state_cell(self, caller):
        """The stored state as a pyitensor.branches.Cell"""
        from .pyitensor import branches, idmrg
        state = self._python_state(caller)
        if self.gs_method == "idmrg":
            env = idmrg._correlator_env(state)
            return branches.Cell([idmrg._as_lpr(A) for A in env.cell],
                                 env.rho_after[env.n_cell - 1])
        # C can hold one of the states of a cycle, and the next iteration the
        # other one, with a gauge mismatch of order one. AL has them all.
        from .pyitensor import vumps
        raw = (self._v3_grouped() if self.itensor_version == 3
               else vumps.grouped_state(self._vumps_result))
        cell = branches.closed_cycle([raw.AL], raw.C)
        if cell is not None:
            return cell
        C = np.asarray(state.C)
        return branches.Cell([state.AL], C @ C.conj().T)

    def _state_parts(self, caller):
        """[(weight, Cell, Q)] of the parts of the stored state that no local
        operator joins, on the cell of the state (pyitensor.branches.split).
        A part can still be the superposition of states that a translation by
        one cell exchanges (`_state_branches`)."""
        self._ensure_ground_state()
        if "parts" not in self._branches:
            from .pyitensor import branches
            self._branches["parts"] = branches.split(self._state_cell(caller))
        return self._branches["parts"]

    def _state_branches(self, caller):
        """[(weight, Cell, Q)] of the ordered states that the stored state is
        a superposition of (pyitensor.branches.ordered), one for an ordinary
        state. The Cells hold the whole period of the ordered states, which is
        longer than the cell of the state when they break its translation:
        VUMPS on a one-site cell gives an antiferromagnet as the superposition
        of its two Neel states. Every reader that needs the ordered states
        takes them from here."""
        parts = self._state_parts(caller)
        if "ordered" not in self._branches:
            from .pyitensor import branches
            self._branches["ordered"] = branches.ordered(
                None, parts, same=(branches.SAME_IN_A_SUM if "tensors" in
                                   self._branches else branches.SAME))
        return self._branches["ordered"]

    def _is_superposed(self):
        """Whether the stored state is a superposition of ordered states. On a
        VUMPS state the number of eigenvalues of modulus one of the transfer
        matrix answers first, on the tensors of the sites as they are stored,
        since `_state_branches` groups the whole cell."""
        self._ensure_ground_state()
        if "superposed" not in self._branches:
            from .pyitensor import branches
            one = False
            if self.gs_method == "vumps":
                AL = (self._v3_tensors() if self.itensor_version == 3
                      else self._vumps_result).AL
                AL = list(AL) if isinstance(AL, (list, tuple)) else [AL]
                one = len(branches.peripheral(
                    [np.asarray(A) for A in AL])[0]) == 1
            self._branches["superposed"] = (
                not one and len(self._state_branches("vev")) > 1)
        return self._branches["superposed"]

    def _warn_superposition(self, caller):
        """Warn when a solved state is a superposition of ordered states,
        which iDMRG gives in a phase with a broken symmetry, and VUMPS on a
        cell shorter than the period of the order. The two states that the
        fermion parity exchanges are one state of the fermions."""
        if self._state_origin is not None:
            return
        try:
            if not self._is_superposed():
                return
            parts = self._state_branches(caller)
        except RuntimeError: # no cell yet, which the reader itself reports
            return
        parts = self._merged_by_parity(parts)
        if len(parts) == 1:
            return
        longer = (len(parts[0][1].tensors)
                  // len(self._state_parts(caller)[0][1].tensors))
        advice = ("gs_method=\"vumps\" gives one of the ordered states."
                  if longer == 1 else
                  "They repeat only after {} cells of the state, so the "
                  "translation exchanges them: a unit cell {} times as long "
                  "gives one of them.".format(longer, longer))
        warnings.warn(
            "Infinite_Many_Body_Chain.{}: the ground state is degenerate, "
            "and gs_method=\"{}\" ended in a superposition of {} ordered "
            "states, with weights {}. An average is the mean over them, so "
            "an order parameter can vanish. {}".format(
                caller, self.gs_method, len(parts),
                ", ".join("{:.3f}".format(p[0]) for p in parts), advice),
            RuntimeWarning, stacklevel=3)

    def _merged_by_parity(self, parts):
        """The ordered states with the two that the fermion parity exchanges
        taken as one. A small maxm dimerizes the state of a topological
        superconductor a little, 3e-6 per cell at maxm=2, so the two are
        compared less strictly when they are far from each other."""
        from .pyitensor import branches
        parity = self._cell_parities(len(parts[0][1].tensors))
        far = (parity is not None and len(parts) > 1
               and len(branches.merge(parts, None, 1e-2)) == len(parts))
        return branches.merge(parts, parity, 1e-4 if far else branches.SAME)

    def _parity_transfer_radius(self, cell):
        """The spectral radius of the transfer of the state against its
        image under the fermion parity, relative to that of the state: 1
        for a state with a parity, below 1 when the parity maps it to
        another state. None on a chain without fermionic sites."""
        from .pyitensor import idmrg
        parity = self._cell_parities(len(cell))
        if parity is None:
            return None
        flipped = [A * parity[k][None, :, None] for k, A in enumerate(cell)]
        own = _transfer_spectral_radius(idmrg._transfer_chain(cell, len(cell)))
        return _transfer_spectral_radius(idmrg._transfer_chain(
            cell, len(cell), bra_list=flipped)) / own

    def _warn_broken_parity(self, caller):
        """Warn when a reader of the entanglement meets a state that breaks
        the fermion parity (the topological phase of a superconductor)."""
        if self._cell_parities(1) is None or self._non_hermitian:
            return
        if self._is_superposed():
            parts = self._state_branches(caller)
            if len(self._merged_by_parity(parts)) < len(parts):
                warnings.warn(
                    "Infinite_Many_Body_Chain.{}: the state is the "
                    "superposition of the two that the fermion parity "
                    "exchanges (a topological phase), a state of definite "
                    "parity. Each of the two alone, which a cell that holds "
                    "the period gives, has every eigenvalue of the "
                    "entanglement spectrum once, at twice its value, and an "
                    "entropy smaller by log(2).".format(caller),
                    RuntimeWarning, stacklevel=3)
                return
        cell, _sites = self._transfer_cell(caller)
        radius = self._parity_transfer_radius(cell)
        if radius is not None and radius < 1.0 - 1e-6:
            warnings.warn(
                "Infinite_Many_Body_Chain.{}: the state is one of the two that "
                "the fermion parity exchanges (a topological phase). A state "
                "of definite parity has each eigenvalue of the entanglement "
                "spectrum twice, at half its value, and an entropy larger by "
                "log(2).".format(caller), RuntimeWarning, stacklevel=3)

    def get_correlation_length(self, T=0.):
        """The longest correlation length of the state, in sites: every
        connected correlator of local operators, the fermionic ones
        included, decays at least as fast as exp(-r/xi). It is
        -n/log|lambda|, with n the sites of the cell and lambda the largest
        eigenvalue of its transfer matrix below the leading one, relative to
        it. 0 for a product state. For a superposition of ordered states (iDMRG
        in an ordered phase, VUMPS on a cell shorter than the period of the
        order, `summps`) it is the longest of theirs, since the
        long-range part of its correlators is their different order
        parameters. On a fermionic chain
        whose state breaks the fermion parity, the correlators of odd
        operators decay with the leading eigenvalue of the transfer with the
        Jordan-Wigner string, which is counted too.

        At a finite `maxm` a critical chain has a finite xi, which grows as
        a power of `maxm`. In a gapped phase xi converges slowly and from
        below, more slowly than the energy. Both `gs_method`, on "python"
        and v3.

        `T > 0` gives the correlation length of the thermal state, finite in
        one dimension, from its purification at the bond dimension `maxm`. The
        directions of small weight carry it, so this state is truncated at
        1e-4 of `cutoff`."""
        if T < 0:
            raise ValueError("get_correlation_length: T must be >= 0")
        if T > 0 or self._non_hermitian:
            from .pyitensor import itebd
            state = (self._itebd_thermal(T, self.maxm, 1e-4 * self.cutoff)
                     if T > 0 else self._itebd_state(
                         self._site_blocks(), "get_correlation_length"))
            ratio = itebd.correlation_radius(
                state, self._block_parities(state.blocks))
            return (0.0 if ratio == 0.0 else float("inf") if ratio >= 1.0
                    else float(-state.blocks.n_sites / np.log(ratio)))
        parts = self._state_branches("get_correlation_length")
        self._warn_superposition("get_correlation_length")
        n_sites = self._state_period()
        if self.gs_method == "vumps":
            self._warn_unconverged_vumps_state("get_correlation_length")
        elif self._cell_is_dimerized():
            self._warn_dimerized_cell("get_correlation_length")
        elif self.converged is False:
            warnings.warn(
                "Infinite chain get_correlation_length: gs_method=\"idmrg\" did "
                "not converge within maxiter={} at maxm={}, and xi can be far "
                "off where the energy and the averages are right, since two "
                "leading eigenvalues of the transfer matrix close to each other "
                "read as a long xi: raise maxiter, or use "
                "gs_method=\"vumps\"".format(self.maxiter, self.maxm),
                RuntimeWarning, stacklevel=2)
        ratio = 0.0
        for _weight, cell, _Q in parts:
            ratio = max(ratio, _transfer_second_eigenvalue(cell.tensors)[1])
            radius = self._parity_transfer_radius(cell.tensors)
            if radius is not None and radius < 1.0 - 1e-6:
                ratio = max(ratio, radius)
        if ratio <= 1e-14:
            return 0.0
        if ratio >= 1.0 - 1e-10:
            return float("inf")
        return float(-n_sites / np.log(ratio))

    # -- iMPS algebra: apply an operator, overlap two states, sum two states --
    #
    # Thin public wrappers over pyitensor.idmrg's apply_mpo/imps_overlap/
    # imps_sum (gs_method="idmrg") and pyitensor.vumps's apply_mpo/imps_sum
    # (gs_method="vumps"). On itensor_version=3 the first family runs on the
    # exported iDMRG cell and the second in C++. The operator a
    # caller hands apply_operator is an ordinary MultiOperator on the
    # central cell; `_cell_operator_mpo` turns it into the periodic W_bulk
    # list those functions take. The states those functions return
    # (PeriodicMPS/UniformMPS) are not eigenstates and carry none of the
    # solver's environments, so they are handed back on a NEW chain object
    # (`_derived_chain`) whose vev/correlator read them and whose gs_energy
    # and environment-based methods refuse (`_require_ground_state`).

    def _require_ground_state(self, caller):
        """Raise if this chain's state was produced by apply_operator or
        summps rather than by the ground-state solver. Such a state is not
        an eigenstate of the Hamiltonian, so an energy per site has no
        meaning for it, and the result object holding it (PeriodicMPS/
        UniformMPS) has none of the solver's environments (GL/GR, the
        local superblock, the window boundary) that excitation_energies,
        local_excitation_gap, kpm_finite and td_dynamical_correlator read;
        without this guard those surface as an AttributeError deep inside
        pyitensor. The state of a non-Hermitian Hamiltonian has none of them
        either."""
        if self._non_hermitian and caller != "gs_energy":
            raise NotImplementedError(
                "Infinite_Many_Body_Chain.{}: not implemented for a "
                "non-Hermitian Hamiltonian".format(caller))
        if self._state_origin is not None:
            raise RuntimeError(
                "Infinite_Many_Body_Chain.{}: this chain holds the state "
                "returned by {}(), which is not a ground state, so {} has "
                "no meaning for it; only vev/correlator/overlap/"
                "apply_operator/summps read such a state. Call "
                "set_hamiltonian() on it to start over from a fresh "
                "ground-state solve.".format(caller, self._state_origin, caller))

    def _python_state(self, caller):
        """The stored pyitensor state object (IDMRGResult/PeriodicMPS for
        gs_method="idmrg", VUMPSResult/UniformMPS for "vumps"), solving
        the ground state first if there is none yet. Shared argument
        checking for apply_operator/overlap/summps, on "python" and v3
        (`_v3_state`): always the grouped VUMPS tensors (the per-site ones of the
        sequential solver, taken for n_uc>2 or a coupling reaching past one
        cell, are folded by pyitensor.vumps.grouped_state). A VUMPS state comes without the bond
        directions that carry no weight (pyitensor.vumps.resolved_state);
        the stored one keeps them."""
        if self._non_hermitian:
            self._require_ground_state(caller)
        if self.itensor_version == 3:
            return self._v3_state(caller)
        if self._engine != "python":
            raise NotImplementedError(
                "Infinite_Many_Body_Chain.{}: only itensor_version=\"python\" "
                "and itensor_version=3 are "
                "supported -- got itensor_version={!r}".format(
                    caller, self.itensor_version))
        if self.gs_method == "idmrg":
            self._ensure_ground_state()
            return self._result
        if self.gs_method == "vumps":
            self._ensure_ground_state()
            from .pyitensor import vumps
            return vumps.resolved_state(
                vumps.grouped_state(self._vumps_result))
        raise NotImplementedError(
            "Infinite_Many_Body_Chain.{}: gs_method={!r} is not implemented "
            "-- only \"idmrg\" and \"vumps\"".format(caller, self.gs_method))

    def _v3_state(self, caller):
        """The state of an itensor_version=3 chain as arrays, solving the
        ground state first if there is none yet. gs_method="vumps": the
        grouped snapshot (AL, AR, C, plus the pyitensor `sites_uc` that
        `_cell_operator_mpo` needs), cut to the bond directions that carry
        weight as on "python". gs_method="idmrg": the gauge-consistent cell
        (Chain::idmrg_get_cell) as a pyitensor PeriodicMPS, on which the
        kernels of "python" run."""
        self._ensure_ground_state()
        if self.gs_method == "idmrg":
            from .pyitensor import idmrg
            from .pyitensor.index import Index
            from .pyitensor.tensor import ITensor
            sites_uc = self._pyitensor_sites()
            cell = [np.ascontiguousarray(A)
                    for A in self._session3.idmrg_get_cell()]
            links = [Index(A.shape[0], tags="Link") for A in cell]
            tensors = [ITensor((links[k], sites_uc.si(k % self.n_uc + 1),
                                links[(k + 1) % len(cell)]), A)
                       for k, A in enumerate(cell)]
            schmidt = self._session3.idmrg_get_cell_schmidt()
            return idmrg.PeriodicMPS(sites_uc, self.n_uc, tensors, 1.0,
                                     np.asarray(schmidt) if schmidt else None)
        from .pyitensor import vumps
        return vumps.resolved_state(self._v3_grouped())

    def _v3_tensors(self):
        """The VUMPS tensors of the compiled session: of the grouped cell, or
        lists over its sites when the sequential solver ran."""
        from .pyitensor import vumps
        from .pyitensor.sites import SiteX
        sites_uc = SiteX(list(self.site_types))
        try:
            D, d_g, AL, AR, C = self._session3.vumps_get_snapshot()
        except RuntimeError: # the state of the sequential solver
            AL, AR, C = self._session3.vms_get_snapshot()
            D, d_g = C[-1].shape[0], int(np.prod([a.shape[1] for a in AL]))
            return vumps.UniformMPS(sites_uc, self.n_uc, D, d_g, AL, AR, C,
                                    None, 1.0)
        return _V3Uniform(sites_uc, self.n_uc, D, d_g, AL, AR, C, 1.0)

    def _v3_grouped(self):
        """`_v3_tensors` with the cell grouped into one site."""
        from .pyitensor import vumps
        return vumps.grouped_state(self._v3_tensors())

    def _v3_session_with(self, state):
        """A fresh compiled Chain of this cell that holds `state` (AL, AR,
        C as arrays), so that no session of another chain is
        overwritten."""
        sess = self._make_cpp_chain()
        sess.vumps_load_uniform_state(
            state.D, state.d_g, state.AL.flatten().tolist(),
            state.AR.flatten().tolist(), state.C.flatten().tolist())
        return sess

    def _v3_derived_state(self, out):
        """Wrap the (D,d_g,AL,AR,C,AC,eta) tuple that the C++
        `vumps_apply_mpo`/`vumps_imps_sum` return."""
        from .pyitensor.sites import SiteX
        D, d_g, AL, AR, C, _AC, eta = out
        return _V3Uniform(SiteX(list(self.site_types)), self.n_uc, D, d_g,
                          AL, AR, C, eta)

    def _derived_chain(self, state, origin, parts=None):
        """A new chain holding `state` (a PeriodicMPS or UniformMPS from
        pyitensor.idmrg/vumps) in place of the solved ground state, with
        every cached derivative of the old state cleared. `parts` are the
        states that it was joined from (`_joined_parts`), so that no reader has
        to find them again in the tensors: two that are close to each other
        cannot be told apart there. A shallow copy is
        enough: every other attribute is a scalar, a MultiOperator that is
        never mutated in place, or a cache reset here."""
        import copy
        new = copy.copy(self)
        if isinstance(state, _V3Uniform):
            # a fresh compiled Chain of its own: the shallow copy would
            # share (and overwrite) the parent's snapshot
            new._result = None
            new._vumps_result = None
            new._session3 = self._v3_session_with(state)
            new._session3_has_vumps = True
        elif self.itensor_version == 3: # an iDMRG cell, on a session of its own
            from .pyitensor import idmrg
            new._result = None
            new._vumps_result = None
            cell = [np.asarray(idmrg._as_lpr(A)) for A in state.cell_list]
            new._session3 = self._make_cpp_chain()
            new._session3.idmrg_load_cell(
                [A.reshape(-1).tolist() for A in cell],
                [list(A.shape) for A in cell],
                [] if state.schmidt is None else list(state.schmidt))
            new._session3_has_vumps = False
        elif self.gs_method == "idmrg":
            new._result = state
            new._vumps_result = None
        else:
            new._vumps_result = state
            new._result = None
        new.e0 = None
        new.converged = None  # neither converged nor unconverged: not a solve
        new._gauge_mismatch = None
        new._period_twin = None
        new._cell_asymmetry = None
        new._branches = {} if parts is None else {
            "tensors": parts, "parts": [(p[0], p[1], None) for p in parts]}
        new._excitation_env = None
        if self.itensor_version != 3:
            new._session3 = None
            new._session3_has_vumps = False
        eta = complex(state.eta)
        new.eta = eta.real if abs(eta.imag) <= 1e-12 * max(1.0, abs(eta)) else eta
        new._state_origin = origin
        return new

    def _cell_operator_mpo(self, op, result):
        """The periodic MPO `W_bulk` (one rank-4 ITensor per site of the
        unit cell, indices (link_l, s, s', link_r) with s the state's own
        physical Index `sites_uc.si(p+1)`, the convention pyitensor.idmrg's
        and pyitensor.vumps's apply_mpo take) for the MultiOperator `op` on
        the central cell -- see apply_operator for what is accepted.

        Every term is composed into per-site matrices by
        pyitensor.idmrg._term_site_matrices, the routine the Hamiltonian's
        own automaton is built with: same-site factors are multiplied in
        the term's order, a fermionic reordering carries its sign, and a
        fermionic endpoint carries its Jordan-Wigner F factor; the sites
        strictly between two touched sites carry F while the parity
        accumulated so far is odd (identity on every spin site). The terms
        are summed into one dense d_g x d_g cell matrix (site 0 slowest,
        the kron order vumps._embed_group_operator uses, in the M[in,out]
        layout every pyitensor site matrix has), which is then split into
        a chain of site tensors by successive SVDs, dropping only singular
        values at zero, so the MPO is exact."""
        from .pyitensor import itebd
        from .pyitensor.index import Index
        from .pyitensor.tensor import ITensor
        op = multioperator.obj2MO(op)
        sites_uc, n_uc = result.sites_uc, self.n_uc
        dims = [sites_uc.dim(p + 1) for p in range(n_uc)]
        d_g = int(np.prod(dims))
        dense = np.zeros((d_g, d_g), dtype=complex)
        # an identity is the same on every site, and a number in a sum of
        # operators is one on site 1, outside a one-site cell
        terms = [[t[0]] + [f for f in t[1:] if f[0] != "Id"] for t in op.op]
        for term in terms:
            for name, site in term[1:]:
                if not (0 <= site < n_uc):
                    raise ValueError(
                        "apply_operator: factor {!r} at site {} lies outside "
                        "the central cell (sites 0..{}); the operator is "
                        "applied identically in every cell, so write every "
                        "factor on the central-cell operators (SxC[i], "
                        "get_operator(name, i))".format(name, site, n_uc - 1))
            try:
                coef, mats = itebd.term_on_window(term, sites_uc, n_uc, n_uc)
            except ValueError as exc:
                raise ValueError(
                    "apply_operator: {} -- a parity-odd operator drags a "
                    "Jordan-Wigner string across every cell to the "
                    "left, which a per-cell operator cannot "
                    "hold".format(exc)) from None
            M = mats[0]
            for m in mats[1:]:
                M = np.kron(M, m)
            dense += coef * M
        # Split (i_0 i_1 ..., o_0 o_1 ...) into site tensors (l, i_p, o_p, r).
        T = dense.reshape(dims + dims)
        perm = []
        for p in range(n_uc):
            perm += [p, n_uc + p]
        T = np.transpose(T, perm).reshape([1] + [d * d for d in dims])
        W_bulk = []
        for p in range(n_uc):
            d = dims[p]
            chi_l = T.shape[0]
            if p == n_uc - 1:
                site_arr = T.reshape(chi_l, d, d, 1)
            else:
                mat = T.reshape(chi_l * d * d, -1)
                U, S, Vh = np.linalg.svd(mat, full_matrices=False)
                keep = max(1, int(np.sum(S > 1e-14 * S[0])))
                # sqrt(S) on each side: the balanced split the examples
                # use. Putting the whole scale on one site is the same
                # operator, but the gauge-fixing step of apply_mpo factors
                # fixed points at every cut and reads the imbalance as
                # ill-conditioning (measured 7.5e-4 against its 1e-4
                # isometry check on a two-site Heisenberg gate at maxm=4,
                # 1e-13 with the balanced split).
                sq = np.sqrt(S[:keep])
                site_arr = (U[:, :keep] * sq[None, :]).reshape(chi_l, d, d, keep)
                T = (sq[:, None] * Vh[:keep, :]).reshape(
                    [keep] + [dd * dd for dd in dims[p + 1:]])
            s = sites_uc.si(p + 1)
            link_l = (W_bulk[-1].inds[-1] if W_bulk
                      else Index(1, tags="Link"))
            link_r = Index(site_arr.shape[-1], tags="Link")
            W_bulk.append(ITensor((link_l, s, s.prime(1), link_r), site_arr))
        return W_bulk, float(np.linalg.norm(dense, 2))

    def _grown_cell(self, result, W_bulk):
        """The cell of W|psi>, not yet truncated: (tensors as the kernels of
        the gs_method take them, the same as arrays, the cell of |psi>, the
        power that brings an eigenvalue of its transfer matrix to one unit
        cell)."""
        from .pyitensor import idmrg
        if self.gs_method == "idmrg":
            cell, n_cell = idmrg._correlator_cell(result)
            W_tiled = [W_bulk[k % self.n_uc] for k in range(n_cell)]
            B = idmrg.grow_by_mpo(W_tiled, cell, n_cell)
            # one physical site per tensor
            return B, [b.array for b in B], cell, self.n_uc / n_cell
        from .pyitensor import vumps
        W_arr = vumps._group_automaton(W_bulk, self.n_uc)
        Lw, _d, _d2, Rw = W_arr.shape
        La, d_g, Ra = result.AL.shape
        B = [np.einsum('lsor,msn->lmorn', W_arr, result.AL).reshape(
            Lw * La, d_g, Rw * Ra)]
        return B, B, [result.AL], 1          # the tensor is the whole cell

    def _cell_norm(self, result, W_bulk, opnorm):
        """(<psi|W^dag W|psi>, <psi|psi>) per unit cell for the stored
        state and the periodic MPO `W_bulk`: the dominant eigenvalues of
        the self-overlap transfer matrices of the grown (not yet
        truncated) cell and of the cell itself, each raised to the power
        that brings it from the state's own cell to one unit cell (the
        gauge-consistent idmrg cell is two unit cells long at n_uc=1, the
        grouped VUMPS tensor is one).

        Needed because pyitensor.idmrg._canonicalize_periodic does not
        renormalize and verifies that its output is left-canonical, so it
        raises on any operator that changes the norm (0.9*Id, or Sz on a
        superposition); apply_operator divides the operator by the square
        root of the first number and reports their ratio as `eta`. The
        ratio, not the first number alone: a VUMPS AL is left-canonical to
        machine precision, but the idmrg cell of a gapless chain is
        normalized only to about 1e-4 (the dimerized fixed point, see
        `_measure_cell_asymmetry`), and that is the state's own gauge
        artifact, not a property of the operator.

        `opnorm` is the operator norm of the dense cell operator, the
        scale against which a grown tensor counts as zero: an operator
        that annihilates the state (Sp*Sp on any spin-1/2 state) raises
        ValueError here rather than reaching the eigensolver's own
        degeneracy check with an all-zero transfer matrix."""
        from .pyitensor import idmrg
        B, arrays, cell, power = self._grown_cell(result, W_bulk)
        n_cell = len(cell)
        if max(np.max(np.abs(a)) for a in arrays) <= 1e-14 * opnorm:
            raise ValueError(
                "apply_operator: the operator annihilates the stored state "
                "(W|psi> vanishes on every site of the cell against an "
                "operator norm of {:.3g}), so there is no state to "
                "return".format(opnorm))
        _, eta = idmrg._dominant_right_fixed_point(idmrg._transfer_chain(B, n_cell))
        _, eta_self = idmrg._dominant_right_fixed_point(idmrg._transfer_chain(cell, n_cell))
        return float(np.real(eta)) ** power, float(np.real(eta_self)) ** power

    def apply_operator(self, op, cutoff=None, maxdim=None):
        """Apply the operator `op`, the same one in every unit cell, to the
        stored state and return a NEW chain holding the result,
        (prod over cells W) |psi>, so that vev/correlator on the returned
        chain measure W|psi>. The state is stored normalized; `.eta` on
        the returned chain is <psi|W^dag W|psi>/<psi|psi> per unit cell,
        the factor by which the operator changed the squared norm of the
        state (1 for a unitary operator, 0.81 for 0.9*Id on a one-site
        cell, 1/4 for Sz on a spin-1/2 site). An operator that annihilates
        the state raises ValueError.

        In a superposition of ordered states (iDMRG in an ordered phase,
        `summps`) the operator acts on each of them, and they keep their
        weights. When it changes their norms differently, only those of the
        largest norm per cell are left, as in any infinite chain, and `.eta` is
        theirs.

        `op` is a MultiOperator built from this chain's own central-cell
        operators: `2*ic.SxC[0]`, `ic.SzC[0]*ic.SzC[1]`, a sum of such
        terms, `ic.get_operator("Id", 0)` for a multiple of the identity.
        Every factor must act on a site of the central cell (index
        0..n_uc-1); a factor on another cell (`SxR`, `SxL`) raises
        ValueError, since the operator is tiled cell by cell and a term
        straddling two cells would be counted twice. The operator must be
        bounded (a product of per-cell factors), which is what every
        MultiOperator on one cell is; the Hamiltonian's own extensive sum
        over cells is not of this kind, see pyitensor.idmrg's "Applying a
        (bounded) MPO" section.

        Fermionic names (C, Cdag, ...) are accepted when the term's total
        fermion parity is even, with the Jordan-Wigner string threaded
        inside the cell exactly as the Hamiltonian's own terms are
        (pyitensor.idmrg._term_site_matrices); a parity-odd term raises
        ValueError, since its string would run across every cell.

        itensor_version="python" under gs_method="idmrg"
        (pyitensor.idmrg.apply_mpo) and gs_method="vumps"
        (pyitensor.vumps.apply_mpo), and itensor_version=3 under
        gs_method="vumps" (Chain::vumps_apply_mpo), on the grouped cell of
        any n_uc and any reach of the couplings. itensor_version=3 with
        gs_method="idmrg" runs the kernels of "python" on its own cell.
        `cutoff`/`maxdim` default to this chain's own `cutoff`/`maxm` (to the
        bond dimension of the stored state, when it is a superposition of
        translates); an operator whose MPO bond dimension is above
        1 (a two-site gate) grows the bond dimension by that factor, and
        truncating it back to a `maxdim` that discards more than about
        1e-4 of weight raises RuntimeError (the gauge fixing cannot hold
        it, see `_canonicalized`), so pass a larger `maxdim` for an
        entangling gate on a state already at `maxm`. The gauge fixing is
        delicate in the other direction too: when the grown bond dimension
        is far above the entanglement the state has (an entangling gate on
        a chain at maxm=8 or more), its isometry check can fail at every
        maxdim/cutoff, so apply an entangling gate to a chain solved at a
        modest maxm, as the examples do. The returned chain's
        gs_energy() raises RuntimeError (its state is not a ground state);
        set_hamiltonian() on it starts over."""
        from .pyitensor.tensor import ITensor
        result = self._python_state("apply_operator")
        W_bulk, opnorm = self._cell_operator_mpo(op, result)
        if cutoff is None:
            cutoff = self.cutoff
        ordered, asked = self._state_branches("apply_operator"), maxdim
        if maxdim is None:
            # Every state of a cycle has its own block, and between two sites of
            # a longer cell the solve holds more than maxm directions.
            parts, maxdim = self._state_parts("apply_operator"), self.maxm
            if len(ordered[0][1].tensors) > len(parts[0][1].tensors):
                maxdim = max([maxdim] + [p[1].dim for p in parts])
        if len(ordered) > 1:
            parts, eta = self._apply_to_parts(W_bulk, opnorm, cutoff, maxdim)
            new = self._joined_state(parts)
            new.eta = eta
            return self._derived_chain(new, "apply_operator", parts)
        # The per-unit-cell squared norm of W|psi>, measured before the
        # operator is applied: the state handed to apply_mpo must come out
        # normalized (see _cell_norm), so the operator is divided by its
        # square root, and its ratio to the state's own norm is what
        # `.eta` reports.
        parts, eta = self._apply_into_parts(result, W_bulk, opnorm)
        if parts is not None:
            new = self._joined_state(parts)
            new.eta = eta
            chain = self._derived_chain(new, "apply_operator", parts)
            if max(p[1].dim for p in parts) > maxdim: # nothing was cut yet
                chain = chain.apply_operator(self.get_operator("Id", 0),
                                             cutoff=cutoff, maxdim=asked)
                chain.eta = eta
            return chain
        norm_w, norm_self = self._cell_norm(result, W_bulk, opnorm)
        eta = norm_w / norm_self
        W_bulk[0] = ITensor(W_bulk[0].inds, W_bulk[0].array / np.sqrt(norm_w))
        if self.itensor_version == 3 and self.gs_method == "vumps":
            apply = self._v3_session_with(result).vumps_apply_mpo
            out = self._canonicalized(
                "apply_operator",
                lambda *args, cutoff, maxdim: apply(*args, float(cutoff),
                                                    int(maxdim or 0)),
                ([w.array.flatten().tolist() for w in W_bulk],
                 [int(w.array.shape[0]) for w in W_bulk],
                 [int(w.array.shape[-1]) for w in W_bulk]), cutoff, maxdim)
            new = self._v3_derived_state(out)
        else:
            if self.gs_method == "idmrg":
                from .pyitensor import idmrg
                fn = idmrg.apply_mpo
            else:
                from .pyitensor import vumps
                fn = vumps.apply_mpo
            new = self._canonicalized("apply_operator", fn, (result, W_bulk), cutoff, maxdim)
        new.eta = eta
        return self._derived_chain(new, "apply_operator")

    @staticmethod
    def _canonicalized(caller, fn, args, cutoff, maxdim):
        """Call `fn(*args, cutoff=, maxdim=)` (pyitensor's apply_mpo or
        imps_sum) and translate the one failure a caller can do something
        about. Their shared gauge-fixing step, idmrg._canonicalize_periodic,
        checks that the tensors it returns are isometric to 1e-4 and raises
        "indicates a bug" otherwise; the discarded Schmidt weight of a
        truncation lands in that same number, so truncating an entangling
        gate's grown bond back to the chain's own maxm (the default) fails
        that check whenever it discards more than 1e-4 of weight (measured
        7.5e-4 on a two-site Heisenberg gate at maxm=4, where the grown
        bond is 16). That is a truncation too strong for the gauge fixing,
        not a bug, so it is reported as such, with the original attached."""
        try:
            return fn(*args, cutoff=cutoff, maxdim=maxdim)
        except RuntimeError as exc:
            if "non-left-canonical" not in str(exc):
                raise
            raise RuntimeError(
                "Infinite_Many_Body_Chain.{}: truncating the grown state to "
                "maxdim={} (cutoff={:g}) discarded too much weight for the "
                "gauge fixing to hold (the isometry check reads the discarded "
                "weight; underlying message: {}). Pass a larger maxdim (the "
                "grown bond dimension is at most maxdim times the operator's "
                "own bond dimension), or loosen cutoff.".format(
                    caller, maxdim, cutoff, exc)) from exc

    def _compatible_state(self, other, caller):
        """`other`'s stored pyitensor state, after checking it can be
        combined with this chain's: same unit cell and, except for overlap,
        same backend and same gs_method (the two store different tensor
        shapes)."""
        if not isinstance(other, Infinite_Many_Body_Chain):
            raise TypeError(
                "Infinite_Many_Body_Chain.{}: other must be an "
                "Infinite_Many_Body_Chain, got {!r}".format(caller, type(other)))
        same = caller != "overlap"
        if same and other.itensor_version != self.itensor_version:
            raise ValueError(
                "Infinite_Many_Body_Chain.{}: the two chains use different "
                "backends ({!r} and {!r})".format(
                    caller, self.itensor_version, other.itensor_version))
        if same and other.gs_method != self.gs_method:
            raise ValueError(
                "Infinite_Many_Body_Chain.{}: the two chains use different "
                "gs_method ({!r} and {!r}); their states are stored in "
                "different forms and are not combined".format(
                    caller, self.gs_method, other.gs_method))
        if other.n_uc != self.n_uc or list(other.site_types) != list(self.site_types):
            raise ValueError(
                "Infinite_Many_Body_Chain.{}: the two chains have different "
                "unit cells ({} and {})".format(
                    caller, self.site_types, other.site_types))
        return other._python_state(caller)

    def _pyitensor_sites(self):
        """The sites of the unit cell as a pyitensor SiteX."""
        from .pyitensor.sites import SiteX
        return SiteX(list(self.site_types))

    def _cell_parities(self, n_cell):
        """The diagonals of the fermion parity on the n_cell tensors of a
        state, or None on a chain without fermionic sites: a tensor is a
        whole grouped cell under gs_method="vumps", and a site under
        gs_method="idmrg"."""
        from .pyitensor.idmrg_excitations import cell_parity
        sites_uc = self._pyitensor_sites()
        whole = cell_parity(sites_uc, self.n_uc)
        if whole is None: return None
        if self.gs_method == "vumps": return [whole] * n_cell
        return [np.real(np.diag(sites_uc.site_type(k % self.n_uc + 1)
                                .matrix("F"))) for k in range(n_cell)]

    def _overlap_cell(self, state):
        """The tensors (left, physical, right) of `state`, one per unit cell
        with its sites grouped, the first site slowest."""
        if self.gs_method == "vumps":
            return [state.AL]
        from .pyitensor import idmrg
        cell, n = idmrg._correlator_cell(state)
        out = []
        for k in range(0, n, self.n_uc):
            A = idmrg._as_lpr(cell[k])
            for B in cell[k + 1:k + self.n_uc]:
                B = idmrg._as_lpr(B)
                A = np.tensordot(A, B, axes=([2], [0])).reshape(
                    A.shape[0], -1, B.shape[2])
            out.append(A)
        return out

    def overlap(self, other):
        """The fidelity per site of two infinite chains on the same unit
        cell, a real number between 0 and 1: the spectral radius of the
        mixed transfer matrix of the two states, divided by the geometric
        mean of each state's own, and taken to the power 1/(sites per
        cell). It is 1 exactly when the two chains hold the same physical
        state (any gauge, any bond dimension) and below 1 otherwise. The
        literal overlap of two infinite states is this number raised to
        the number of sites, 0 or infinite in the thermodynamic limit,
        which is why the per-site quantity is the one returned (see
        pyitensor.idmrg.imps_overlap, which keeps the per-cell eigenvalue
        with its phase). The spectral radius rather than one dominant
        eigenvalue because two different states can share the modulus of
        their top mixed eigenvalues and differ in phase (a state and its
        spin-flipped copy on the TFIM give +0.456 and -0.456), which is a
        sign that alternates with the number of sites and not a
        degeneracy of the fidelity.

        On a chain with fermionic sites the two states are also compared
        after the fermion parity of one of them, and the larger number is
        returned. In a topological phase the MPS is one of two states that
        the parity exchanges, with the same averages of every operator
        that conserves it, so they are one state of the fermions.

        itensor_version="python" and 3, both gs_method, and the two chains
        may differ in both: a state is compared as the tensors of its grouped
        unit cells. Both chains must have the same unit cell (ValueError
        otherwise). Works on the chains apply_operator/summps return too."""
        state_a = self._python_state("overlap")
        state_b = self._compatible_state(other, "overlap")
        from .pyitensor import idmrg
        from .pyitensor.idmrg_excitations import cell_parity
        cell_a, cell_b = self._overlap_cell(state_a), other._overlap_cell(state_b)
        n = math.lcm(len(cell_a), len(cell_b))  # iDMRG at n_uc=1 has two cells
        cell_a = cell_a * (n // len(cell_a))
        cell_b = cell_b * (n // len(cell_b))
        parity = cell_parity(self._pyitensor_sites(), self.n_uc)
        # The spectral radius for the two self-overlaps as well: the
        # fixed-point solvers refuse a tied dominant eigenvalue, which the
        # iDMRG state of a symmetry-broken phase (a cat of the two ordered
        # states) has, while the fidelity itself is well defined there.
        rad_ab = _transfer_spectral_radius(
            idmrg._transfer_chain(cell_a, n, bra_list=cell_b))
        rad_aa = _transfer_spectral_radius(idmrg._transfer_chain(cell_a, n))
        rad_bb = _transfer_spectral_radius(idmrg._transfer_chain(cell_b, n))
        if parity is not None:
            flipped = [B * parity[None, :, None] for B in cell_b]
            rad_ab = max(rad_ab, _transfer_spectral_radius(
                idmrg._transfer_chain(cell_a, n, bra_list=flipped)))
        f = rad_ab/np.sqrt(rad_aa*rad_bb)
        return float(f**(1.0/(n * self.n_uc)))

    def summps(self, other, cutoff=None, maxdim=None, weights=(0.5, 0.5)):
        """The superposition of the states of two infinite chains on the same
        unit cell, returned as a NEW chain like apply_operator (its
        gs_energy() raises).

        Two different states of an infinite chain are orthogonal, and no local
        operator joins them, for example the up and the down state of an
        ordered Ising chain. In sqrt(w1)|self> + sqrt(w2)|other>, with
        `weights=(w1, w2)` normalized to sum 1, every average of a local
        operator (vev, correlator, get_density, a quench) is then w1 times
        that of self plus w2 times that of other. The relative phase is not
        seen by any local operator. The bond space of the sum is the direct
        sum of the two, with nothing truncated, so its entanglement
        spectrum is the union of the two, and its entropy the mean of the two
        plus that of the weights. A sum can enter another sum, with the
        weights of its own states.

        A state that both chains hold is taken once, so the sum of a state
        with itself is that state. On a chain with fermionic sites the two
        states that the fermion parity exchanges are one.

        A state rescaled by hand, with another norm per site, wins or loses
        against the other one by a factor exponential in the size, so only the one
        of larger norm is left. There the sum is canonicalized and truncated with
        `cutoff` and `maxdim` (by default those of this chain).

        itensor_version="python" and 3, both gs_method, the same gs_method and
        unit cell on both chains (ValueError otherwise)."""
        state_a = self._python_state("summps")
        state_b = self._compatible_state(other, "summps")
        w = np.asarray(weights, dtype=float)
        if w.shape != (2,) or not np.all(w >= 0) or not 0 < w.sum() < np.inf:
            raise ValueError("Infinite_Many_Body_Chain.summps: weights must be "
                             "two numbers >= 0, got {!r}".format(weights))
        w = w / w.sum()
        if self._cell_dimension(state_a) != self._cell_dimension(state_b):
            raise ValueError(
                "Infinite_Many_Body_Chain.summps: the physical dimensions of "
                "the two cells differ ({} and {})".format(
                    self._cell_dimension(state_a),
                    self._cell_dimension(state_b)))
        if self._norms_tie(state_a, state_b):
            return self._superposition(other, w)
        if cutoff is None:
            cutoff = self.cutoff
        if maxdim is None:
            maxdim = self.maxm
        if self.itensor_version == 3 and self.gs_method == "vumps":
            out = self._v3_session_with(state_a).vumps_imps_sum(
                int(state_b.D), state_b.AL.flatten().tolist(),
                float(cutoff), int(maxdim or 0))
            new = self._v3_derived_state(out)
            return self._derived_chain(new, "summps")
        if self.gs_method == "idmrg":
            from .pyitensor import idmrg
            fn = idmrg.imps_sum
        else:
            from .pyitensor import vumps
            fn = vumps.imps_sum
        new = self._canonicalized("summps", fn, (state_a, state_b),
                                  cutoff, maxdim)
        return self._derived_chain(new, "summps")

    # Two per-cell norms closer than this, relative to the larger, are one
    # norm: the smaller branch would be suppressed only as
    # (1 - 1e-6)^N, past a million cells.
    _CAT_TIE_RTOL = 1e-6

    def _cell_dimension(self, state):
        """The physical dimensions of the cell of a stored state"""
        from .pyitensor import idmrg
        if self.gs_method != "idmrg":
            return [state.AL.shape[1]]
        return [idmrg._as_lpr(B).shape[1]
                for B in idmrg._correlator_cell(state)[0]]

    def _norms_tie(self, state_a, state_b):
        """Whether two states have the same norm per cell. The norms are
        compared before the sum: one Krylov space holds one vector of a
        degenerate eigenvalue, so the fixed-point solvers would not see
        every tie."""
        from .pyitensor import idmrg
        norms = []
        for state in (state_a, state_b):
            if self.gs_method == "idmrg":
                cell, n_cell = idmrg._correlator_cell(state)
            else:
                # the grouped one-site cell of VUMPS, on "python" and v3
                cell, n_cell = [state.AL], 1
            norms.append(_transfer_spectral_radius(
                idmrg._transfer_chain(cell, n_cell)))
        return abs(norms[0] - norms[1]) <= self._CAT_TIE_RTOL * max(norms)

    def _branch_tensors(self, caller):
        """[(weight, Cell, (AL, AR, C))] of the parts of the stored state
        (`_state_parts`), in mixed gauge for gs_method="vumps" and with None in
        place of the tensors for "idmrg". They stay on the cell of the state,
        which is what a sum or an operator needs."""
        from .pyitensor import branches
        parts = self._state_parts(caller)
        if "tensors" in self._branches:
            return self._branches["tensors"]
        if self.gs_method == "idmrg":
            # the basis where the density matrix of the outer bond is
            # diagonal, which the Schmidt values of a PeriodicMPS assume
            return [(p, branches.cut(c, np.eye(c.dim))[1], None)
                    for p, c, _Q in parts]
        state = self._python_state(caller)
        AL, AR, C = (np.asarray(x) for x in (state.AL, state.AR, state.C))
        if len(parts) == 1:
            return [(1.0, parts[0][1], (AL, AR, C / np.linalg.norm(C)))]
        out = []
        for p, c, Q in parts:
            U, S, Vh = np.linalg.svd(Q.conj().T @ C, full_matrices=False)
            right = np.tensordot(Vh, AR, axes=([1], [0]))
            right = np.tensordot(right, Vh.conj().T, axes=([2], [0]))
            out.append((p, c, (c.tensors[0], right,
                               U * S / np.linalg.norm(S))))
        return out

    def _superposition(self, other, w):
        """`summps` of two states of the same norm: the block-diagonal state
        that holds the ordered states of both chains."""
        from .pyitensor import branches
        parts = [(x * part[0],) + part[1:]
                 for x, chain in zip(w, (self, other)) if x > 0
                 for part in chain._branch_tensors("summps")]
        # two solves of one state differ by their gauge mismatch
        error = max(getattr(chain, "_gauge_mismatch", None) or 0.0
                    if chain.gs_method == "vumps" else 0.0
                    for chain in (self, other))
        parts = self._joined_parts(parts, min(branches.SAME, max(
            branches.SAME_IN_A_SUM, 100 * error**2)))
        return self._derived_chain(self._joined_state(parts), "summps", parts)

    def _branch_state(self, cell, tensors):
        """One part of `_branch_tensors` as the state that the kernels of
        pyitensor.idmrg and pyitensor.vumps take."""
        from .pyitensor import branches
        return self._joined_state([(1.0, branches.normalized(cell), tensors)],
                                  arrays=True)

    def _joined_parts(self, parts, same):
        """`parts`, a list like that of `_branch_tensors`, with those that are
        one state (pyitensor.branches.same_state) taken once."""
        from .pyitensor import branches
        parts = [(p, branches.normalized(c), t) for p, c, t in parts]
        return branches.merge(
            parts, self._cell_parities(len(parts[0][1].tensors)), same)

    def _joined_state(self, parts, arrays=False):
        """The block-diagonal state of `parts`, as `_joined_parts` gives them.
        A PeriodicMPS, or a UniformMPS, as a _V3Uniform on v3 unless
        `arrays`."""
        from .pyitensor import branches, idmrg, vumps
        sites_uc = self._pyitensor_sites()
        if self.gs_method == "idmrg":
            from .pyitensor.index import Index
            from .pyitensor.tensor import ITensor
            cell = branches.join([p[:2] for p in parts])
            links = [Index(A.shape[0], tags="Link") for A in cell.tensors]
            n = len(links)
            tensors = [ITensor((links[k], sites_uc.si(k % self.n_uc + 1),
                                links[(k + 1) % n]), A)
                       for k, A in enumerate(cell.tensors)]
            schmidt = np.sqrt(np.maximum(np.diag(cell.rho).real, 0.0))
            return idmrg.PeriodicMPS(sites_uc, self.n_uc, tensors, 1.0,
                                     schmidt)
        else:
            AL, AR = (branches.block_diagonal([p[2][k] for p in parts])
                      for k in (0, 1))
            C = branches.block_diagonal(
                [np.sqrt(p[0]) * p[2][2] for p in parts])
            D, d_g = C.shape[0], AL.shape[1]
            if self.itensor_version == 3 and not arrays:
                return _V3Uniform(sites_uc, self.n_uc, D, d_g, AL, AR, C, 1.0)
            return vumps.UniformMPS(
                sites_uc, self.n_uc, D, d_g, AL, AR, C,
                np.tensordot(AL, C, axes=([2], [0])), 1.0)

    def _apply_into_parts(self, result, W_bulk, opnorm):
        """(parts, eta) of `apply_operator` when W|psi> is a superposition of
        ordered states although |psi> is none, and (None, None) otherwise: the
        projector Sz^2 on every site of an AKLT chain leaves its two Neel
        states. Their norms are equal up to the error of the solve, which would
        otherwise choose one of them."""
        from .pyitensor import branches, idmrg
        _B, grown, cell, power = self._grown_cell(result, W_bulk)
        done = None
        if max(np.max(np.abs(a)) for a in grown) > 1e-14 * opnorm:
            done = branches.canonical_sum(
                grown, self._grown_rho(result, grown[0].shape[0]))
        if done is None:
            return None, None
        eta, whole = done
        own = _transfer_spectral_radius(idmrg._transfer_chain(cell, len(cell)))
        parts = []
        for p, c, _Q in branches.split(whole, branches.TIE_OF_NORMS):
            tensors = None
            if self.gs_method == "vumps":
                AL, AR, C = branches.translates(c.tensors, np.diag(
                    np.sqrt(np.maximum(np.diag(c.rho).real, 0.0))))
                tensors = AL, AR, C
            parts.append((p, c, tensors))
        parts = self._joined_parts(parts, branches.SAME_IN_A_SUM)
        return parts, (eta / own) ** power

    def _grown_rho(self, result, dim):
        """The density matrix of the outer bond of the state, on the bond of a
        cell grown by an operator to the dimension `dim`"""
        if self.gs_method == "vumps":
            C = np.asarray(result.C)
            rho = C @ C.conj().T
        else:
            rho = self._state_cell("apply_operator").rho
        return np.kron(np.eye(dim // len(rho)), rho)

    def _apply_to_parts(self, W_bulk, opnorm, cutoff, maxdim):
        """(parts, eta) of `apply_operator` on a superposition of ordered
        states. No local operator joins them, so the operator acts on each
        one, and each one gets its own norm. In an infinite chain a state of
        smaller norm per cell has no weight against the others."""
        from .pyitensor import branches, idmrg, vumps
        from .pyitensor.tensor import ITensor
        kernel = idmrg if self.gs_method == "idmrg" else vumps
        done = []
        for p, cell, tensors in self._branch_tensors("apply_operator"):
            part = self._branch_state(cell, tensors)
            try:
                norm, own = self._cell_norm(part, W_bulk, opnorm)
            except ValueError: # the operator annihilates this one
                continue
            done.append((norm / own, p, part, norm))
        if not done:
            raise ValueError("apply_operator: the operator annihilates the "
                             "stored state, so there is no state to return")
        eta = max(x[0] for x in done)
        parts = []
        for own, p, part, norm in done:
            if own < (1 - self._CAT_TIE_RTOL) * eta:
                continue
            W = [ITensor(W_bulk[0].inds, W_bulk[0].array / np.sqrt(norm))]
            new = self._canonicalized("apply_operator", kernel.apply_mpo,
                                      (part, W + W_bulk[1:]), cutoff, maxdim)
            if self.gs_method == "idmrg":
                parts.append((p, branches.Cell(
                    [idmrg._as_lpr(A) for A in new.cell_list],
                    np.diag(new.schmidt**2).astype(complex)), None))
            else:
                C = np.asarray(new.C) / np.linalg.norm(new.C)
                parts.append((p, branches.Cell([new.AL], C @ C.conj().T),
                              (new.AL, new.AR, C)))
        return self._joined_parts(parts, branches.SAME_IN_A_SUM), eta

    def _get_excitation_environment(self):
        """Lazily build (or reuse) the pyitensor.idmrg_excitations.
        ExcitationEnvironment for the converged ground state -- expensive
        (a null-space computation plus several dense linear solves per
        momentum), so it is cached on self._excitation_env across repeated
        excitation_energies/excitation_gap calls (e.g. a k-scan), and
        invalidated whenever set_hamiltonian/gs_energy reruns (see
        __init__'s own comment).

        Requires gs_method="vumps" (the default -- but still NOT satisfied
        automatically if a caller switched to gs_method="idmrg", e.g. for
        local_excitation_gap): the tangent-space excitation ansatz needs
        the mixed-gauge {AL,AR,C,GL,GR} representation only VUMPS produces
        (see pyitensor.idmrg_excitations' own module docstring) -- the
        growing algorithm's IDMRGResult has no such representation.

        itensor_version="python" reads its own VUMPSResult. On
        itensor_version=3 the mixed-gauge tensors of the session
        (Chain::vumps_get_snapshot) go to the same Python kernels
        (idmrg_excitations.environment_from_mixed_gauge, which builds the
        automaton and GL, GR from them), so both backends have one
        implementation of the ansatz and of its fermion parity sectors.
        A cell of more than two sites is solved site by site and grouped
        here the same way, so the cost grows with the product of its local
        dimensions.

        The string sector of a fermionic chain is built when a term of the
        Hamiltonian has a fermionic operator; a chain on fermionic sites
        written with the hard-core names (A, Adag) keeps one tangent
        space."""
        if self._engine not in ("python", 3) or self.gs_method != "vumps":
            raise NotImplementedError(
                "Infinite_Many_Body_Chain.excitation_energies/excitation_gap: "
                "gs_method={!r} on itensor_version={!r} is not implemented"
                .format(self.gs_method, self.itensor_version))
        self._require_ground_state("excitation_energies")
        self._ensure_ground_state()
        self._warn_unconverged_vumps_state("excitation_energies")
        self._warn_superposition("excitation_energies")
        if self._excitation_env is None:
            from .pyitensor import idmrg_excitations
            terms = list(self._h_intra.op) + list(self._h_inter.op)
            strings = any(is_fermionic(name) for term in terms
                          for name, _site in term[1:])
            if (self.itensor_version == 3
                    or getattr(self._vumps_result, "multisite", False)):
                from .pyitensor import vumps
                g = (self._v3_grouped() if self.itensor_version == 3
                     else vumps.grouped_state(self._vumps_result))
                self._excitation_env = (
                    idmrg_excitations.environment_from_mixed_gauge(
                        self.site_types, self._h_intra.op, self._h_inter.op,
                        self.n_uc, g.AL, g.AR, g.C, strings=strings))
            else:
                self._excitation_env = (
                    idmrg_excitations.build_excitation_environment(
                        self._vumps_result, strings=strings))
        return self._excitation_env

    def _ordered_twin(self, caller):
        """The chain on the longer cell that holds one of the ordered states
        (`_solve_over_the_period`), or None when the cell holds the period.
        VUMPS can converge on the superposition of the translates, and the
        lowest excitations of that state are walls between two of them."""
        self._require_ground_state(caller)
        self._ensure_ground_state()
        if (self._period_twin is None and self.gs_method == "vumps"
                and "twin" not in self._branches
                and self._state_period() > self.n_uc):
            self._branches["twin"] = None    # tried once for this state
            self._solve_over_the_period(store=False)
        return self._period_twin

    def excitation_energies(self, k, n=1):
        """The lowest `n` excitation energies (above the ground state) at
        momentum `k` (radians, per unit cell) of the tangent-space/
        quasiparticle excitation ansatz.

        See pyitensor.idmrg_excitations' own module docstring for the
        algorithm. It requires gs_method="vumps" and runs on
        itensor_version="python" and 3 with the same kernels (see
        `_get_excitation_environment`). Any converged bond dimension D>=1
        is supported, and couplings of any finite reach.

        On a fermionic chain the levels are the lowest `n` over the two
        fermion parities. A level that changes the parity (one added or
        removed fermion, one Bogoliubov quasiparticle) carries the
        Jordan-Wigner string of the fermion, and `k` is its momentum: the
        level of sum_n e^{ikn} c^dag_n |GS> is at `k`. The lowest level
        of a band insulator at `k` is then its band energy at `k`, and of
        a superconductor its quasiparticle energy, also in the topological
        phase, where the MPS breaks the parity and the quasiparticle is a
        domain wall.

        The `n` values are the n lowest eigenvalues of H_eff(k) WITH
        multiplicity, on both solvers: an exactly degenerate level (e.g.
        the transverse pair of the magnon triplet on the critical n_uc=2
        Heisenberg cell) comes back once per member. Above the
        dense-solver threshold each value is its own deflated Lanczos run
        from its own generic start, since a single Krylov space holds only
        one direction of a degenerate eigenspace.

        In a state that repeats only after m cells, `k` and `k + 2 pi/m` are
        one momentum, and the levels of both come back at each of them."""
        chain = self._with_vumps("excitation_energies")
        if chain is not self:
            return chain.excitation_energies(k, n=n)
        twin = self._ordered_twin("excitation_energies")
        if twin is not None:
            return twin.excitation_energies(k * (twin.n_uc // self.n_uc), n=n)
        env = self._get_excitation_environment()
        from .pyitensor import idmrg_excitations
        return idmrg_excitations.excitation_energies(env, k, n=n)

    def excitation_gap(self, ks=None):
        """The scalar "first excited state" gap: min_k
        excitation_energies(k, n=1) over a momentum scan (default
        `ks=numpy.linspace(-pi, pi, 41)`) -- mirrors the finite-chain
        `get_gap()` naming (docs/user_guide.md Sec.4), which returns
        `get_excited(n=2)[1]-get_excited(n=2)[0]`; here there is no
        discrete second state, only a momentum-resolved band, so the gap
        is defined as the band's own minimum. See excitation_energies'
        own docstring for the gs_method="vumps" requirement.

        `ks` is the scan only: the minimum is then refined by a bounded
        scalar minimization (scipy.optimize.minimize_scalar,
        method="bounded") over the two grid cells around every grid local
        minimum that can hold the band's minimum, the grid's lowest point
        and any other within its own rise to its neighbours (a flat
        stretch, a rise below 1e-10 of the band, is not refined). Without the
        refinement a minimum between two grid points came back too high by
        the grid (6.2e-3, 6.6% of the gap, on the field-polarized XX chain
        with a Dzyaloshinskii-Moriya term whose minimum sits half way
        between two points of the default grid). A well narrower than one
        grid cell can still be missed: pass a finer `ks` there. A single
        momentum is returned as it is."""
        chain = self._with_vumps("excitation_gap")
        if chain is not self:
            return chain.excitation_gap(ks=ks)
        if ks is None:
            ks = np.linspace(-np.pi, np.pi, 41)
        ks = np.unique(np.asarray(ks, dtype=float).ravel())

        def band(k):
            return float(np.real(self.excitation_energies(k, n=1)[0]))

        vals = np.array([band(k) for k in ks])
        grid_min = float(np.min(vals))
        best = grid_min
        if len(ks) < 2:
            return best
        from scipy.optimize import minimize_scalar
        n = len(ks)
        # the excitation energies are accurate to about 1e-10 of the band
        # (measured against exact bands); a rise below this floor is a flat
        # stretch of the band, where a refinement gains nothing
        floor = 1e-10 * float(np.max(np.abs(vals)))
        for i in range(n):
            nb = [vals[j] for j in (i - 1, i + 1) if 0 <= j < n]
            if vals[i] > min(nb):
                continue   # not a local minimum of the grid
            # the band can dip below a grid local minimum by less than its
            # rise to its neighbours (by an eighth of it for a parabola
            # with its minimum half way between two points), so only such
            # a point can hold the true minimum
            rise = max(nb) - vals[i]
            if rise <= floor or vals[i] - rise > grid_min:
                continue
            # the momentum is periodic, so a cell past either end of the
            # grid is as valid as one inside it
            lo = ks[i - 1] if i > 0 else ks[0] - (ks[1] - ks[0])
            hi = ks[i + 1] if i < n - 1 else ks[-1] + (ks[-1] - ks[-2])
            res = minimize_scalar(band, bounds=(lo, hi), method="bounded",
                                  options={"xatol": 1e-8 * (hi - lo)})
            best = min(best, float(res.fun))
        return best

    def _spectral_operator_matrix(self, opname, p, env):
        """(M, odd): the grouped-supersite d_g x d_g matrix for `opname` on
        sub-site `p` of the unit cell, in the M[i,o] convention every
        pyitensor infinite-chain contraction uses, and whether the
        operator is fermionic. A fermionic operator comes with F on the
        sites of the cell to its left (the part of its Jordan-Wigner
        string inside the cell; the cells further left are the string
        sector's own). Shared argument checking for spectral_weights/
        dynamical_structure_factor."""
        if not (0 <= p < self.n_uc):
            raise ValueError("spectral_weights: p must be in 0..{} (n_uc-1), "
                              "got {!r}".format(self.n_uc - 1, p))
        from .pyitensor import vumps
        sites_uc = env.sites_uc
        odd = is_fermionic(opname)
        if odd and env.odd is None:
            raise ValueError(
                "spectral_weights: {!r} is a fermionic (parity-odd) operator, "
                "and the Hamiltonian of this chain has no fermionic term, so "
                "its excitations carry no Jordan-Wigner string; only "
                "parity-even (e.g. density/spin) operators have a spectral "
                "weight here".format(opname))
        ops = {p: sites_uc.site_type(p + 1).matrix(opname)}
        if odd:
            for q in range(p):
                ops[q] = sites_uc.site_type(q + 1).matrix("F")
        M = vumps._embed_group_operator(sites_uc, self.n_uc, ops)
        if env.odd is not None:
            # the name must say what the matrix does to the parity
            Pd = env.odd.cell_parity
            want = -M if odd else M
            if not np.allclose(Pd[:, None] * M * Pd[None, :], want,
                               rtol=0.0, atol=1e-12):
                raise ValueError(
                    "spectral_weights: on this fermionic chain {!r} {} the "
                    "fermion parity; use an operator that conserves it "
                    "(N, Sz, ...) or a fermionic one (C, Cdag, "
                    "...)".format(opname, "does not change" if odd
                                  else "does not conserve"))
        return M, odd

    def spectral_weights(self, opname, k, p=0, n=1, return_total=False):
        """(energies, weights): the lowest `n` excitation energies at
        momentum `k` (radians per *unit cell*) together with the exact
        delta-peak spectral weight each of them carries for the local
        operator `opname` on sub-site `p` of the unit cell.

        `weights[a] = |<k,a| O(k) |Psi>|^2` with `O(k) = N^{-1/2} sum_m
        e^{ikm} O_m` and `|k,a>` the normalized quasiparticle state, i.e.
        the residue of the delta peak branch `a` contributes to the
        zero-temperature dynamical structure factor

            S(k, w) = sum_a weights[a] * delta(w - energies[a]).

        This is a genuine thermodynamic-limit, momentum-resolved dynamical
        correlator: unlike `kpm_finite`/`td_dynamical_correlator`, which
        embed a finite window in the infinite chain and therefore carry a
        window-size and a broadening/time-truncation error, the
        quasiparticle branches here are exact delta functions at exactly
        defined momenta. What they do *not* capture is multi-particle
        continuum weight, which is precisely what `return_total` measures
        (see below), so the two families of methods are complementary
        rather than one superseding the other.

        `return_total=True` appends a third return value: the total weight
        summed over EVERY branch, not just the `n` requested -- which is
        exactly the per-site connected static structure factor
        `sum_r e^{ikr} (<O_0 O_r> - <O>^2)` at this momentum, since a
        one-site operator applied to a uniform MPS lands exactly inside the
        variational tangent space (see pyitensor.idmrg_excitations.
        _spectral_source_vector's own "Sum rule" section). `weights.sum() /
        total` is then the fraction of the k-resolved spectral weight the
        returned branches carry -- the practical test of whether a
        single-mode picture is adequate at that momentum. It is free: the
        same source vector every weight is an inner product against.

        Backend support mirrors `excitation_energies`: itensor_version=
        "python" or itensor_version=3, both with gs_method="vumps", on the
        same kernels.

        On a fermionic chain the branches are those of the sector the
        operator reaches. An operator that conserves the fermion parity
        (N, Sz) gets the parity-even branches. A fermionic operator (C,
        Cdag, Cup, ...) gets the parity-odd ones, with its Jordan-Wigner
        string: `O(k) = N^{-1/2} sum_m e^{ikm} c_m`, so the weights are
        those of the single-particle spectral function A(k, w), and
        `total` is 1-n(k) for Cdag and n(-k) for C.

        Two things to know before reading an individual weight. Within a
        degenerate multiplet the split between branches is
        **basis-arbitrary** (both solvers return every member of the
        multiplet, as an arbitrary orthonormal basis of the degenerate
        eigenspace; see excitation_energies' docstring for why the
        iterative one could not before 2026-09-24), so only multiplet sums
        are physical -- on
        the AKLT chain at `D=2` the branches split into an SU(2) triplet
        and a quintuplet at every momentum, and the triplet's three
        weights come out ~0.08/0.84/0.08 with their sum equal to the whole
        total. Away from an exactly-representable ground state the
        multiplet is only *approximately* degenerate -- split by the
        variational error rather than by machine precision (1.6e-5 on the
        Haldane chain at `D=16`, against 1e-13 at `D=12`, so not even
        monotonic in `D`) -- so group by the multiplet's size, not by a
        fixed energy tolerance. And a near-zero `weights.sum()/total` means the *wrong
        branches were asked for*, not that there is no response: on that
        same chain the two multiplets cross, so below `k~0.9` the lowest
        branch is the quintuplet, which `Sz` cannot reach at all (weight
        ~1e-23) while the triplet carrying every bit of the weight sits
        above it. Raise `n`; `return_total` is what makes this visible
        instead of silent.

        Sign convention: `k` labels the ansatz's own `sum_n e^{ikn}`; using
        the opposite sign relabels `k <-> -k` and changes nothing else."""
        chain = self._with_vumps("spectral_weights")
        if chain is not self:
            return chain.spectral_weights(opname, k, p=p, n=n, return_total=return_total)
        twin = self._ordered_twin("spectral_weights")
        if twin is not None:
            # O(k) over the m cells of the longer one
            if not (0 <= p < self.n_uc):
                raise ValueError("spectral_weights: p must be in 0..{} "
                                 "(n_uc-1), got {!r}".format(self.n_uc - 1, p))
            m, env = twin.n_uc // self.n_uc, twin._get_excitation_environment()
            parts = [twin._spectral_operator_matrix(opname, p + j * self.n_uc,
                                                    env) for j in range(m)]
            M = sum(np.exp(1j * k * j) * part[0]
                    for j, part in enumerate(parts)) / np.sqrt(m)
            from .pyitensor import idmrg_excitations
            return idmrg_excitations.spectral_weights(
                env, k * m, M, n=n, return_total=return_total, odd=parts[0][1])
        if self._engine not in ("python", 3):
            raise NotImplementedError(
                "Infinite_Many_Body_Chain.spectral_weights: only "
                "itensor_version=\"python\" or itensor_version=3 is "
                "supported -- got itensor_version={!r}".format(
                    self.itensor_version))
        env = self._get_excitation_environment()
        from .pyitensor import idmrg_excitations
        M, odd = self._spectral_operator_matrix(opname, p, env)
        return idmrg_excitations.spectral_weights(
            env, k, M, n=n, return_total=return_total, odd=odd)

    def dynamical_structure_factor(self, opname, ks=None, energies=None,
                                    delta=0.05, p=0, n=1):
        """(ks, energies, S): the quasiparticle contribution to the
        dynamical structure factor `S(k, w)` on a (momentum, energy) grid,
        Lorentzian-broadened by `delta`, built from `spectral_weights`'
        own exact delta peaks:

            S[i, j] = sum_a w_a(k_i) * (delta/pi)
                      / ((energies[j] - E_a(k_i))**2 + delta**2)

        `ks` defaults to `numpy.linspace(-pi, pi, 41)` (the same scan
        `excitation_gap` uses); `energies` defaults to 200 points spanning
        the computed band plus `5*delta` of margin on each side. `n` is how
        many branches per momentum to include -- with `n=1` this is the
        single-mode approximation to `S(k,w)`, exact for a model whose
        low-energy response is one isolated coherent mode and a *lower
        bound* on the true response otherwise (see `spectral_weights`'
        `return_total` for how to measure the shortfall). `n` counts
        branches with multiplicity, so a degenerate multiplet takes as many
        of the `n` as it has members, and an `n` that cuts through one
        keeps an arbitrary share of its weight rather than all of it.

        The broadening is purely cosmetic here, applied so the result can
        be plotted as a heat map -- the underlying peaks are exact delta
        functions at exact momenta, so `spectral_weights` is what to use
        for anything quantitative."""
        chain = self._with_vumps("dynamical_structure_factor")
        if ks is None:
            ks = np.linspace(-np.pi, np.pi, 41)
        ks = np.asarray(ks, dtype=float)
        bands, wgts = [], []
        for k in ks:
            e, w = chain.spectral_weights(opname, k, p=p, n=n)
            bands.append(np.asarray(e, dtype=float))
            wgts.append(np.asarray(w, dtype=float))
        bands, wgts = np.array(bands), np.array(wgts)
        if energies is None:
            # no branch at all: a sector of dimension zero (an even
            # operator on a product state of filled sites)
            lo, hi = ((bands.min(), bands.max()) if bands.size
                      else (0.0, 0.0))
            energies = np.linspace(lo - 5 * delta, hi + 5 * delta, 200)
        energies = np.asarray(energies, dtype=float)
        gap = energies[None, :, None] - bands[:, None, :]
        lorentz = (delta / np.pi) / (gap ** 2 + delta ** 2)
        S = np.einsum('kea,ka->ke', lorentz, wgts)
        return ks, energies, S

    def local_excitation_gap(self, window=0, niter=200):
        """A cheap, cruder alternative to excitation_gap: re-diagonalizes
        the growing algorithm's own final 2-site effective Hamiltonian
        (already solved once for the ground state) for its second-lowest
        eigenvalue, and returns the difference -- the "local superblock
        gap". Unlike excitation_gap (the tangent-space/quasiparticle
        ansatz), this has no momentum label, does not require D=1, and
        reuses the ground state's own HL/HR environments unmodified rather
        than letting them relax for the excited sector -- see
        pyitensor.idmrg.local_excitation_gap's own docstring for the full
        rationale (including why this, not a soft penalty weight, is the
        exact analogue of finite-chain DMRG's Lagrange-multiplier excited-
        state trick here) and for an important accuracy caveat: it is not
        guaranteed to match the true minimum-momentum gap the way
        excitation_gap does.

        `window` (default 0, the original behavior above) grows the local
        diagonalization block by `window` extra *free* physical sites on
        each side of the original 2 (both the ground state and the deflated
        first excited state are then re-solved fresh within this larger
        block, rather than reusing the growing algorithm's own ground
        vector) -- see pyitensor.idmrg.local_excitation_gap_windowed's own
        docstring for the construction. This measurably tightens the gap:
        on a D=1 field-polarized XX chain (exact answer known) the error
        drops from 10% at window=0 to <1% by window=4-6; on a genuinely
        entangled (D>1) transverse-field Ising chain the window=3 estimate
        matches an 18-site open finite chain's own ED gap to <1%, converging
        at least as fast as growing the finite chain itself does. Costs
        d**(2*window) more in local Hilbert space dimension per extra site
        pair (d = the physical dimension), so window>2-3 gets expensive
        quickly for d>2 (e.g. S=1). A cell of two sites is inserted whole,
        so an odd `window` is rounded up there, with a warning.

        It runs on `itensor_version="python"` and 3 with the same results. A
        VUMPS state has no last superblock: the free sites are then put
        between the environments of its mixed gauge, around the cut between
        two cells (`pyitensor.idmrg_window.local_gap`), for any number of
        sites per cell."""
        self._require_ground_state("local_excitation_gap")
        if self._engine not in ("python", 3):
            raise NotImplementedError(
                "Infinite_Many_Body_Chain.local_excitation_gap: only "
                "itensor_version=\"python\" and itensor_version=3 are "
                "supported, got {!r}".format(self.itensor_version))
        if self.gs_method == "vumps":
            twin = self._ordered_twin("local_excitation_gap")
            if twin is not None:
                return twin.local_excitation_gap(window=window, niter=niter)
            from .pyitensor import idmrg_window
            state = self._mixed_gauge_state("local_excitation_gap")
            self._warn_superposition("local_excitation_gap")
            return idmrg_window.local_gap(state, window=window, niter=niter)
        self._ensure_ground_state()
        from .pyitensor import idmrg
        v3 = self.itensor_version == 3
        if window == 0:
            gap, e0_fresh, e0_stored = (
                self._session3.idmrg_local_excitation_gap_detail(niter) if v3
                else idmrg.local_excitation_gap(self._result, niter=niter,
                                                detail=True))
            _warn_if_growth_missed_local_ground_state(e0_fresh, e0_stored)
            return gap
        superblock = (
            idmrg.superblock_from_arrays(*self._session3.idmrg_get_superblock())
            if v3 else self._result.local_superblock)
        return idmrg.local_excitation_gap_windowed(
            superblock, self.n_uc, window=window, niter=niter)

    def _window_time_step(self, result, opname, p, dt, delta):
        """The time step of `td_dynamical_correlator` for the lines that `opname`
        makes on site p, from dt as given or None (`idmrg_window.time_step`).
        `result` is the state that the window is built from, or None on the
        compiled route, where the ordered states of the stored one are read."""
        from .pyitensor import idmrg_window
        if result is not None:
            states = [result]
        else:
            with warnings.catch_warnings(): # each one was given already
                warnings.simplefilter("ignore")
                states = [idmrg_window.from_ground(
                    state, self._h_intra.op, self._h_inter.op,
                    self._read_sites(), self.n_uc) for _weight, state in
                    self._branch_states("td_dynamical_correlator", 0.)]
        reach = max(idmrg_window.energy_reach(state, opname, p)
                    for state in states)
        return idmrg_window.time_step(reach, dt, delta)

    def _background_of_states(self, opname_i, opname_j):
        """background(site, x): the mean over the ordered states of the stored
        state of <opname_i>(site + x) <opname_j>(site)."""
        blocks, sites = self._site_blocks(), self._read_sites()
        kinds = [sites.site_type(k % self.n_uc + 1) for k in range(blocks.n)]
        states = [
            (weight, [[state.expectation(k, [np.asarray(t.matrix_or_zero(
                name), dtype=complex)]) for k, t in enumerate(kinds)]
                for name in (opname_i, opname_j)])
            for weight, state in self._ordered_states(
                "td_dynamical_correlator", blocks)]

        def background(site, x):
            return sum(w * a[(site + x) % blocks.n] * b[site % blocks.n]
                       for w, (a, b) in states)
        return background

    def _mixed_gauge_state(self, caller):
        """The VUMPS ground state of either backend as the MixedGaugeState
        that the kernels of pyitensor.idmrg_window take."""
        from .pyitensor import idmrg_window
        state = self._python_state(caller)
        self._warn_unconverged_vumps_state(caller)
        return idmrg_window.from_vumps(state, self._h_intra.op,
                                       self._h_inter.op)

    def kpm_finite(self, opname_i, p_i, opname_j, r, n_window,
                   window_chain_kwargs=None, **kwargs):
        """Dynamical correlator <opname_i(site p_i) opname_j(site p_i+r)>
        (omega) of the infinite chain, computed with the KPM method --
        reusing the existing finite-chain KPM implementation
        (kpmdmrg.get_dynamical_correlator, pyitensor/chain.py's
        Chain.kpm_dynamical_correlator) verbatim, not a new Chebyshev-
        recursion implementation. Named `kpm_finite` (rather than
        `get_dynamical_correlator`, the finite-chain method it wraps) to
        flag up front that this is the finite-window *approximation*
        described below, not an exact infinite-size calculation -- see
        "A genuinely infinite-chain KPM (not implemented here)" at the end
        of this docstring for what an exact version would need.

        == Method: finite window, open boundary conditions ==

        vev/correlator work directly with the converged, exactly
        translationally-invariant unit cell (IDMRGResult.U_list) via the
        transfer-matrix formalism -- but there is no analogous *dynamical*
        formalism here: H is extensive/unbounded in the thermodynamic
        limit, so a literal Chebyshev expansion of the full infinite H has
        no meaning (unlike apply_mpo/imps_sum's *bounded*-operator scope).
        Instead, this method builds an ordinary finite, open-boundary chain
        of `n_window` repeats of this chain's own unit cell
        (n_window*n_uc physical sites total, Hamiltonian = h_intra tiled
        onto every cell plus h_inter tiled onto every adjacent pair of
        cells -- see _window_hamiltonian), places opname_i/opname_j at
        sites p_i/p_i+r of the window's *central* unit cell (as far as
        possible from both open ends), and delegates directly to
        kpmdmrg.get_dynamical_correlator on that ordinary finite
        Many_Body_Chain on this chain's own backend (itensor_version=3 when
        the infinite chain is on 3, "python" otherwise;
        `window_chain_kwargs` may not override it) -- the exact same KPM
        code path an ordinary finite Spin_Chain/Fermionic_Chain uses
        today. (kpmdmrg.get_dynamical_correlator is called directly,
        bypassing dynamics.py's own is_hermitian() gate -- see
        set_hamiltonian's own comment for why that check is known to
        false-reject an ordinary cross-site Heisenberg-style term.)

        This is a genuine approximation to the (only ill-defined via KPM
        anyway) infinite-chain dynamical correlator, not an exact
        infinite-size method: results carry finite-size/open-boundary
        corrections that must be checked by convergence in `n_window`,
        exactly as a static vev/correlator caller would check maxm/etol
        convergence of the original iDMRG ground state. In particular: one
        Chebyshev moment corresponds to one application of the (nearest-
        neighbor) window Hamiltonian, so it can only move information by
        ~1 site per moment (a Lieb-Robinson-style bound) -- but KPM's own
        moment count `n` (see kpmdmrg.get_dynamical_correlator /
        Chain._scaled_hamiltonian) scales with the *window's own extensive
        bandwidth* divided by the requested `delta` (an ordinary finite
        chain's KPM already has this property -- nothing new here), so a
        genuinely fine `delta` can require a moment count comparable to
        (or larger than) `n_window` itself, at which point boundary
        reflections contaminate the result regardless of how large
        `n_window` is -- there is no way around this for a fixed `delta`
        short of an actual infinite-boundary-condition (IBC) window
        method, out of scope here (see below). Prefer a coarser `delta`,
        or check that the correlator has visibly converged with growing
        `n_window`, for quantitative work (especially near a gapless
        point, where a fine `delta` is most tempting).

        opname_i/opname_j: named single-site operators, at sublattice
        position p_i (0..n_uc-1) of the window's central cell and p_i+r of
        whichever cell that lands in (r>=0 physical sites, see
        two_point_correlator's own r convention). Fermionic (parity-odd)
        names need no special handling here and get none: the finite window
        is an ordinary `Many_Body_Chain`, so its operators pass through
        `MultiOperator.to_terms()` and carry the *global*, finite-chain
        Jordan-Wigner string -- the correct convention for the finite object
        this method actually diagonalizes (pinned against exact free
        fermions in `tests/test_idmrg_window_fermionic.py`). This is
        unlike `td_dynamical_correlator`, which works with the infinite
        chain's own tensors directly and threads its own local string.

        n_window: number of unit-cell repeats in the finite window -- no
        default (see the convergence caveat above); must at least be able
        to fit p_i and p_i+r (checked below), but should be chosen much
        larger than that in practice.

        window_chain_kwargs: optional dict of attribute overrides applied
        to the temporary finite Many_Body_Chain before set_hamiltonian
        (e.g. dict(maxm=60, nsweeps=20, kpmmaxm=80, kpm_scale=0.5)) -- the
        same attributes an ordinary finite chain exposes
        (manybodychain.py's Many_Body_Chain.__init__), independent of this
        iDMRG chain's own self.maxm/etc.

        A key the temporary chain does not have raises TypeError, and so
        do `itensor_version` and `mode`, which the chain has but which
        cannot take effect here, since the window always runs on this
        chain's own backend, itensor_version=3 when the infinite chain is
        on 3 and "python" otherwise (a misspelled key used to be set where
        nothing reads it, and the call returned the default spectrum bit
        for bit; 2026-09-24b audit, finding 6).

        Remaining **kwargs (delta, kernel, es, ...) are
        forwarded to kpmdmrg.get_dynamical_correlator unchanged. Returns
        (es, correlator), exactly like a finite chain's own
        get_dynamical_correlator.

        Unlike vev/correlator, this does not need a solved infinite
        state (no dependency on a previously converged IDMRGResult or
        VUMPSResult -- it only needs the Hamiltonian specification from
        set_hamiltonian), so it works regardless of gs_method and of
        whether gs_energy() ran; self.itensor_version only picks the
        backend of the window.

        == A genuinely infinite-chain KPM (not implemented here) ==

        A KPM calculation that is exact in the thermodynamic limit (not
        just "checked to have converged in n_window") is possible in
        principle, via infinite boundary conditions (IBC, Phien/McCulloch/
        Vidal, PRB 86, 245107 (2012)) -- but is a substantially larger
        feature than this method, and is not implemented here:

        1. Cap the window's two ends with the *converged environment*
           (the HL/HR accumulated Hamiltonian blocks idmrg_ground_state
           already builds during growth, or an equivalent construction
           from the fixed-point machinery apply_mpo/imps_overlap already
           use) instead of plain open boundaries. This removes a real
           error source this method's open-boundary window has that
           `n_window` alone cannot fix no matter how large: an open
           chain's own ground state carries boundary artifacts (e.g.
           Friedel-oscillation-like features) that contaminate even the
           *central* region, not just the two edges, because the window's
           own DMRG ground-state search has no way to know it should
           match the true infinite bulk rather than terminate at a
           physical edge.
        2. Independently, removing the `n_window`-vs-moment-count
           constraint entirely (rather than just picking `n_window`
           comfortably larger than the expected moment count, as this
           method requires) needs the *active* window to grow by roughly
           one site per Chebyshev moment as the recursion proceeds
           (reusing the converged unit-cell tensors to extend the state
           on demand, similar in spirit to a "growing window" real-time
           TEBD/TDVP simulation on an infinite chain), rather than fixing
           a static `n_window` up front. Done this way, the calculation's
           cost is bounded only by the usual bond-dimension/computational
           budget of any DMRG calculation, not by a fixed geometric
           window guessed in advance.

        Both pieces reuse machinery this module already has (the HL/HR
        environment construction from idmrg_ground_state, and the
        fixed-point/transfer-matrix code apply_mpo/imps_overlap build
        on), but assembling them into a working IBC-window KPM
        implementation is a new, nontrivial feature in its own right, not
        a small patch on top of kpm_finite -- flagged as a known,
        deliberate follow-up rather than attempted here."""
        if self._h_intra is None:
            raise RuntimeError(
                "Infinite_Many_Body_Chain.kpm_finite called "
                "before set_hamiltonian")
        self._require_ground_state("kpm_finite")
        if not (0 <= p_i < self.n_uc):
            raise ValueError("kpm_finite: p_i must be in 0..{} "
                              "(n_uc-1), got {!r}".format(self.n_uc - 1, p_i))
        if r < 0:
            raise ValueError("kpm_finite: r must be >= 0")
        if n_window < 1:
            raise ValueError("kpm_finite: n_window must be >= 1")
        n_sites = n_window * self.n_uc
        center = n_window // 2
        s_i = center * self.n_uc + p_i
        s_j = s_i + r
        if s_j >= n_sites:
            raise ValueError(
                "kpm_finite: n_window={} is too small to fit "
                "opname_j at window site {} (p_i={}, r={}, central cell {}) "
                "-- increase n_window".format(n_window, s_j, p_i, r, center))
        from .manybodychain import Many_Body_Chain
        from . import kpmdmrg
        window_sites = self.site_types * n_window
        # the window follows this chain's own backend
        window_backend = self.itensor_version
        wc = Many_Body_Chain(window_sites, itensor_version=window_backend)
        window_chain_kwargs = dict(window_chain_kwargs or {})
        fixed = sorted(k for k in window_chain_kwargs
                       if k in ("itensor_version", "mode"))
        if fixed:
            raise TypeError(
                "kpm_finite: window_chain_kwargs cannot set %s: the finite "
                "window is always built on this chain's own backend and "
                "run through its KPM (DMRG) route, so the value would be "
                "stored on the temporary chain and ignored"
                % ", ".join(fixed))
        # a key must name a setting the chain holds: a private name or a
        # method passes hasattr() too, and setting it would overwrite
        # the chain's own state or behaviour rather than a setting
        unknown = sorted(k for k in window_chain_kwargs
                         if k.startswith("_") or not hasattr(wc, k)
                         or callable(getattr(wc, k)))
        if unknown:
            raise TypeError(
                "kpm_finite: unknown window_chain_kwargs key(s): %s. The "
                "keys are attributes of the temporary finite Many_Body_Chain "
                "(maxm, nsweeps, kpmmaxm, kpm_scale, kpm_n_scale, ...); a "
                "name it does not have would be stored where nothing reads "
                "it" % ", ".join(unknown))
        for k, v in window_chain_kwargs.items():
            setattr(wc, k, v)
        # the KPM below is the DMRG route of the session; a window that
        # mode.py answers by ED (too short for the two-site DMRG of the
        # backend) has no state on it
        from . import mode as _mode
        if _mode.resolve_mode(wc) != "DMRG":
            raise ValueError(
                "kpm_finite: a window of {} sites (n_window={}) is not "
                "solved by DMRG on itensor_version={!r} (it is too short "
                "for its two-site sweep, or the backend is not compiled), "
                "and the KPM of the window runs on the DMRG session; use a "
                "larger n_window".format(n_sites, n_window, window_backend))
        h_window = _window_hamiltonian(self._h_intra, self._h_inter, self.n_uc, n_window)
        wc.set_hamiltonian(h_window)
        op_i = wc.get_operator(opname_i, s_i)
        op_j = wc.get_operator(opname_j, s_j)
        return kpmdmrg.get_dynamical_correlator(wc, name=(op_i, op_j), **kwargs)

    def td_dynamical_correlator(self, opname_i, p_i, opname_j, n_window,
                                 dt=None, nt=None, x_values=None,
                                 maxdim=60, cutoff=1e-10, niter=50,
                                 connected=True, T=0., **kwargs):
        """Real-time dynamical correlator `S(k,omega)` of the infinite
        chain, via infinite-boundary-condition (IBC) window time evolution
        (Binder and Barthel, "Infinite boundary conditions for
        response functions and limit cycles in iDMRG", arXiv:1804.09163,
        Sec. V.1) -- computed for *every* k and every distance x from a
        *single* window TDVP evolution (`pyitensor.idmrg_window`'s own
        `dynamical_correlator_komega`), unlike `kpm_finite` (one run per
        `(opname_i, opname_j, r)` triple).

        This is the actual infinite-boundary-condition method
        `kpm_finite`'s own docstring flags as "not implemented here" (its
        own "A genuinely infinite-chain KPM" section, item 1: cap the
        window's two ends with the converged environment instead of plain
        open boundaries) -- built on real-time TDVP rather than
        KPM/Chebyshev, so item 2 of that same section ("growing window",
        needed there to remove a moment-count-vs-`n_window` constraint) is
        naturally moot here too: the window is IBC-capped with the *true*
        converged environment from the start, so there is no open-boundary
        artifact (e.g. Friedel-oscillation-like contamination of the
        window's own central region) to grow away from in the first
        place, unlike `kpm_finite`'s own open-boundary window.

        `itensor_version="python"` (needs `pyitensor.idmrg`'s own
        `IDMRGResult.env_HL`/`env_HR` snapshot) and `itensor_version=3`
        (native `mpscpp3.Chain::td_dynamical_correlator_window`, reusing
        ITensorTDVP's own boundary-tensor `tdvp()` overload directly rather
        than pyitensor's hand-rolled window-aware sweep -- see that
        method's own comment) are the two implemented backends; any other
        raises NotImplementedError.

        Both backends tile the *gauge-consistent* unit cell
        (`IDMRGResult.cell_raw` for `"python"`, `Chain::idmrg_cell_raw_`
        for v3), not the raw per-micro-step iDMRG factors: tiling the
        latter leaves the window's energy right while putting `S(x,t)`
        quantitatively wrong for *every* operator (it missed the exact
        `S(x,t=0) == correlator(...)` identity by up to ~1.7e-1 on a plain
        spin chain, with shape, finiteness and energy density all looking
        right, which is how it went unnoticed on v3 until 2026-08-29).
        Both now satisfy that identity to ~1e-10 or better. With
        `gs_method="vumps"` the window is built from the mixed gauge of the
        state and the environments of the Hamiltonian in it
        (`pyitensor.idmrg_window.from_vumps`), for any cell and any reach,
        and the kernels of "python" run on both backends. On
        `itensor_version=3` with `gs_method="idmrg"` every `center+x` has to
        lie inside the window, so `n_window` is raised, with a warning, when
        `x_values` reach further; the other routes pad the window with
        unevolved unit-cell copies.

        **Temperature.** `T > 0` gives the thermal correlator
        `Tr[rho A_x(t) B_0]`, from the purified thermal state of
        `_itebd_thermal` (bond dimension `maxm`) in the same window. The copy
        of the chain evolves with -H^T, so that the state outside the window
        is stationary (`pyitensor.idmrg_window.from_thermal`). No ground
        state is solved, and the kernels of "python" run on both backends.
        The spectrum has weight at negative frequency too, down by
        exp(-|omega|/T).

        **Fermionic operators.** A parity-odd pair (`C`/`Cdag`, either
        order) computes the physical fermionic correlator: the Jordan-Wigner
        string is threaded on both sides -- explicitly across the window on
        the ket (before the evolution, so it is evolved along with the
        perturbation) and across the bra at measurement time -- exactly as
        `correlator` does for the static case, and pinned against it by the
        exact `S(x, t=0) == correlator(...)` identity in
        `tests/test_idmrg_window_fermionic.py`. See
        `pyitensor.idmrg_window.apply_local_operator` for where the two
        semi-infinite strings are truncated and why that truncation is the
        same boundary approximation the IBC window already makes. A pair
        with odd *total* fermion parity (one fermionic operator against a
        parity-even one) raises: its string can never close. `connected=True`
        subtracts nothing for a parity-odd pair, whose disconnected
        background `<A><B>` is zero by symmetry.

        `opname_j` is applied at sublattice position `p_i` (0..n_uc-1) and
        evolved forward in time; `opname_i` is inserted at the shifted
        position `p_i`'s own site `+x` (bra side, *not* time-evolved) --
        see `pyitensor.idmrg_window.dynamical_correlator_td`'s own
        docstring for the precise (Schrödinger-picture, background-
        subtracted, ground-state-energy-shifted) convention this follows,
        matching the rest of this codebase's own established "TD" submode
        convention (`mpscpp3::quench_tdvp`'s `Hshift = H - EGS*Id`).

        `n_window`: number of unit-cell repeats in the window -- same
        convergence caveat as `kpm_finite`'s own `n_window` (check by
        increasing it and confirming results stop changing), except here
        the two ends are physically correct (IBC-capped) rather than
        open-boundary artifacts, so a much smaller margin should suffice
        in practice. A signal that comes back from an edge is warned, and so
        is one that leaves `x_values` (`idmrg_window.cone_errors`). `dt`/`nt`:
        TDVP time step and step count. The default `dt` is the largest 0.1/2^m
        that resolves the lines that `opname_j` makes
        (`idmrg_window.energy_reach`), so it is 0.1 for lines up to 10 and a
        `delta` up to 2, and a given `dt` that folds the lines is warned. The
        default `nt` gives the total time 6/`delta` (200 steps at `delta`=0), and
        a time shorter than about 3/`delta` is warned. The window has to hold the
        light cone of this time, so the cost grows as 1/`delta`^2; `maxdim`/`cutoff`/`niter`: TDVP
        truncation/Krylov-dimension controls (see
        `pyitensor.idmrg_window.window_tdvp_step`). `x_values`: distances
        (physical sites, relative to `opname_j`'s own site) to reconstruct
        `S(x,t)` for before Fourier transforming -- defaults to a
        conservative margin based on `n_window` (see
        `dynamical_correlator_td`'s own docstring); must stay within the
        causal cone for `nt*dt`, same spirit as `n_window` itself.
        `connected=True` (default) subtracts the disconnected background
        `<opname_i><opname_j>`, in a superposition of ordered states that of
        each state -- confirmed directly to matter (see
        `dynamical_correlator_td`'s own docstring): without it, the
        spatial Fourier transform is dominated by a spurious k=0
        contribution with no discernible dispersion structure.

        Remaining `**kwargs` (`ks`, `es`, `delta`, `window`, `factor`) are
        forwarded to `pyitensor.idmrg_window.dynamical_correlator_komega`
        unchanged -- `delta` (default 0.2) means the same Lorentzian-broadening thing
        here as in every other dynamical-correlator submode in this
        codebase (it reuses `timedependent.py`'s own
        `_fourier_transform_correlator` directly). Returns `(ks, es,
        Skw)`, `Skw` shaped `(len(ks), len(es))`."""
        if not (0 <= p_i < self.n_uc):
            raise ValueError("td_dynamical_correlator: p_i must be in 0..{} "
                              "(n_uc-1), got {!r}".format(self.n_uc - 1, p_i))
        self._require_ground_state("td_dynamical_correlator")
        held = self._sites_with("td_dynamical_correlator", opname_i)
        self._require_site_operator("td_dynamical_correlator", opname_j, p_i)
        parts_i = [self._operator_parts("td_dynamical_correlator", opname_i, p)
                   for p in range(self.n_uc)]
        parts_j = self._operator_parts("td_dynamical_correlator", opname_j, p_i)
        delta = kwargs.setdefault("delta", 0.2)
        if T < 0:
            raise ValueError("td_dynamical_correlator: T must be >= 0")
        twin = (self._ordered_twin("td_dynamical_correlator")
                if T == 0 and self.gs_method == "vumps" else None)
        if twin is not None: # the mean over the cells of the longer one
            m = twin.n_uc // self.n_uc
            runs = [twin.td_dynamical_correlator(
                opname_i, p_i + j * self.n_uc, opname_j, -(-n_window // m),
                dt=dt, nt=nt, x_values=x_values, maxdim=maxdim, cutoff=cutoff,
                niter=niter, connected=connected, **kwargs) for j in range(m)]
            return runs[0][0], runs[0][1], sum(r[2] for r in runs) / m
        if x_values is None:
            margin = max(1, n_window * self.n_uc // 4)
            x_values = range(-margin, margin + 1)
        # a site without the operator adds nothing to the sum over x
        x_values = [x for x in x_values if (p_i + x) % self.n_uc in held]
        if not x_values:
            raise ValueError("td_dynamical_correlator: none of x_values is a "
                             "site with the operator {!r}".format(opname_i))
        result = None  # stays None for the compiled route, v3 with iDMRG
        if T > 0:
            from .pyitensor import idmrg_window
            result = idmrg_window.from_thermal(
                self._itebd_thermal(T, self.maxm, self.cutoff),
                self._h_intra.op, self._h_inter.op, self._pyitensor_sites(),
                self.n_uc)
        elif self.gs_method == "vumps":
            result = self._mixed_gauge_state("td_dynamical_correlator")
            self._warn_superposition("td_dynamical_correlator")
        else:
            self._ensure_ground_state()
            self._warn_superposition("td_dynamical_correlator")
            if self._cell_is_dimerized():
                self._warn_dimerized_cell("td_dynamical_correlator")
            self._warn_sublattice_order("td_dynamical_correlator", *(
                name for _c, name in parts_i[held[0]] + parts_j))
            if self._engine == "python":
                result = self._result
        if result is not None and any(
                part != [(1.0, name)] for part, name in
                [(parts_i[p], opname_i) for p in held] + [(parts_j, opname_j)]):
            from .pyitensor.sites.quantities import Quantities
            result = copy.copy(result)
            result.sites_uc = Quantities(result.sites_uc)
        dt = self._window_time_step(result, opname_j, p_i, dt, delta)
        if nt is None:
            nt = int(np.ceil(6.0 / delta / dt)) if delta > 0 else 200
        background = None
        if (T == 0 and connected and not is_fermionic(opname_i)
                and not is_fermionic(opname_j) and self._is_superposed()):
            background = self._background_of_states(opname_i, opname_j)
        if result is not None:
            from .pyitensor import idmrg_window
            return idmrg_window.dynamical_correlator_komega(
                result, n_window, opname_i, opname_j, dt, nt,
                cutoff=cutoff, maxdim=maxdim, niter=niter, x_values=x_values,
                connected=connected, p_i=p_i, background=background,
                held=held, **kwargs)
        xs_in = sorted(x_values)
        # the compiled window holds every x explicitly, "python" pads it
        from .pyitensor.idmrg_window import _default_center
        n_asked = n_window
        if self.n_uc == 1: # its cell has two sites
            n_asked = n_window = n_window + n_window % 2
        while n_window >= 1:
            center = _default_center(n_window, self.n_uc, p_i)
            if center + xs_in[0] >= 1 and (center + xs_in[-1]
                                           <= n_window * self.n_uc):
                break
            n_window += 2 if self.n_uc == 1 else 1
        if n_window != n_asked:
            warnings.warn(
                "td_dynamical_correlator: x_values reach outside a window of "
                "n_window={} cells, and n_window={} is used".format(
                    n_asked, n_window), RuntimeWarning, stacklevel=2)
        from .pyitensor.idmrg_window import checked_skomega, window_edges
        edges = window_edges(center, n_window * self.n_uc, self.n_uc, held)
        xs = sorted(set(xs_in).union(edges))
        S = np.zeros((nt, len(xs)), dtype=complex)
        # one run per name that the sites give to the two operators
        for name_i in dict.fromkeys(name for part in parts_i for _c, name in part):
            weights = np.array([sum(c for c, name in parts_i[(p_i + x) % self.n_uc]
                                    if name == name_i) for x in xs])
            at = np.flatnonzero(weights)
            for c, name_j in parts_j if len(at) else ():
                ts, _xs, part = self._session3.td_dynamical_correlator_window(
                    n_window, name_i, name_j, dt, nt, [xs[k] for k in at],
                    maxdim, cutoff, niter, connected and background is None, p_i)
                S[:, at] += c * weights[at] * np.asarray(part)
        if background is not None:
            S = np.asarray(S) - np.array([background(center - 1, x)
                                          for x in xs])[None, :]
        ks = kwargs.pop("ks", None)
        es = kwargs.pop("es", None)
        delta = kwargs.pop("delta")
        window = kwargs.pop("window", [-1, 10])
        factor = kwargs.pop("factor", 1)
        if kwargs:
            raise TypeError("td_dynamical_correlator: unexpected kwargs {!r} "
                             "for itensor_version=3".format(list(kwargs)))
        return checked_skomega(ts, xs, S, dt, xs_in, edges, ks=ks, es=es,
                               window=window, delta=delta, factor=factor)


class Infinite_Spin_Chain(Infinite_Many_Body_Chain):
    """Infinite counterpart of spinchain.Spin_Chain: a unit cell of `spins`
    (a list of n_uc spin labels, e.g. "1/2","1",... -- see
    spinchain.label2site), with SxC/SyC/SzC/SxL/SyL/SzL/SxR/SyR/SzR
    per-site operator lists (length n_uc each)."""

    def __init__(self, spins, **kwargs):
        from .spinchain import label2site
        site_types = [label2site[s] for s in spins]
        Infinite_Many_Body_Chain.__init__(self, site_types, **kwargs)
        n = self.n_uc
        for name in ("Sx", "Sy", "Sz"):
            for group in ("L", "C", "R"):
                setattr(self, name + group,
                        [self.get_operator(name, i, group) for i in range(n)])
