"""Thermal averages of any chain on DMRG, by purification.

chain.vev(O, T=T) on itensor_version="python", 3 and "julia_live" comes
here. The start is |I> = sum_s |s>|s>/sqrt(D) on a doubled chain, site and
ancilla in turn (manybodydos._pairs), the state of infinite temperature of
every site type, and in a conserved sector the one of the sector, which
gives the canonical average. |Psi> = e^{-H/(2T)}|I>, with H on the physical
sites, has <Psi|O|Psi> = Tr[e^{-H/T} O]/Tr e^{-H/T}. The evolution is that
of Thermal_Spin_Chain (thermal.anneal, thermal.anneal_implicit).

The averages of a non-Hermitian H take two states, |R> = e^{-H/(2T)}|I> and
|L> = e^{-H^dagger/(2T)}|I>, since Tr[e^{-H/T} O] = <L|O|R> (thermal_pair).

A spectrum of a non-Hermitian H, or a quench from its thermal state, needs
<L| as the bra and |R> as the ket. Both are one state |W> = |R>|up> + |L>|dn>
of a chain with one spin 1/2 more (nh_pair), so <L|X|R> = <W|X S^-|W>.

The last purified state of a chain is kept, so several averages at one
temperature cost one evolution.
"""

import warnings
import weakref

import numpy as np

from . import capabilities
from . import multioperator

# {chain: (key, Hamiltonian, doubled chain, state or (L, R))}. Not an attribute
# of the chain, so that a copy or a pickle of it does not carry the state.
_kept = weakref.WeakKeyDictionary()
# {chain: (key, Hamiltonian, {function of _band: its result})}
_edges = weakref.WeakKeyDictionary()

# Taylor steps between two projections on the sector. The weight that
# rounding puts outside grows by at most e^(2*step) per step, e^4 here.
PROJECT_EVERY = 4
# The schmidt weight at the cut of a full bond above which the average is
# warned, naming maxm.
CUT_TOL = 1e-7
# The error of the average of a non-Hermitian H above which it is warned: the
# amplitude cut from |L> or |R> over their overlap.
PAIR_TOL = 1e-3
# The weight that a cutoff leaves out of |L> and |R>, in units of the cutoff.
# Measured on 5 and 6 sites with a hopping 8 to 20 times larger to one side:
# the amplitude lost was 1.6 to 5.5 times the square root of the cutoff
PAIR_CUTOFFS = 40.0
# The lowest cutoff that the pair is evolved again with
PAIR_CUTOFF_MIN = 1e-16
# Taylor applications per implicit solve above which the implicit grid is
# taken (thermal.anneal_counts), by backend. On julia_live a solve costs 1.6
# to 2.4 applications on 6 to 12 sites, so 8 is on the side of the Taylor
# steps, from which the grid differs by 1e-5 in the energy.
IMPLICIT_RATIO = {3: 4.0, "python": 8.0, "julia_live": 8.0}


class ThermalTruncationWarning(RuntimeWarning):
    """The bond dimension limits a purified state."""


def doubled_operator(O):
    """O on the physical sites (even ones) of the doubled chain. Its strings
    are explicit: the names A, Adag and F get none of their own."""
    X = multioperator.MultiOperator()
    X.op = [[c] + [[name, 2*(i - 1)] for (name, i) in factors]
            for (c, factors) in O.to_terms()]
    return X


def _doubled_chain(self):
    from .manybodychain import Many_Body_Chain
    out = Many_Body_Chain([s for s in self.sites for _ in (0, 1)],
                          itensor_version=self.itensor_version)
    for name in ("maxm", "cutoff", "mpomaxm", "verbose", "compress_method",
                 "nsweeps", "noise"):
        setattr(out, name, getattr(self, name))
    return out


def _left_gauge(arrays):
    """The arrays with the centre on the first site"""
    arrays = [np.asarray(a) for a in arrays]
    for k in range(len(arrays) - 1, 0, -1):
        a = arrays[k]
        q, r = np.linalg.qr(a.reshape(a.shape[0], -1).conj().T)
        arrays[k] = q.conj().T.reshape((-1,) + a.shape[1:])
        arrays[k - 1] = np.tensordot(arrays[k - 1], r.conj().T, axes=(2, 0))
    return arrays


def _site_charges(self, doubled=True, sector=None):
    """The charges of the sector (default: that of the chain) on the sites of
    the chain, or of the doubled chain with zero on the ancillas, as one
    integer per state, the target and the modulus of the integers, 0 when
    every charge is additive"""
    from .multioperatortk.charge import chain_sites, moduli
    from .pyitensor.blocks import packed
    from .pyitensor.sites.siteset import key_modulus
    sites = chain_sites(self)
    n = len(self.sites)
    tables, target, stride, digits = [], 0, 1, []
    # the charges modulo m last, as key_modulus wants them
    for m, name, value in sorted((moduli(self, (k,))[0], k, v) for k, v in
                                 (sector or self.conserved_sector).items()):
        t = []
        for i in range(1, n + 1):
            d = sites.dim(i)
            t.append(np.array([sites.state_charge(i, s, (name,))[0]
                               for s in range(1, d + 1)], dtype=np.int64))
            if doubled:
                t.append(np.zeros(d, dtype=np.int64))
        tables.append(t)
        target += stride*int(value)
        base = 4*int(sum(np.max(np.abs(q)) for q in t)) + 3 # as packed()
        digits.append((base, m))
        stride *= base
    mod = key_modulus(digits)
    return packed(tables), target % mod if mod else target, mod


def _projector(self, doubled):
    """The projection of a state of the doubled chain on the sector of the
    physical sites"""
    return sector_projector(doubled, *_site_charges(self))


def sector_projector(doubled, keys, target, mod=0):
    """The projection of a state of the chain `doubled` on the charge
    `target`, by one sweep of singular values inside the charges `keys`,
    which add modulo mod when it is not 0"""
    from .pyitensor.blocks import _forward
    from . import mpsinterop

    def project(wf):
        a = _left_gauge(mpsinterop.export_arrays(wf))
        sites, _, X, q = _forward(a[0], a[1:], keys, mod=mod)
        sites.append(np.where((q == target).reshape(X.shape[:-1] + (1,)),
                              X, 0))
        return mpsinterop.from_arrays(doubled, sites)
    return project


def cut_weight(arrays, maxm):
    """The largest Schmidt weight at the cut of a bond that is full at maxm,
    the maxm-th weight there times maxm, 0 when no bond is full. An estimate
    of what the bond dimension left out. The projection on a sector splits
    the states of a bond by charge, so there are more than maxm of them and
    the last ones carry nothing."""
    arrays = _left_gauge(arrays)
    X, worst = arrays[0], 0.0
    norm = np.linalg.norm(X)
    for B in arrays[1:]:
        u, s, vh = np.linalg.svd(X.reshape(-1, X.shape[-1]),
                                 full_matrices=False)
        if len(s) >= maxm:
            worst = max(worst, maxm*float(s[maxm-1]/norm)**2)
        X = np.tensordot(s[:, None]*vh, B, axes=(1, 0))
    return worst


def _band(self, h, key, of):
    """of(chain without the sector, h), kept. of is thermal.band_edges, which
    gives (emin, emax), or mpsalgebra.general_band, which gives (width, center)
    also for a non-Hermitian h. The caller names it: an h that is Hermitian in
    the sector can need the second one, since the doubled chain has no sector."""
    kept = _edges.get(self)
    if kept is None or kept[0] != key or kept[1] is not self.hamiltonian:
        kept = _edges[self] = (key, self.hamiltonian, {})
    if of not in kept[2]:
        chain = self.clone()
        chain.set_conserved_sector()
        kept[2][of] = of(chain, h)
    return kept[2][of]


def _thermal_hamiltonian(self):
    """The Hamiltonian of the chain as a sum of operators, or why a thermal
    average on DMRG cannot take it"""
    from . import groundstate
    from .multioperatortk.staticoperator import symbolic
    groundstate.require_hamiltonian(self)
    if self.itensor_version not in (3, "python", "julia_live"):
        raise capabilities.REFUSAL(
            "vev with T>0 on DMRG runs on itensor_version=3, \"python\" and "
            "\"julia_live\" (got %r); use mode=\"ED\" or metts_vev()"
            % (self.itensor_version,))
    h = symbolic(self.hamiltonian)
    if h is None:
        raise capabilities.REFUSAL(
            "vev with T>0 on DMRG needs a Hamiltonian given as a sum of "
            "operators, not as an MPO")
    return h


def _reusable(self, T):
    """(key, what _kept holds for the chain at T with its settings, or None)"""
    from . import groundstate
    solver = (self.itensor_version, groundstate.solver_key(self))
    key = (float(T), solver, self.compress_method)
    kept = _kept.get(self)
    if kept is not None and kept[0] == key and kept[1] is self.hamiltonian:
        return key, kept[2:]
    return key, None


def thermal_pair(self, T):
    """(doubled chain, L, R), normalized states with
    <L|O|R>/<L|R> = Tr[e^{-H/T} O]/Tr e^{-H/T}. For a Hermitian H both are the
    purified state. For a non-Hermitian H they are e^{-H^dagger/(2T)}|I> and
    e^{-H/(2T)}|I>. A single state e^{-H/T}|I> against |I> would do too, but
    their overlap falls exponentially with the size also for a Hermitian H,
    where that of L and R is one."""
    if hasattr(self, "_thermal_chain"): # a Spinon_Chain, on its own space
        return thermal_pair(self._thermal_chain(T), T)
    h = _thermal_hamiltonian(self)
    if self.is_hermitian(h):
        doubled, wf = purified_state(self, T)
        return doubled, wf, wf
    key, kept = _reusable(self, T)
    if kept is not None:
        return (kept[0], *kept[1])
    from . import mpsalgebra, mpsinterop, thermal
    from .manybodydos import _pairs
    doubled = _doubled_chain(self)
    start = mpsinterop.from_arrays(doubled, _pairs(self))
    L = R = start
    lost = 0.0
    if np.isfinite(T):
        width, center = _band(self, h, key[1], mpsalgebra.general_band)
        project = _projector(self, doubled) if self.conserved_sector else None

        def evolved(h, center):
            # the norm of H - center bounds the step, not its levels
            return thermal.anneal(doubled, doubled_operator(h), start, T,
                                  erange=(-width/2, width/2), center=center,
                                  step=1.0, project=project,
                                  every=2*PROJECT_EVERY, verbose=False)
        while True:
            L = evolved(h.get_dagger(), np.conj(center))
            R = evolved(h, center)
            cut = max(cut_weight(mpsinterop.export_arrays(x), self.maxm)
                      for x in (L, R))
            # the cutoff is relative to the states, and the averages to their
            # overlap; where maxm cuts more, a lower one does not help
            goal = (PAIR_TOL*abs(L.dot(R)))**2
            if cut > goal or doubled.cutoff <= max(goal/PAIR_CUTOFFS,
                                                   PAIR_CUTOFF_MIN):
                break
            doubled.cutoff = max(goal/(100*PAIR_CUTOFFS), PAIR_CUTOFF_MIN)
        lost = cut + PAIR_CUTOFFS*doubled.cutoff
    overlap = abs(L.dot(R))
    if not np.sqrt(lost) <= PAIR_TOL*overlap or not overlap > 1e-6:
        warnings.warn(
            "thermal average of a non-Hermitian Hamiltonian on DMRG: the "
            "error is about %.1e. The left and the right state have an "
            "overlap of %.1e, and a weight of about %.1e is cut from them; "
            "raise maxm (now %d) or T"
            % (max(np.sqrt(lost), 1e-9)/max(overlap, 1e-300), overlap, lost,
               self.maxm), ThermalTruncationWarning, stacklevel=5)
    _kept[self] = (key, self.hamiltonian, doubled, (L, R))
    return doubled, L, R


def purified_state(self, T):
    """(doubled chain, normalized purified state) of the chain at T"""
    from . import mpsinterop, thermal
    from .manybodydos import _pairs
    if hasattr(self, "_thermal_chain"): # a Spinon_Chain, on its own space
        return purified_state(self._thermal_chain(T), T)
    h = _thermal_hamiltonian(self)
    if not self.is_hermitian(h):
        raise capabilities.REFUSAL(
            "the thermal state on DMRG needs a Hermitian Hamiltonian here; a "
            "non-Hermitian one has the averages vev(O, T=T)")
    key, kept = _reusable(self, T)
    if kept is not None:
        return kept
    solver = key[1]
    doubled = _doubled_chain(self)
    wf = mpsinterop.from_arrays(doubled, _pairs(self))
    if np.isfinite(T):
        edges = _band(self, h, solver, thermal.band_edges)
        X = doubled_operator(h)
        project = _projector(self, doubled) if self.conserved_sector else None
        if project is None and _takes_implicit(self, X, T, edges):
            wf = thermal.anneal_implicit(doubled, X, wf, T, erange=edges)
        else:
            wf = thermal.anneal(doubled, X, wf, T, erange=edges,
                                project=project, every=PROJECT_EVERY,
                                verbose=False)
        lost = cut_weight(mpsinterop.export_arrays(wf), self.maxm)
        if lost > CUT_TOL:
            warnings.warn(
                "thermal average on DMRG: the bond dimension of the purified "
                "state is full, with a weight of about %.1e at its cut; "
                "raise maxm (now %d)" % (lost, self.maxm),
                ThermalTruncationWarning, stacklevel=5)
    _kept[self] = (key, self.hamiltonian, doubled, wf)
    return doubled, wf


def _takes_implicit(self, X, T, edges):
    """Whether the implicit steps on a logarithmic grid are the cheaper
    evolution, at low T (thermal.auto_anneal_method has the reasons)"""
    from . import imaginarytime, thermal
    unit = imaginarytime._unit(X.simplify())
    if not (T <= thermal._AUTO_TMAX*unit and edges[1] > edges[0]):
        return False
    taylor, implicit = thermal.step_counts(X, T, edges)
    return taylor >= IMPLICIT_RATIO[self.itensor_version]*implicit


def thermal_vev(self, O, T, npow=1):
    """Tr[e^{-H/T} O^npow]/Tr e^{-H/T} on DMRG"""
    T = float(T)
    if not T > 0.0:
        raise ValueError("vev: T must be positive, got T=%r" % T)
    from . import sectorpair
    from .multioperatortk.staticoperator import symbolic
    O = multioperator.obj2MO(symbolic(O))
    # as at T=0 and on ED
    sectorpair.require_conserved(self, (O,), "vev: the operator")
    doubled, L, R = thermal_pair(self, T)
    X = doubled_operator(O)
    if L is R:
        return doubled.vev(X, wf=R, npow=npow)
    if npow == 0:
        return 1.0
    ket = R
    for _ in range(npow - 1):
        ket = doubled.applyoperator(X, ket)
    return L.aMb(X, ket)/L.dot(R)


def thermal_correlation_matrix(self, T, operators=None, basis="electron",
                               dmmode=None):
    """Tr[e^{-H/T} X_i^dagger X_j]/Tr e^{-H/T} on DMRG, with the keywords of
    get_correlation_matrix_zeroT; every dmmode names the same matrix"""
    from .entropytk import correlationentropy as ce
    if basis not in ce.DM_BASES:
        raise ValueError("get_correlation_matrix: basis=%r is not recognized;"
                         " expected one of %s" % (basis, ce.DM_BASES))
    if dmmode is not None and dmmode not in ce.DM_MODES:
        raise ValueError("get_correlation_matrix: dmmode=%r is not "
                         "recognized; expected one of %s"
                         % (dmmode, ce.DM_MODES))
    if operators is None:
        from .fermionchain import electron_modes
        modes = electron_modes(self)
        if modes is None:
            raise ValueError("get_correlation_matrix: this chain (%s) is not "
                             "fermionic; pass operators= explicitly"
                             % type(self).__name__)
        operators = modes[0] + (modes[1] if basis == "Nambu" else [])
    elif basis == "Nambu":
        operators = ce.nambu_operators(operators)[0]
    T = float(T)
    if not T > 0.0:
        raise ValueError("get_correlation_matrix: T must be >= 0, got T=%r"
                         % T)
    return thermal_overlaps(self, T, operators)


def thermal_overlaps(self, T, operators):
    """The matrix Tr[e^{-H/T} X_i^dagger X_j]/Tr e^{-H/T}"""
    doubled, L, R = thermal_pair(self, T)
    # each operator on the state, truncated like it, and their overlaps
    xs = [doubled.applyoperator(doubled_operator(X), R) for X in operators]
    n = len(xs)
    if L is not R: # the matrix is not Hermitian
        ys = [doubled.applyoperator(doubled_operator(X), L) for X in operators]
        return np.array([[y.dot(x) for x in xs] for y in ys],
                        dtype=np.complex128).reshape(n, n)/L.dot(R)
    out = np.zeros((n, n), dtype=np.complex128)
    for i in range(n):
        for j in range(i, n):
            out[i, j] = xs[i].dot(xs[j])
            out[j, i] = np.conj(out[i, j])
    return out


# The submodes that take a state in the middle of the spectrum. SECTOR sums
# over the lowest states of the target sector, and is not one of them. EX does
# not use the purified state, but the lowest states of the chain (dcex.py).
# TASK works in the tangent space of the purified state, which holds the
# excitations of low temperatures; it measures the spread of its poles and
# warns where it does not. On the contour of TDZ the lines at negative
# frequencies grow, so its default angle is half the one of T=0 (tdz.py).
# CVMimag is served by CVM_explicit, with a warning.
SUBMODES = ("KPM", "TD", "TDZ", "CVM", "CVM_explicit", "CVMimag", "ROOTN",
            "TASK", "EX")


def _on_ancilla(m, sites, i):
    """[(coefficient, name)] of the site i whose sum is the matrix m, a
    multiple of one named operator plus one of the identity, or None"""
    st = sites.site_type(i)
    one = np.eye(len(m))
    if np.allclose(m, m[0, 0]*one, atol=1e-12):
        return [(complex(m[0, 0]), "Id")]
    for name in sorted(st._OPS):
        o = np.asarray(st.matrix(name))
        A = np.stack([o.reshape(-1), one.reshape(-1)], axis=1)
        x = np.linalg.lstsq(A, m.reshape(-1), rcond=None)[0]
        if np.allclose(A @ x, m.reshape(-1), atol=1e-12):
            return [(complex(c), k) for c, k in zip(x, (name, "Id"))
                    if abs(c) > 1e-12]
    return None


def _mirrored(self, h, caller="get_dynamical_correlator"):
    """h^T on the ancillas (odd sites): conj(h) for a Hermitian h, with each
    matrix replaced by its conjugate"""
    from .multioperatortk.charge import chain_sites
    sites = chain_sites(self)
    kept = {}
    out = multioperator.MultiOperator()
    out.op = []
    for c, factors in h.to_terms():
        terms = [[complex(np.conj(c))]]
        for name, i in factors:
            key = (sites.site_type(i), name)
            if key not in kept:
                m = np.asarray(key[0].matrix(name)).conj()
                kept[key] = _on_ancilla(m, sites, i)
            if kept[key] is None:
                raise capabilities.REFUSAL(
                    "%s: T>0 on DMRG has no conjugate of the operator %r; "
                    "use mode=\"ED\"" % (caller, name))
            terms = [[t[0]*x] + t[1:] + ([] if other == "Id"
                                         else [[other, 2*(i - 1) + 1]])
                     for t in terms for x, other in kept[key]]
        out.op += [t if len(t) > 1 else t + [["Id", 1]] for t in terms]
    return out


def _copy_settings(self, chain):
    """Give chain the settings of the spectral methods of this chain"""
    for key, value in vars(self).items():
        if key.startswith(("kpm", "cvm", "tevol", "tdvp", "cbe", "inverse")) \
                and key in vars(chain) and "certificate" not in key:
            setattr(chain, key, value)


def _own_settings(self, doubled, wf):
    """A clone of the doubled chain with the settings of the spectral methods
    of this chain, and the state wf on it"""
    chain = doubled.clone()
    _copy_settings(self, chain)
    return chain, chain.import_mps(wf)


def nh_pair(self, T, resolvent=False):
    """(chain, W, overlap) of a chain with a non-Hermitian H: the doubled
    chain with one spin 1/2 more, |W> = |R>|up> + |L>|dn> of thermal_pair on
    it, and <L|R>. With resolvent=True a chain on v3 gives a "python" one,
    whose sweeps run on the charge blocks of H - H^T. On v3 they are dense,
    with a GMRES of many products for each pair of sites."""
    from .fermionchain import _paired_chain
    doubled, L, R = thermal_pair(self, T)
    version = "python" if resolvent and self.itensor_version == 3 else None
    chain, W = _paired_chain(doubled, L, R, version)
    _copy_settings(self, chain)
    return chain, W, L.dot(R)


def _on_pair(chain, X, name):
    """X times the matrix `name` of the last spin of nh_pair: S- between W and
    W takes <L| and |R>, and up projects on |R>"""
    n = len(chain.sites) - 1
    if name == "up":
        return X*(0.5*multioperator.obj2MO([("Id", n)])
                  + multioperator.obj2MO([("Sz", n)]))
    return X*multioperator.obj2MO([(name, n)])


def _difference(self, h, caller):
    """H - H^T, with H^T on the ancillas, and with the projected Hamiltonian
    of a Spinon_Chain there (difference_chain)"""
    below = h
    if hasattr(self, "_thermal_chain"):
        from .multioperatortk.staticoperator import symbolic
        below = symbolic(self._level_hamiltonian())
    return doubled_operator(h) - _mirrored(self, below.get_dagger(), caller)


def nh_correlator(self, A, B, T, submode, delta=1e-1,
                  es=np.linspace(0., 5., 300), info=False, **kwargs):
    """The correlator of edtk/nhthermal.py on DMRG, for a non-Hermitian H:
    <L|A (z - L_H)^-1 B|R>/<L|R> with L_H = H - H^T, by the direct sweeps of
    submode="CVM_explicit", or the density of the non-Hermitian KPM"""
    from . import cvmexplicit
    from .multioperatortk.staticoperator import symbolic
    if submode not in ("CVM", "CVM_explicit", "KPM"):
        raise NotImplementedError(
            "get_dynamical_correlator: submode=%r has no version for a "
            "non-Hermitian Hamiltonian at T>0, which has KPM, CVM and "
            "CVM_explicit" % (submode,))
    caller = "get_dynamical_correlator"
    es = np.asarray(es)
    X = _difference(self, symbolic(self.hamiltonian), caller)
    A, B = doubled_operator(A), doubled_operator(B)
    if submode == "KPM":
        from .mpsalgebra import general_band, push_sweep_params
        from .nonhermitian.kpm import _bounded, nhkpm_curve
        E_max = kwargs.pop("E_max", None)
        n, kernel = kwargs.pop("n", 200), kwargs.pop("kernel", "jackson")
    if kwargs:
        raise TypeError("get_dynamical_correlator: unknown keyword(s) %s at "
                        "T>0" % ", ".join(sorted(kwargs)))
    if submode == "KPM":
        # H - H^T has the levels E_m - E_n, and twice the widths of H
        E_max = _bounded(E_max, lambda: (2.*_band(
            self, symbolic(self.hamiltonian), _reusable(self, T)[0][1],
            general_band)[0], 0.), es + 1j*delta, n, delta)
        doubled, L, R = thermal_pair(self, T)
        chain, R = _own_settings(self, doubled, R)
        L = chain.import_mps(L)
        chain.set_hamiltonian(X)
        push_sweep_params(chain)
        L = L*(1.0/np.conj(L.dot(R)))
        return es, nhkpm_curve(chain, 0.0, L, R, (A, B), delta, es, E_max, n,
                               kernel)
    chain, W, overlap = nh_pair(self, T, resolvent=True)
    chain.set_hamiltonian(X)
    from .mpsalgebra import push_sweep_params
    push_sweep_params(chain)
    out = cvmexplicit.dynamical_correlator(
        chain, _on_pair(chain, A, "S-"), _on_pair(chain, B, "up"), es, delta,
        info=info, submode=submode, wf=W, e0=0.0)
    return (es, out[1]/overlap) + tuple(out[2:])


def nh_green_function(self, es, delta, A, B, T):
    """G^R of get_gr at T>0 for a non-Hermitian H on DMRG"""
    from .fermionchain import _gr_dmrg
    from .multioperatortk.staticoperator import symbolic
    X = _difference(self, symbolic(self.hamiltonian), "get_gr")
    chain, W, overlap = nh_pair(self, T, resolvent=True)
    chain.set_hamiltonian(X)
    return _gr_dmrg(chain, es, delta, doubled_operator(A),
                    doubled_operator(B), e0=0.0, pair=(chain, W))/overlap


def difference_chain(self, T, caller="get_dynamical_correlator"):
    """The doubled chain with L = H - H^T set and the thermal state |Psi> of
    this chain as its ground state, L|Psi> = 0 (thermal_correlator). On a
    Spinon_Chain L = H - H'^T, with H' the projected Hamiltonian that gives
    the states of its thermal average their energies"""
    from .multioperatortk.staticoperator import symbolic
    chain, wf = _own_settings(self, *purified_state(self, T))
    h = below = symbolic(self.hamiltonian)
    if hasattr(self, "_thermal_chain"):
        below = symbolic(self._level_hamiltonian())
    chain.set_hamiltonian(doubled_operator(h) - _mirrored(self, below, caller))
    chain.set_gs(wf)
    return chain


def thermal_distribution(self, X, T, A=None, B=None,
                         caller="get_distribution", **kwargs):
    """(x, p(x)) of the operator X in the thermal state, p(x) =
    1/Z sum_n e^{-E_n/T} <n|delta(x-X)|n>, from the purified state on DMRG,
    or its moments with caller="get_distribution_moments". A and B are the
    operators of <n|B^dagger delta(x-X) A|n>."""
    from .operatornames import require_symbolic
    hermitian = self.is_hermitian(_thermal_hamiltonian(self))
    ops = [doubled_operator(multioperator.obj2MO(1) if O is None
                            else require_symbolic(O, caller)) for O in (A, B)]
    if hermitian:
        chain, wf = _own_settings(self, *purified_state(self, T))
        kwargs.update({key: x for key, O, x in zip("AB", (A, B), ops)
                       if O is not None})
    else: # A on |R> and B on |L>, both next to |up>
        chain, wf, overlap = nh_pair(self, T)
        kwargs["A"] = _on_pair(chain, ops[0], "up")
        kwargs["B"] = _on_pair(chain, ops[1], "S+")
    X = doubled_operator(require_symbolic(X, caller))
    out = getattr(chain, caller)(X=X, wf=wf, **kwargs)
    self.kpm_window_certificate = chain.kpm_window_certificate
    if hermitian: return out
    if caller == "get_distribution": return out[0], out[1]/overlap
    return (np.asarray(out[0])/overlap,) + tuple(out[1:])


def spectral_route(self, kwargs, caller):
    """Whether a spectral function is made of dynamical correlators and not
    of the states of the sectors (sectordc.py): at T>0, for a given submode=,
    for an H that conserves no charge, and for one that is not Hermitian"""
    from .multioperatortk import charge
    from .multioperatortk.staticoperator import symbolic
    from .sectorpair import hermitian_beyond
    if not kwargs.get("T", 0.) >= 0.:
        raise ValueError("%s: T must be >= 0, got %r" % (caller, kwargs["T"]))
    if (kwargs.get("T", 0.) > 0. or "submode" in kwargs
            or kwargs.get("manifold")):
        return True
    kwargs.pop("T", None)
    h = symbolic(self.hamiltonian)
    if self.hamiltonian is not None and not hermitian_beyond(self):
        for key in ("return_poles", "sector", "conserve", "connected"):
            if kwargs.get(key):
                raise capabilities.REFUSAL(
                    "%s: %s= belongs to the sum over orthogonal eigenstates of "
                    "a sector, which a non-Hermitian H does not have"
                    % (caller, key))
            kwargs.pop(key, None)
        warnings.warn("%s: the Hamiltonian is not Hermitian, so it is made of "
                      "resolvents (submode=\"CVM\" of get_dynamical_correlator) "
                      "and not of a sum over the eigenstates of the sectors, "
                      "and w=0 is the chemical potential in H. A level whose "
                      "imaginary part is more than delta away from that of E_0 "
                      "has no weight in its integral" % caller,
                      RuntimeWarning, stacklevel=3)
        for key in ("nex", "weight_tol", "quiet"):  # of the sum over states
            kwargs.pop(key, None)
        return True
    if (h is None or self.conserved_sector or kwargs.get("return_poles")
            or kwargs.get("sector") is not None
            or kwargs.get("conserve") is not None):
        return False
    offered = charge.offered_qn_names(self)
    if not offered or charge.conserved_qn_names(self, h, offered):
        return False
    warnings.warn("%s: H conserves no charge, so there are no sectors to sum "
                  "over; the correlators of get_dynamical_correlator are used "
                  "instead, and w=0 is the chemical potential in H" % caller,
                  RuntimeWarning, stacklevel=3)
    for key in ("nex", "weight_tol", "quiet"):  # of the sum over states
        kwargs.pop(key, None)
    return True


def _ed_spaces(self, T, leaves):
    """(the ED object of the thermal states, that of the space they evolve
    in), the second None when it is the same one. leaves is whether an
    operator leaves the conserved sector. The states of a Spinon_Chain are
    those of its thermal chain, and evolve with H in the whole space."""
    if hasattr(self, "_thermal_chain"):
        return self._thermal_chain(T).get_ED_obj(), \
            self._evolution_chain().get_ED_obj()
    if not leaves:
        return self.get_ED_obj(), None
    full = self.clone()
    full.set_conserved_sector()
    return self.get_ED_obj(), full.get_ED_obj()


def evolve_and_measure(self, operator=None, T=0., nt=1000, dt=1e-2, h=None,
                       mode="DMRG", start=None, info=False):
    """(ts, <O(t)>) after a quench from a thermal state,

        <O(t)> = Tr[rho(0) e^{iht} O e^{-iht}], rho(0) = e^{-H/T}/Z,

    with H the Hamiltonian of the chain and h that of the evolution. On DMRG
    the purified state evolves under h on the physical sites
    (timedependent.evolve_and_measure_dmrg). For a non-Hermitian h the trace
    of rho(t) = e^{-iht} rho(0) e^{ih^dagger t} is kept at its first value, as
    the norm of a state at T=0. In a conserved sector rho(0) is
    the canonical one, and h and O have to conserve it.

    start=A applies an operator to the thermal state first, rho(0) ->
    A rho(0) A^dagger, not normalized (timedependent.evolution_ABA). A and O
    may then leave the sector. O may be a list, measured along one
    evolution.

    For a non-Hermitian H rho(0) is |L> and |R> of thermal_pair, traced over
    the ancillas, and both states evolve under e^{-iht}."""
    from . import groundstate, sectorpair, timedependent
    from .multioperatortk.staticoperator import symbolic
    T = float(T)
    if not T > 0.0:
        raise ValueError("evolve_and_measure: T must be >= 0, got T=%r" % T)
    if operator is None:
        raise ValueError("evolve_and_measure: give the operator to measure")
    groundstate.require_hamiltonian(self)
    many = isinstance(operator, (list, tuple))
    Os = list(operator) if many else [operator]
    if not Os:
        raise ValueError("evolve_and_measure: give at least one operator")
    # an h(t) is a function of the time, taken at one time for the checks
    drive = h if timedependent.driven_hamiltonian(h) else None
    if drive is not None:
        h = drive(0.5*dt)
    ops = [self.hamiltonian, self.hamiltonian if h is None else h]
    ops = [symbolic(x) for x in ops + Os + ([] if start is None else [start])]
    if any(x is None for x in ops):
        raise capabilities.REFUSAL("evolve_and_measure: T>0 takes sums of "
                                   "operators, not an MPO")
    from .edtk.edchain import EDOperator
    ops = [x if mode == "ED" and isinstance(x, EDOperator)
           else multioperator.obj2MO(x) for x in ops]
    A = None if start is None else ops.pop()
    H, h, *Os = ops
    # the doubled chain has no sector, so nothing refuses these there
    sectorpair.require_conserved(self, [h] + Os if A is None else [h],
                                 "evolve_and_measure: h= and operator="
                                 if A is None else "evolution_ABA: h=")
    if drive is not None:
        drive = timedependent._in_sector(self, drive, "evolve_and_measure: h=")
    if mode == "ED":
        from .edtk.timedependent import thermal_evolve_and_measure
        ed, full = _ed_spaces(self, T, A is not None and
                              sectorpair.changes_charge(self, (A, *Os)))
        out = thermal_evolve_and_measure(
            ed, h if drive is None else drive, Os if many else Os[0], T, nt,
            dt, A=A, full=full)
        return out + (dict(timedependent.EXACT_EVOLUTION),) if info else out
    X = Xt = doubled_operator(h)
    if drive is not None:
        def Xt(t):
            return doubled_operator(multioperator.obj2MO(symbolic(drive(t))))
    if not self.is_hermitian(H):
        return _nh_evolve_and_measure(self, X, Xt, Os, many, T, nt, dt, A,
                                      info)
    chain, wf = _own_settings(self, *purified_state(self, T))
    if A is not None:
        wf = doubled_operator(A)*wf
    chain.set_hamiltonian(X)
    Os = [doubled_operator(O) for O in Os]
    return timedependent.evolve_and_measure_dmrg(
        chain, operator=Os if many else Os[0], h=Xt, wf=wf, nt=nt, dt=dt,
        info=info)


def _nh_evolve_and_measure(self, X, Xt, Os, many, T, nt, dt, A, info):
    """evolve_and_measure from the thermal state of a non-Hermitian H, under
    Xt = h of the doubled chain, a function of the time for an h(t), whose
    value at one time is X"""
    from . import timedependent
    chain, W, overlap = nh_pair(self, T)
    if A is not None:
        W = doubled_operator(A)*W
    chain.set_hamiltonian(X)
    ops = [_on_pair(chain, O, "S-") for O in
           [doubled_operator(O) for O in Os] + [multioperator.obj2MO(1)]]
    ts, out, cert = timedependent.evolve_and_measure_dmrg(
        chain, operator=ops, h=Xt, wf=W, nt=nt, dt=dt, info=True)
    # the trace <L(t)|R(t)> is kept at its first value
    out = np.asarray(out)
    trace = 1.0 if A is None else out[0, -1]/overlap
    out = out[:, :-1]/out[:, -1:]*trace
    return (ts, out if many else out[:, 0]) + ((cert,) if info else ())


def evolution_DC(self, name, T, nt=None, dt=None, mode="DMRG", **kwargs):
    """(ts, C): C(t) = Tr[rho A e^{iHt} B e^{-iHt}], rho = e^{-H/T}/Z, the
    series that timedependent.evolution_DC gives in the ground state. On DMRG
    it is that series of the purified state under H - H^T
    (difference_chain). In a conserved sector rho is the canonical one, and A
    and B can leave the sector."""
    from . import groundstate, sectorpair, timedependent
    from .multioperatortk.staticoperator import symbolic
    T = float(T)
    if not T > 0.0:
        raise ValueError("evolution_DC: T must be >= 0, got T=%r" % T)
    grid = {k: x for k, x in (("nt", nt), ("dt", dt)) if x is not None}
    if mode == "ED":
        if kwargs:
            raise TypeError("evolution_DC: T>0 on ED does not take %s"
                            % ", ".join(sorted(kwargs)))
        groundstate.require_hamiltonian(self)
        from .edtk.timedependent import thermal_evolution_DC
        ed, full = _ed_spaces(self, T, sectorpair.changes_charge(self, name))
        return thermal_evolution_DC(ed, name, T, full=full, **grid)
    A, B = (symbolic(x) for x in name)
    if A is None or B is None:
        raise capabilities.REFUSAL("evolution_DC: T>0 on DMRG takes sums of "
                                   "operators, not an MPO")
    if not sectorpair.hermitian_beyond(self):
        if self.itensor_version == 2:
            raise capabilities.REFUSAL(
                "evolution_DC: a non-Hermitian Hamiltonian needs "
                "itensor_version=3, \"python\" or \"julia_live\", or "
                "mode=\"ED\"")
        if kwargs:
            raise TypeError("evolution_DC: unknown keyword(s) %s for a "
                            "non-Hermitian Hamiltonian at T>0"
                            % ", ".join(sorted(kwargs)))
        X = _difference(self, symbolic(self.hamiltonian), "evolution_DC")
        doubled, L, R = thermal_pair(self, T)
        chain, R = _own_settings(self, doubled, R)
        L = chain.import_mps(L)
        chain.set_hamiltonian(X)
        bra = doubled_operator(A).get_dagger()*L
        ts, out = timedependent.nh_series(chain, bra, X, doubled_operator(B)*R,
                                          grid.get("nt", 100),
                                          grid.get("dt", 0.01))
        return ts, out/L.dot(R)
    return timedependent.evolution_dmrg_DC(
        difference_chain(self, T),
        name=(doubled_operator(A), doubled_operator(B)), **grid, **kwargs)


def spectral_sum(self, parts, T, es, delta, mode, **kwargs):
    """([S_AB(s w)], [info]) on the frequencies es for the (A, B, s) of
    parts, s = 1 or -1: the thermal correlators that a spectral function is
    made of, and what each returned after its curve (info=True,
    return_poles=True), None for one that returned nothing. The
    lines are Lorentzians of width delta as in the sum over sectors of T=0:
    on DMRG by the KPM with the kernel of that shape"""
    from .sectorpair import hermitian_beyond
    def hermitian(): return hermitian_beyond(self, _thermal_hamiltonian(self))
    if self.get_mode(mode=mode) == "ED":
        kwargs.setdefault("submode", "ED")
    elif "submode" not in kwargs:
        if not hermitian(): # its KPM is a density in the complex plane
            from .nonhermitian.dynamics import KPM_KEYWORDS
            left = [k for k in KPM_KEYWORDS if kwargs.pop(k, None) is not None]
            if left:
                warnings.warn("the spectral function of a non-Hermitian "
                              "Hamiltonian is made of resolvents "
                              "(submode=\"CVM\"), without the keyword(s) %s of "
                              "the KPM" % ", ".join(left), RuntimeWarning,
                              stacklevel=4)
            kwargs["submode"] = "CVM"
        elif "kernel" not in kwargs:
            kwargs.update(kernel="hodc", hodc_order=1)
    es, out, infos = np.asarray(es, dtype=float), [], []
    if (kwargs.get("submode") == "KPM" and any(s < 0 for _, _, s in parts)
            and not hermitian()):
        # a density at the point w+i*delta of the complex plane, where the
        # part of s=-1 is needed at -(w+i*delta) and not at -w+i*delta
        raise capabilities.REFUSAL(
            "get_spectral_function: submode='KPM' of a non-Hermitian "
            "Hamiltonian is a density in the complex plane, and its "
            "two parts are not at one point of it; leave submode out")
    for A, B, s in parts:
        x, d = es, delta
        if s < 0:
            x = -es[::-1]
            if np.ndim(d): d = np.asarray(d)[::-1]
        _, y, *info = self.get_dynamical_correlator(
            name=(A, B), T=T, es=x, delta=d, mode=mode, **kwargs)
        y = np.asarray(y)
        out.append(y if s > 0 else y[::-1])
        infos.append(info[0] if info else None)
    return out, infos


def _with_info(es, y, labels, infos):
    """(es, y), and the dict of the infos of the parts when they have one"""
    if all(x is None for x in infos): return np.array(es), y
    return np.array(es), y, dict(zip(labels, infos))


def spectral_function(self, i=0, j=None, spin=None, nex=None, delta=2e-2,
                      es=np.linspace(-4.0, 4.0, 800), *, T=0., mode="DMRG",
                      **kwargs):
    """(es, A_ij(w)) at temperature T, the thermal averages of c_i with
    c_j^dag at w and of c_j^dag with c_i at -w. The frequencies are those of
    H, whose chemical potential is at w=0. The order of the arguments is
    that of sectordc.spectral_function; nex is for submode="EX". With
    info=True the third output is {"particle": info, "hole": info}, the hole
    part on the frequencies -es[::-1]."""
    from .sectordc import _fermion_operators
    if nex is not None and kwargs.get("submode") == "EX":
        kwargs["nex"] = nex
    if kwargs.pop("shift", None) is not None:
        raise ValueError("get_spectral_function: without a sum over sectors "
                         "the frequencies are those of H, with its chemical "
                         "potential at w=0; leave shift out")
    j = i if j is None else j
    C, Cdag = _fermion_operators(self, spin)
    (a, b), infos = spectral_sum(
        self, [(C[i], Cdag[j], 1), (Cdag[j], C[i], -1)], T, es, delta, mode,
        **kwargs)
    return _with_info(es, a + b, ("particle", "hole"), infos)


def spin_spectral_function(self, i=0, j=None, nex=None, delta=2e-2,
                           es=np.linspace(-0.5, 6.0, 800), *, T=0.,
                           mode="DMRG", **kwargs):
    """(es, S_ij(w)) at temperature T, S = S^xx + S^yy + S^zz, as
    sectordc.spin_spectral_function at T=0, with the same order of the
    arguments"""
    from . import operatornames
    if nex is not None and kwargs.get("submode") == "EX":
        kwargs["nex"] = nex
    j = i if j is None else j
    Sp, Sm, Sz = (operatornames.name2MO(k, self) for k in ("Sp", "Sm", "Sz"))
    (zz, pm, mp), infos = spectral_sum(
        self, [(Sz[i], Sz[j], 1), (Sm[i], Sp[j], 1), (Sp[i], Sm[j], 1)], T,
        es, delta, mode, **kwargs)
    return _with_info(es, zz + 0.5*(pm + mp), ("zz", "pm", "mp"), infos)


def thermal_moments(self, name, T, **kwargs):
    """get_dynamical_correlator_moments at T>0 on DMRG, the moments of
    thermal_correlator(submode="KPM")"""
    from .operatornames import require_symbolic
    if not self.is_hermitian(_thermal_hamiltonian(self)):
        raise capabilities.REFUSAL(
            "get_dynamical_correlator_moments needs a Hermitian Hamiltonian: "
            "the moments of the non-Hermitian KPM are different at every "
            "frequency")
    from . import sectorpair
    if not sectorpair.changes_charge(self, tuple(name)) and \
            not sectorpair.hermitian_beyond(self, _thermal_hamiltonian(self)):
        self = _hermitian_part(self)
    chain = difference_chain(self, T, "get_dynamical_correlator_moments")
    out = chain.get_dynamical_correlator_moments(
        name=tuple(doubled_operator(require_symbolic(x, "T>0 on DMRG"))
                   for x in name), **kwargs)
    self.kpm_window_certificate = chain.kpm_window_certificate
    return out


def _hermitian_part(self):
    """A copy of a chain in a sector with (H + H^dagger)/2, which is H in a
    sector where H is Hermitian. The doubled chain has no sector, and there
    a loss that needs two particles makes the H of one particle non-Hermitian"""
    from .multioperatortk.staticoperator import symbolic
    h = symbolic(self.hamiltonian)
    out = self.clone()
    out.set_hamiltonian(0.5*(h + h.get_dagger()))
    return out


def thermal_correlator(self, name, T, submode="KPM", **kwargs):
    """The dynamical correlator at temperature T on DMRG,

        S(w) = 1/Z sum_nm e^{-E_n/T} <n|A|m><m|B|n> delta(w - (E_m - E_n)),

    that of the purified state |Psi> under L = H - H^T, with H^T on the
    ancillas: L|Psi> = 0, and L is E_m - E_n on |m>|n*>. In a conserved
    sector n runs over the sector, and A and B can leave it. For a
    non-Hermitian H the bras are the left states (nh_correlator)."""
    from .operatornames import require_symbolic
    if submode not in SUBMODES:
        raise NotImplementedError(
            "get_dynamical_correlator: T>0 on DMRG takes submode %s, got %r"
            % (", ".join(map(repr, SUBMODES)), submode))
    if name is None:
        raise ValueError("get_dynamical_correlator: name (the two-operator "
                         "tuple) must be given")
    A, B = (require_symbolic(x, "T>0 on DMRG") for x in name)
    if not self.is_hermitian(_thermal_hamiltonian(self)):
        return nh_correlator(self, A, B, T, submode, **kwargs)
    from . import sectorpair
    if not sectorpair.hermitian_beyond(self, _thermal_hamiltonian(self)):
        if not sectorpair.changes_charge(self, (A, B)):
            out = _hermitian_part(self)
            curve = thermal_correlator(out, (A, B), T, submode, **kwargs)
            self.kpm_window_certificate = out.kpm_window_certificate
            return curve
        # the resolvents take the difference chain with a non-Hermitian H
        if submode == "KPM":
            return nh_correlator(self, A, B, T, submode, **kwargs)
    if submode == "EX": # the lowest states of the chain itself
        from . import dcex
        if sectorpair.changes_charge(self, (A, B)):
            return sectorpair.lowest_states(self, "DMRG", (A, B), T=T,
                                            **kwargs)
        return dcex.thermal_correlator(self, (A, B), T, **kwargs)
    if submode == "CVMimag":
        # 0.9 to 1.2 of the peak off at T of a third of the couplings on 4
        # sites, where the lines of all pairs of levels are on both sides
        warnings.warn("submode='CVMimag': at T>0 the analytic continuation "
                      "does not resolve the lines of a thermal state; "
                      "submode='CVM_explicit', the resolvent at each "
                      "frequency, is used instead", RuntimeWarning,
                      stacklevel=4)
        submode = "CVM_explicit"
    chain = difference_chain(self, T)
    chain._lines_below = True
    out = chain.get_dynamical_correlator(
        name=(doubled_operator(A), doubled_operator(B)), submode=submode,
        **kwargs)
    self.kpm_window_certificate = chain.kpm_window_certificate
    return out
