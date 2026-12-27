"""submode="CVM_explicit", and submode="CVM" at its default
chain.cvm_solver="direct": the direct solve of the resolvent,

    (z - H) y = B|GS>,   z = E0 + omega +- i*delta,

by two-site sweeps on a complex MPS y at bond dimension chain.cvm_maxm,
and C_AB(omega) = i(G^R - G^A)/(2 pi), G = <GS|A y>, the house convention
of dynamics.py. The sweeps are pyitensor/resolvent.py on "python", and its
ports Chain::resolvent_correlator on v3 and mpsjulialive/resolvent.jl on
"julia_live", behind one session method, resolvent_correlator.

What sets it apart from applyinverse, which this submode used before:

- B|GS> and A^dagger|GS> are applied exactly, and the ground state is the
  chain's own, at its own maxm: cvm_maxm is the bond dimension of y only.
- For a Hermitian H and an adjoint pair (A = B^dagger, proven by
  canonical.is_dagger_pair) G^A is the conjugate of G^R, so one solve per
  frequency gives C = -Im G^R/pi. For a Hermitian H that is real in the
  site basis, operators A and B that are each real or imaginary there,
  and a state real up to a phase (conjugation_symmetry), G^A = s conj(G^R)
  with s = +-1, so one solve gives C = i(G^R - s conj(G^R))/(2 pi), with
  the stop on the complex G as for two solves; this is every S^zz_ij or
  G_ij of a real model. Any other case takes the two solves.
- The sweeps stop on the change of the returned quantity, not on the
  residual of the vector, which is not a measure of the weight (0.36 of
  |b| at 12 sites and cvm_maxm=32, where the weight is right to 0.9%).
- Every frequency carries a certificate: 100 times the sum of the
  discarded weights of the last sweep estimates the relative error from
  cvm_maxm, and the change between the last two sweeps measures the
  sweeps. Above the tolerance chain.cvm_weight_tol a RuntimeWarning names
  cvm_maxm, above a tenth of it one names inverse_nsweeps. The weights
  are returned either way.
- delta must be positive, inverse_nsweeps and cvm_maxm (when set) are
  integers >= 1; anything else raises ValueError before any solve, on
  every backend.

A conserved sector with a non-Hermitian H ("julia_live" sweeps inside it, and
a Hermitian H is solved on a copy without the sector), an operator given as
toMPO() output, and v2 keep the route through applyinverse (the conjugate
gradient for submode="CVM"), with a warning naming the switch.
"""

import warnings

import numpy as np
from .mpsalgebra import handle_of, session_of, terms_of
from .multioperatortk.staticoperator import symbolic

from .pyitensor.resolvent import (DISCARDED_FACTOR, SWEEP_FRACTION,
                                  WIDEN_AFTER)

INFO_KEYS = ("weight", "discarded", "estimated_error", "change", "sweeps",
             "solves", "solves_at_cap", "matvecs", "seconds", "converged")


def weight_tolerance(self):
    """chain.cvm_weight_tol, checked: a positive number. It is the
    threshold of the truncation certificate of CVM_explicit and of the
    inputs of CVMimag (truncated)."""
    try:
        tol = float(self.cvm_weight_tol)
    except (TypeError, ValueError):
        tol = None
    if tol is None or not (tol > 0.0):
        raise ValueError("cvm_weight_tol must be positive, got %r"
                         % (self.cvm_weight_tol,))
    return tol


def truncated(est, tol):
    """The positions whose truncation certificate, DISCARDED_FACTOR times
    the discarded weight of the last sweep, is above tol: the one rule of
    CVM_explicit and of the inputs of CVMimag. An entry None (no sweeps,
    the route through applyinverse) has no certificate and is skipped."""
    return [k for k, e in enumerate(est) if e is not None and e > tol]


def _charged(self, A, B):
    """Whether A and B each change the charges of the sector by one amount:
    the block sparse sweeps of julia_live then stay in one sector"""
    from .multioperatortk.charge import multioperator_charge
    names = tuple(sorted(self.conserved_sector))
    return all(multioperator_charge(self, X, names) is not None
               for X in (A, B))


def applies(self, A, B):
    """Whether this chain and pair take the direct sweeps; the reason when
    they do not, or None. The ED object (edtk/edchain.py) reaches the same
    function for a non-Hermitian H and keeps its own route."""
    if getattr(self, "itensor_version", None) == "julia_live":
        if self.ns < 2: return False, None
    elif getattr(self, "itensor_version", None) not in ("python", 3) or \
            getattr(self, "_session", None) is None:
        return False, None
    if getattr(self, "mode", "DMRG") == "ED":  # an ED state has no MPS
        return False, None
    if getattr(self, "conserved_sector", None) and not (
            self.itensor_version == "julia_live" and _charged(self, A, B)):
        return False, ("a conserved sector is set (%s), and the sweeps work "
                       "on dense sites only" % (self.conserved_sector,))
    from .multioperator import MultiOperator
    if type(A) is not MultiOperator or type(B) is not MultiOperator:
        return False, ("the operators are not symbolic MultiOperators (the "
                       "sweeps apply them exactly from their terms)")
    return True, None


def _low_rank_start(self, terms_h, terms_b, wf, maxdim):
    """Whether B|wf> is a state of few Schmidt states with a bond below
    full, and a term of H skips a site: an electron added to an empty
    interleaved chain, a magnon of a polarized ladder"""
    from .timedependent import (terms_skip_a_site, bonds_below_full,
                                START_OPEN_STATES)
    if not isinstance(terms_h, list): # julia_live
        terms_h = terms_h.to_terms()
    if not terms_skip_a_site(terms_h):
        return False
    s = session_of(self)
    if self.itensor_version == "python":
        from .pyitensor import backend
        if backend.pad_bonds(): # the width does not show the rank
            return True
    arrays = s.mps_site_arrays(s.apply_operator(terms_b, wf))
    links = [int(np.shape(a)[2]) for a in arrays[:-1]]
    cap = min(START_OPEN_STATES, int(maxdim))
    return (max(links, default=1) < cap and
            bonds_below_full([int(np.shape(a)[1]) for a in arrays], links,
                             cap))


def _settled(rec, tol, monitor, scale):
    """The record of a solve that ran all its sweeps, cut at the first sweep
    from the second expansion on whose value stands still by the stop of
    the sweeps (SWEEP_FRACTION*tol). A value below 1e-10 of scale is a wave
    that has not arrived yet, unless it stays there to the end. The later
    sweeps are not read, since a solution of small rank can leave again."""
    g = [complex(x) for x in rec["G_sweeps"]]
    q = [x.imag if monitor == "imag" else x for x in g]
    if not g:
        return rec
    last, change = len(g) - 1, rec["change"]
    for k in range(WIDEN_AFTER + 1, len(g)):
        if abs(q[k]) <= 1e-10*scale:
            continue
        c = abs(q[k] - q[k-1])/abs(q[k])
        if c <= SWEEP_FRACTION*tol:
            last, change = k, c
            break
    rec = dict(rec, G=g[last], change=change, sweeps=last + 1)
    for key in ("G_sweeps", "discarded"): # the cost stays that of all sweeps
        rec[key] = list(rec[key])[:last + 1]
    return rec


def resolvent_records(self, terms_h, terms_b, terms_a, wf, zs, maxdim,
                      nsweeps, tol, hermitian, monitor):
    """The session's resolvent_correlator, as a list of dicts, with enough
    sweeps for a start of few Schmidt states. Such a solve converges first
    on the sites that its expansions have reached, with a clean
    certificate: an electron added to an empty interleaved chain of 7
    orbitals saw about four of them, and its spectrum was 0.8 of the peak
    off (2026-12-25 audit). The sweeps expand the bonds from the fourth on,
    and each expansion reaches two applications of H at least, so they run
    here until every site is reached (tol=-1 turns off their stop), and
    _settled reads the values. An inverse_nsweeps that ends before the
    first of these expansions stays the cap, as the caller set it."""
    zs = [complex(z) for z in zs]
    low = nsweeps > WIDEN_AFTER and \
        _low_rank_start(self, terms_h, terms_b, wf, maxdim)
    n = max(nsweeps, WIDEN_AFTER + self.ns//2 + 2) if low else nsweeps
    recs = [dict(r) for r in session_of(self).resolvent_correlator(
        terms_h, terms_b, terms_a, wf, zs, maxdim, n, -1.0 if low else tol,
        hermitian, monitor)]
    if not low:
        return recs
    return [_settled(r, tol, monitor, r["bnorm"]*r["anorm"]/abs(z.imag))
            for r, z in zip(recs, zs)]


def dynamical_correlator(self, A, B, es, delta, info=False,
                         submode="CVM_explicit", wf=None, e0=None):
    """The direct solve, see the module docstring; submode is the name the
    warnings give. It is measured in the state of the chain, or in wf from
    the energy e0. Returns (es, C) with C
    complex, or (es, C, rep) for info=True, rep a dict of lists with one
    entry per frequency (INFO_KEYS) plus "omega", "solves_per_frequency",
    "symmetry" ("adjoint", "conjugation" or None), "tol", "cvm_maxm" and
    "backend"."""
    from .multioperatortk import canonical
    from .cvm import correction_vector_maxm, check_delta, inverse_nsweeps
    check_delta(delta)
    tol = weight_tolerance(self)
    maxm = correction_vector_maxm(self)
    nsweeps = inverse_nsweeps(self)
    es = np.asarray(es)
    if wf is None:
        wf = self.get_gs()  # the chain's state, solved or set by the caller
        e0 = self.gs_energy()
    hermitian = bool(self.is_hermitian(self.hamiltonian))
    adjoint = bool(canonical.is_dagger_pair(A, B))
    one = hermitian and adjoint
    # A pair that is not adjoint still takes one solve when complex
    # conjugation maps the problem onto itself: G(z*) = s conj(G(z)).
    sign = None
    if hermitian and not adjoint:
        sign = conjugation_symmetry(self, A, B, wf, tol)
    mirror = sign is not None
    terms_a = None if adjoint else terms_of(self, A.get_dagger())
    zs = [e0 + e + 1j * delta for e in es]
    if not (one or mirror):
        zs = zs + [e0 + e - 1j * delta for e in es]
    # the stop of a mirrored solve stays on the complex G: Im G alone has
    # zeros for such a pair, and stopping on it moved the weight
    recs = resolvent_records(self,
        terms_of(self, symbolic(self.hamiltonian)), terms_of(self, B),
        terms_a, handle_of(wf), zs, maxm, nsweeps, tol, hermitian,
        "imag" if one else "complex")
    # a cold start takes a global subspace expansion when a term of H
    # skips a site (2026-12-18b audit); v3 counts one its certificate
    # refused, "python" warns itself
    from .pyitensor.gse import warn_session_rejections
    warn_session_rejections(session_of(self), submode)
    nw = len(es)
    out = []
    rep = {k: [] for k in INFO_KEYS}
    for k in range(nw):
        solves = [recs[k]] if (one or mirror) else [recs[k], recs[nw + k]]
        if one:
            g = recs[k]["G"]
            out.append(complex(-g.imag / np.pi))
            weights = [-x.imag / np.pi for x in recs[k]["G_sweeps"]]
        elif mirror:  # G^A = G(z - i delta) = s conj(G(z + i delta))
            g = recs[k]["G"]
            out.append(complex(0.5j * (g - sign * np.conj(g)) / np.pi))
            weights = [complex(0.5j * (x - sign * np.conj(x)) / np.pi)
                       for x in recs[k]["G_sweeps"]]
        else:
            gp, gm = recs[k]["G"], recs[nw + k]["G"]
            out.append(complex(0.5j * (gp - gm) / np.pi))
            sp, sm = recs[k]["G_sweeps"], recs[nw + k]["G_sweeps"]
            m = max(len(sp), len(sm))
            pad = lambda s: list(s) + [s[-1]] * (m - len(s)) if s else [0j] * m
            weights = [complex(0.5j * (p - q) / np.pi)
                       for p, q in zip(pad(sp), pad(sm))]
        disc = max([r["discarded"][-1] if r["discarded"] else 0.0
                    for r in solves])
        changes = [r["change"] for r in solves if r["sweeps"] > 0]
        change = (None if any(c is None for c in changes) else
                  max(changes + [0.0]))
        est = DISCARDED_FACTOR * disc
        rep["weight"].append(weights)
        rep["discarded"].append(disc)
        rep["estimated_error"].append(est)
        rep["change"].append(change)
        rep["sweeps"].append(max(r["sweeps"] for r in solves))
        # the cost counts every solve that ran, a warm one that was
        # redone cold included (its "redo_*" fields)
        def cost(key):
            return sum(sum(r[key]) + r.get("redo_" + key, 0) for r in solves)
        rep["solves"].append(cost("solves"))
        rep["solves_at_cap"].append(cost("at_cap"))
        rep["matvecs"].append(cost("matvecs"))
        rep["seconds"].append(cost("seconds"))
        # a solve with no sweep is exact only for a right-hand side or a
        # bra of zero norm, (z - H)^-1 0 = 0
        exact = all(r["sweeps"] > 0 or r["bnorm"] == 0.0 or
                    r["anorm"] == 0.0 for r in solves)
        swept = all(r["sweeps"] > 0 for r in solves)
        rep["converged"].append(bool(exact and (
            (not swept) or (est <= tol and change is not None and
                            change <= SWEEP_FRACTION * tol))))
    _warn(submode, es, rep, tol, maxm, nsweeps)
    out = np.array(out, dtype=complex)
    if info:
        rep["omega"] = list(es)
        rep["solves_per_frequency"] = 1 if (one or mirror) else 2
        rep["symmetry"] = ("adjoint" if one else
                           "conjugation" if mirror else None)
        rep["tol"] = tol
        rep["cvm_maxm"] = maxm
        rep["backend"] = self.itensor_version
        return es, out, rep
    return es, out


def conjugation_symmetry(self, A, B, wf, tol):
    """The sign s of G(z*) = s conj(G(z)), or None when it is not proven.

    With K the complex conjugation in the site basis, K H K = H, K A K =
    sA A, K B K = sB B and a state real up to a phase give
    G(z*) = sA sB conj(G(z)) for G(z) = <GS|A (z - H)^-1 B|GS>. The three
    operator facts come from the canonical form
    (canonical.conjugation_sign: real coefficients and names with known
    real or imaginary matrices). The state is accepted when its site
    arrays are real, or when its imaginary part eps, measured by
    1 - |<K gs|gs>|/<gs|gs> = 2 eps^2, has 2 eps at most a tenth of the
    weight tolerance: the weight moves by about eps. The overlap resolves
    eps only down to about 1e-8, so a tighter tolerance keeps two solves
    unless the arrays are real."""
    from .multioperatortk import canonical
    if canonical.conjugation_sign(symbolic(self.hamiltonian)) != 1:
        return None
    sa, sb = canonical.conjugation_sign(A), canonical.conjugation_sign(B)
    if sa is None or sb is None:
        return None
    try:
        arrays = session_of(self).mps_site_arrays(handle_of(wf))
    except Exception:
        arrays = None
    if arrays is not None and all(
            not np.iscomplexobj(M) or not np.any(np.asarray(M).imag)
            for M in arrays):
        return sa * sb
    norm = abs(wf.dot(wf))
    if not norm > 0.0:
        return None
    defect = max(0.0, 1.0 - abs(wf.get_conjugate().dot(wf)) / norm)
    if np.sqrt(2.0 * defect) <= SWEEP_FRACTION * tol:
        return sa * sb
    return None


def _warn(submode, es, rep, tol, maxm, nsweeps):
    """One warning per cause and per call, for the frequencies where the
    certificate is above the tolerance."""
    est = rep["estimated_error"]
    bad = truncated(est, tol)
    if bad:
        worst = max(bad, key=lambda k: est[k])
        warnings.warn(
            "%s: the estimated relative error of the weight from "
            "the bond dimension of the correction vector (100 times the "
            "discarded weight of the last sweep) is above "
            "cvm_weight_tol=%g at %d of %d frequencies, up to %.2g at "
            "omega=%.4g; raise chain.cvm_maxm (now %d). The weights are "
            "returned uncertified." % (submode, tol, len(bad), len(est),
                                       est[worst], es[worst], maxm),
            RuntimeWarning, stacklevel=4)
    ch = rep["change"]
    lim = SWEEP_FRACTION * tol
    slow = [k for k, c in enumerate(ch)
            if rep["sweeps"][k] > 0 and (c is None or c > lim)]
    if slow:
        worst = max(slow, key=lambda k: np.inf if ch[k] is None else ch[k])
        warnings.warn(
            "%s: the weight still changed by %s between the last "
            "two sweeps at %d of %d frequencies (omega=%.4g), above %g, a "
            "tenth of cvm_weight_tol; raise chain.inverse_nsweeps (now %d)."
            % (submode, "n/a" if ch[worst] is None else "%.2g" % ch[worst],
               len(slow), len(ch), es[worst], lim, nsweeps),
            RuntimeWarning, stacklevel=4)
