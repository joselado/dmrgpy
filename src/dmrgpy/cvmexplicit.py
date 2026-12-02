"""submode="CVM_explicit" on itensor_version="python" and 3: the direct
solve of the resolvent,

    (z - H) y = B|GS>,   z = E0 + omega +- i*delta,

by two-site sweeps on a complex MPS y at bond dimension chain.cvm_maxm,
and C_AB(omega) = i(G^R - G^A)/(2 pi), G = <GS|A y>, the house convention
of dynamics.py. The sweeps are pyitensor/resolvent.py on "python" and its
port Chain::resolvent_correlator on v3, behind one session method,
resolvent_correlator.

What sets it apart from applyinverse, which this submode used before:

- B|GS> and A^dagger|GS> are applied exactly, and the ground state is the
  chain's own, at its own maxm: cvm_maxm is the bond dimension of y only.
- For a Hermitian H and an adjoint pair (A = B^dagger, proven by
  canonical.is_dagger_pair) G^A is the conjugate of G^R, so one solve per
  frequency gives C = -Im G^R/pi. Any other case takes the two solves.
- The sweeps stop on the change of the returned quantity, not on the
  residual of the vector, which is not a measure of the weight (0.36 of
  |b| at 12 sites and cvm_maxm=32, where the weight is right to 0.9%).
- Every frequency carries a certificate: 100 times the sum of the
  discarded weights of the last sweep estimates the relative error from
  cvm_maxm, and the change between the last two sweeps measures the
  sweeps. Above the tolerance chain.cvm_weight_tol a RuntimeWarning names
  cvm_maxm, above a tenth of it one names inverse_nsweeps. The weights
  are returned either way.

A conserved sector, an operator given as toMPO() output, and the other
backends keep the route through applyinverse, with a warning on
"python" and v3 naming the switch.
"""

import warnings

import numpy as np

from .pyitensor.resolvent import DISCARDED_FACTOR, SWEEP_FRACTION

INFO_KEYS = ("weight", "discarded", "estimated_error", "change", "sweeps",
             "solves", "solves_at_cap", "matvecs", "seconds", "converged")


def applies(self, A, B):
    """Whether this chain and pair take the direct sweeps; the reason when
    they do not, or None. The ED object (edtk/edchain.py) reaches the same
    function for a non-Hermitian H and keeps its own route."""
    if getattr(self, "itensor_version", None) not in ("python", 3) or \
            getattr(self, "_session", None) is None:
        return False, None
    if getattr(self, "conserved_sector", None):
        return False, ("a conserved sector is set (%s), and the sweeps work "
                       "on dense sites only" % (self.conserved_sector,))
    from .multioperator import MultiOperator
    if type(A) is not MultiOperator or type(B) is not MultiOperator:
        return False, ("the operators are not symbolic MultiOperators (the "
                       "sweeps apply them exactly from their terms)")
    return True, None


def dynamical_correlator(self, A, B, es, delta, info=False):
    """The direct solve, see the module docstring. Returns (es, C) with C
    complex, or (es, C, rep) for info=True, rep a dict of lists with one
    entry per frequency (INFO_KEYS) plus "omega", "solves_per_frequency",
    "tol", "cvm_maxm" and "backend"."""
    from .multioperatortk import canonical
    es = np.asarray(es)
    wf = self.get_gs()  # the chain's state, solved or set by the caller
    e0 = self.gs_energy()
    hermitian = bool(self.is_hermitian(self.hamiltonian))
    adjoint = bool(canonical.is_dagger_pair(A, B))
    one = hermitian and adjoint
    terms_a = None if adjoint else A.get_dagger().to_terms()
    tol = float(self.cvm_weight_tol)
    if not (tol > 0.0):
        raise ValueError("cvm_weight_tol must be positive, got %r" % (tol,))
    from .cvm import correction_vector_maxm
    maxm = correction_vector_maxm(self)
    nsweeps = int(self.inverse_nsweeps)
    zs = [e0 + e + 1j * delta for e in es]
    if not one:
        zs = zs + [e0 + e - 1j * delta for e in es]
    recs = self._session.resolvent_correlator(
        self.hamiltonian.to_terms(), B.to_terms(), terms_a, wf.cpp_handle,
        [complex(z) for z in zs], maxm, nsweeps, tol, hermitian,
        "imag" if one else "complex")
    recs = [dict(r) for r in recs]
    nw = len(es)
    out = []
    rep = {k: [] for k in INFO_KEYS}
    for k in range(nw):
        solves = [recs[k]] if one else [recs[k], recs[nw + k]]
        if one:
            g = recs[k]["G"]
            out.append(complex(-g.imag / np.pi))
            weights = [-x.imag / np.pi for x in recs[k]["G_sweeps"]]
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
        rep["solves"].append(sum(sum(r["solves"]) for r in solves))
        rep["solves_at_cap"].append(sum(sum(r["at_cap"]) for r in solves))
        rep["matvecs"].append(sum(sum(r["matvecs"]) for r in solves))
        rep["seconds"].append(sum(sum(r["seconds"]) for r in solves))
        swept = all(r["sweeps"] > 0 for r in solves)
        rep["converged"].append(bool(
            (not swept) or (est <= tol and change is not None and
                            change <= SWEEP_FRACTION * tol)))
    _warn(self, es, rep, tol, maxm, nsweeps)
    out = np.array(out, dtype=complex)
    if info:
        rep["omega"] = list(es)
        rep["solves_per_frequency"] = 1 if one else 2
        rep["tol"] = tol
        rep["cvm_maxm"] = maxm
        rep["backend"] = self.itensor_version
        return es, out, rep
    return es, out


def _warn(self, es, rep, tol, maxm, nsweeps):
    """One warning per cause and per call, for the frequencies where the
    certificate is above the tolerance."""
    est = rep["estimated_error"]
    bad = [k for k, e in enumerate(est) if e > tol]
    if bad:
        worst = max(bad, key=lambda k: est[k])
        warnings.warn(
            "CVM_explicit: the estimated relative error of the weight from "
            "the bond dimension of the correction vector (100 times the "
            "discarded weight of the last sweep) is above "
            "cvm_weight_tol=%g at %d of %d frequencies, up to %.2g at "
            "omega=%.4g; raise chain.cvm_maxm (now %d). The weights are "
            "returned uncertified." % (tol, len(bad), len(est), est[worst],
                                       es[worst], maxm),
            RuntimeWarning, stacklevel=4)
    ch = rep["change"]
    lim = SWEEP_FRACTION * tol
    slow = [k for k, c in enumerate(ch)
            if rep["sweeps"][k] > 0 and (c is None or c > lim)]
    if slow:
        worst = max(slow, key=lambda k: np.inf if ch[k] is None else ch[k])
        warnings.warn(
            "CVM_explicit: the weight still changed by %s between the last "
            "two sweeps at %d of %d frequencies (omega=%.4g), above %g, a "
            "tenth of cvm_weight_tol; raise chain.inverse_nsweeps (now %d)."
            % ("n/a" if ch[worst] is None else "%.2g" % ch[worst], len(slow),
               len(ch), es[worst], lim, nsweeps),
            RuntimeWarning, stacklevel=4)
