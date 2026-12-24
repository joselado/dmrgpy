"""Slowest eigenvalues of a generator from a Krylov space of time-evolved
states (the eigensolver of arXiv:2509.07709, CLIK-MPS).

The generator G defaults to -H, so the eigenvalues come back as -E, lowest
energy first; for a non-Hermitian H they are complex. The algorithm, its
parameters and the floor of its residuals are in pyitensor/clik.py; on itensor_version=3 the same
algorithm runs through cliksession.py, and on "julia_live" through
cliksession.py's driver with mpsjulialive/clik.py's operations.
"""

import numpy as np

from .multioperator import MultiOperator, obj2MO
from .multioperatortk.canonical import is_diagonal
from .multioperatortk.staticoperator import symbolic


# The first guess of the step between snapshots, in units of
# 1/generator_unit(G); get_krylov_spectrum checks it on the levels found
DT = 0.5


class StepWarning(RuntimeWarning):
    """The time step of a Krylov spectrum does not suit the levels it
    found, so the levels after the first can be wrong."""


def operator_terms(O):
    """The terms of an operator in canonical form, its constant left out;
    empty for a number, for None and for an operator set as an MPO, which
    carries no terms."""
    if type(O) not in (MultiOperator, list, tuple):
        return []
    return [t for t in obj2MO(O).simplify().op
            if any(f[0] != "Id" for f in t[1:]) and t[0] != 0]


def moves(term):
    """True for a term that moves one product state to another, a hopping,
    a flip or a transverse field: one factor is not diagonal on its site."""
    return any(not is_diagonal(f[0]) for f in term[1:])


def coefficients(O, moving=False):
    """The magnitudes of the coefficients of the terms of an operator
    (operator_terms). moving=True keeps the terms that move one product
    state to another (moves), and all the terms when every one is
    diagonal."""
    terms = operator_terms(O)
    if moving:
        terms = [t for t in terms if moves(t)] or terms
    return [abs(complex(t[0])) for t in terms]


def generator_unit(G):
    """The scale of G the default step is measured in: twice the median
    coefficient of the terms that move the state, but
    at most the largest one and at least a quarter of it. A strong diagonal
    term, as the U of a Hubbard chain, does not count: the low levels are a
    hopping or an exchange apart, and a step of 1/U makes the snapshots
    nearly parallel, which lost the levels at U = 8 t (up to 0.4 t off)."""
    c = coefficients(G, moving=True)
    if not c:
        return 1.0
    top = max(c)
    return float(max(0.25*top, min(top, 2.0*np.median(c))))


# What the step must satisfy, and how the finished run is read.
#
# The snapshots are exp(G dt m)|start>, normalized, m = 0..nk-1. A level k
# has in snapshot m the weight exp(-2 m dt w_k) of its start, w_k =
# Re(lam_0 - lam_k) its decay against the slowest level, and a direction
# of the Krylov space is dropped below gram_tol of the largest. So the
# snapshots hold level k for hold/(dt w_k) steps, hold = ln(1/gram_tol)/2,
# 13.8 at the default. Two conditions follow, for a Hermitian and for a
# non-Hermitian generator alike:
#
#   - not too long: the levels wanted are held by most of the snapshots.
#     At dt w = 4 to 9 (6 spins in a field of 10 and 20 along z at the
#     first guess) the excited levels are in one or two snapshots, and
#     they came out 0.1 to 0.8 of the exchange off with res below 1e-5.
#   - not too short: the whole run, (nk-1) dt, damps or turns the levels
#     wanted against the slowest, or the snapshots are nearly parallel. On
#     3 Hubbard sites at U = 8 with a step of 0.5/U, where the spin levels
#     are an exchange of 0.5 apart and (nk-1) dt is 1.2, the levels were
#     0.1 to 0.4 off.
#
# Both are read off the last of the first LEVELS distinct eigenvalues
# found. The step that suits it puts it at the floor in the last
# snapshot, dt w (nk-1) = hold, which is 0.73/w at the defaults; the
# chain at B = 2 below is right at dt w = 0.37.
#
# A shorter step must not lose the levels the first run had right. With a
# few levels close to the slowest one and the next far above, as the spin
# and the charge levels of a Hubbard chain, the step that suits the far
# level is the short step of the second condition for the near ones. So
# the repetition covers at least KEEP over the first distance, and where
# no shorter step does, the first run is returned with the warning.
#
# A third condition is not a matter of the step. A band of levels a
# distance w above the slowest one and d apart from each other is held
# for a time hold/w at any step. An estimate, not a measurement: the
# direction of the Krylov space that tells the first two of them apart
# has about the weight (d/w)^2/(2 pi) of the largest, and the next one,
# which four or more levels need with two starts, (d/w)^4/(4 pi); the
# error of a matrix element is divided by that weight. So three levels or
# fewer, a multiplet split by a weak field, are not judged. The measure
# is `resolution` = hold d/w for a band of BAND_LEVELS or more: 0.6 and
# 0.3 for the magnons of 6 spins in a field of 10 and 20, which are 0.02
# to 0.2 off at the best step. RESOLVE = 1 is d/w = 0.07, a weight of
# 2e-6; no chain was measured between 0.6 and 1.
LEVELS = 4      # the distinct levels at the slow end the step is matched to
DISTINCT = 1e-3 # two eigenvalues are one level within this share of the
# spread of the lowest ones: two starts find a degenerate level twice
LONG = 2.0      # too long: the last level is held by fewer than 1/LONG of
# the steps
SHORT = 1.0     # too short: the whole run damps or turns it by less
KEEP = 3.0      # a repetition at a shorter step still covers this much of
# the first distance, (nk-1) dt |lam_0 - lam_1|; chosen, not measured
STEP_GROW = 8.0 # the most the repetition lengthens the step
BAND = 0.5      # the band of the first level above the slowest: the levels
# up to (1 + BAND) times its distance to it
BAND_LEVELS = 4 # the levels a band needs to be judged
RESOLVE = 1.0   # the resolution below which the band is out of reach


def slow_levels(lam, n=LEVELS):
    """The first n distinct values of lam, which is sorted by decreasing
    real part (DISTINCT)."""
    lam = np.asarray(lam, dtype=complex)
    if len(lam) == 0:
        return lam
    tol = DISTINCT*abs(lam[0] - lam[min(len(lam), 2*n) - 1])
    out = [lam[0]]
    for x in lam[1:]:
        if len(out) == n:
            break
        if min(abs(x - y) for y in out) > tol:
            out.append(x)
    return np.array(out)


def step_certificate(lam, dt, nk, gram_tol=1e-12):
    """What the eigenvalues lam of a finished run say about its step, as a
    dict (see the comment above LEVELS):

    - verdict: "ok", "long" or "short"
    - suggested: the step that suits the levels found; None when "ok", and
      when "long" but a shorter step would lose the first level above the
      slowest (KEEP)
    - damping: dt Re(lam_0 - lam_K), K the last of the first LEVELS
      distinct levels, and turn: dt |lam_0 - lam_K|
    - band: the distinct levels found in the band of the first level above
      the slowest (BAND), gap: the distance of that level to the slowest,
      spacing: the smallest distance between the first BAND_LEVELS of
      them, and resolution: hold spacing/gap; the last two are None for a
      smaller band

    Nothing is judged with fewer than two distinct levels or three
    snapshots."""
    found = slow_levels(lam, 2*LEVELS)
    lev = found[:LEVELS]
    out = dict(dt=float(dt), verdict="ok", suggested=None, damping=None,
               turn=None, band=0, gap=None, spacing=None, resolution=None,
               levels=lev)
    if len(lev) < 2 or nk < 3:
        return out
    hold = 0.5*np.log(1.0/max(float(gram_tol), 1e-16))
    steps = nk - 1
    decay = float((lev[0] - lev[-1]).real)
    dist = float(abs(lev[0] - lev[-1]))
    out["damping"], out["turn"] = dt*decay, dt*dist
    if dt*decay*steps > LONG*hold:
        out["verdict"] = "long"
        step = max(hold/decay, KEEP/float(abs(lev[0] - lev[1])))/steps
        if step < 0.7*dt:    # else no shorter step is worth a run
            out["suggested"] = step
    elif dt*dist*steps < SHORT:
        out["verdict"], out["suggested"] = "short", hold/(steps*dist)
    gap = float((found[0] - found[1]).real)
    if gap > 0:
        band = [x for x in found[1:]
                if (found[0] - x).real <= (1.0 + BAND)*gap]
        out["band"], out["gap"] = len(band), gap
        if len(band) >= BAND_LEVELS:
            out["spacing"] = float(min(
                abs(a - b) for a, b in zip(band[:BAND_LEVELS - 1],
                                           band[1:BAND_LEVELS])))
            out["resolution"] = out["spacing"]*hold/gap
    return out


def _warn_step(cert, nk, given):
    """The warnings of get_krylov_spectrum on the certificate of the run
    it returns."""
    import warnings
    dt, lev = cert["dt"], cert["levels"]
    if given or cert["suggested"] is None:
        tail = ""
    elif dt != cert["first_dt"]:
        tail = (" (the default step, %.3g at first, was changed once)"
                % cert["first_dt"])
    else:
        tail = " (the run at that step failed, so this one is returned)"
    if cert["verdict"] == "long":
        if cert["suggested"] is None:
            advice = ("a shorter dt would lose the levels closest to the "
                      "first one, so raise nk with it")
        else:
            advice = "dt=%.3g suits them better" % cert["suggested"]
        warnings.warn(
            "get_krylov_spectrum: each step of dt=%.3g damps the levels "
            "%.3g above the first one by e^-%.3g, so only the first few of "
            "the %d snapshots hold them, and they can be off by a part of "
            "their spacing with a small res; %s%s"
            % (dt, (lev[0] - lev[-1]).real, cert["damping"], nk, advice,
               tail), StepWarning, stacklevel=4)
    elif cert["verdict"] == "short":
        warnings.warn(
            "get_krylov_spectrum: the %d snapshots of dt=%.3g cover a time "
            "of %.3g, and the first %d levels found lie within %.3g: the "
            "evolution does not tell them apart, and they can be off by a "
            "part of their spacing with a small res; dt=%.3g suits them, "
            "or raise nk%s" % (nk, dt, (nk - 1)*dt, len(lev),
                               abs(lev[0] - lev[-1]), cert["suggested"],
                               tail), StepWarning, stacklevel=4)
    r = cert["resolution"]
    if r is not None and r < RESOLVE:
        warnings.warn(
            "get_krylov_spectrum: %d of the levels found lie in a band "
            "%.3g above the first one and as close as %.3g to each other. "
            "The snapshots lose such a band (gram_tol) before the "
            "evolution tells its levels apart, at any dt, so they can be "
            "off by a part of their spacing with a small res. The first "
            "level is not affected; for a Hermitian H, get_excited() "
            "finds the others" % (cert["band"], cert["gap"],
                                  cert["spacing"]),
            StepWarning, stacklevel=4)


def get_krylov_spectrum(self, G=None, nk=20, dt=None, alpha=None,
                        gram_tol=1e-12, seed=0, exact_residuals=False,
                        mode="DMRG"):
    """Return (ev, res, obs) for the generator G (default -H).

    - ev: eigenvalues of G on the Krylov space, largest real part first
      (for the default G=-H, the energies are -ev)
    - res: how far each eigenvalue moves when the last snapshot of each
      branch is dropped, the paper's tracking of the spectrum, at no extra
      cost; a converged eigenvalue does not move. It ranks the modes by
      convergence but underestimates the error, by a factor 3 to 40 on
      small chains against ED. With
      exact_residuals=True it is ||G r - lambda r|| for each normalized
      eigenvector r instead, which costs a matrix element of G^dag G for
      every pair of snapshots and cannot resolve values below about 1e-8
      of the operator scale. mode="ED" always gives the exact residual.
    - obs(O, k): <r_k|O|r_k>/<r_k|r_k> for a MultiOperator O. The matrix of
      O over the snapshots is kept, so further levels k of one O are free

    nk snapshots per branch, imaginary-time step dt, contour angle alpha
    of the second branch (None: estimated), gram_tol the relative
    deflation threshold, seed for the random starts. DMRG runs on
    itensor_version="python", 3 and "julia_live"; mode="ED" diagonalizes
    G densely and returns every eigenvalue, in the same order.

    In a conserved sector the levels are those of the sector. G has to
    conserve its charges, and the starts are random states of the sector,
    which `seed` does not fix.

    dt=None starts from 0.5 over the typical coupling of G
    (generator_unit), so that the levels of s*H are s times those of H,
    and checks that step on the levels found (step_certificate): when it
    damps them too fast, or too little over the whole run, the spectrum
    is computed once more with the step that suits them, unless that
    step would lose the levels closest to the first one. A given dt is
    used as it is. Either way a StepWarning says when the step of the
    result does not suit its levels, and when the levels after the first
    are too close to each other for this method; res shows neither. The
    certificate of the last call is self.krylov_certificate, with the
    step used (dt), the first guess (first_dt) and the number of
    repetitions."""
    from . import groundstate
    if G is None:
        groundstate.require_hamiltonian(self)
        G = -1 * self.hamiltonian
    G = symbolic(G)
    mode = self.get_mode(mode=mode)
    self.krylov_certificate = None
    if mode == "ED":
        return _krylov_spectrum_ed(self, G)
    if mode != "DMRG":
        raise ValueError("get_krylov_spectrum: unrecognized mode " + repr(mode))
    given = dt is not None
    if not given:
        dt = DT / generator_unit(G)

    chain, starts, project = self, None, None
    if self.conserved_sector:
        chain, starts, project = _in_the_sector(self, G)

    def run(step):
        return krylov_spectrum_dmrg(chain, G, nk=nk, dt=step, alpha=alpha,
                                    gram_tol=gram_tol, seed=seed,
                                    starts=starts, project=project,
                                    exact_residuals=exact_residuals)
    ks = run(dt)
    cert = step_certificate(ks.eigenvalues, dt, nk, gram_tol)
    cert["first_dt"], cert["repetitions"] = float(dt), 0
    if not given and cert["suggested"] is not None:
        # one repetition at the step the levels found ask for; a run that
        # fails there leaves the first one, with its warning
        step = min(cert["suggested"], STEP_GROW*dt)
        try:
            again = run(step)
        except (RuntimeError, ArithmeticError, ValueError,
                np.linalg.LinAlgError):
            again = None
        if again is not None and len(again.eigenvalues):
            ks = again
            cert = step_certificate(ks.eigenvalues, step, nk, gram_tol)
            cert["first_dt"] = float(dt)
        cert["repetitions"] = 1
    self.krylov_certificate = cert
    _warn_step(cert, nk, given)

    kept = {}    # the matrices of the last operators, for further levels

    def obs(O, k):
        key = _operator_key(O)
        Om = kept.get(key)
        if Om is None:
            Om = _operator_matrix(ks, operator_handle(chain, O),
                                  key is not None and O.is_hermitian())
            if key is not None:
                if len(kept) >= OBS_KEPT:
                    kept.pop(next(iter(kept)))
                kept[key] = Om
        c = ks.coefficients[:, k]
        return np.vdot(c, Om @ c) / np.vdot(c, ks.M @ c)
    return ks.eigenvalues, _res(ks), obs


def _in_the_sector(self, G):
    """(chain, starts, project) for the levels of G in the conserved sector:
    a copy of the chain with no sector, two random states of the sector, and
    the projection on it. The evolution is in imaginary time, so a rounding
    error in a sector whose levels lie higher would grow past the state. A
    charge penalty in G does not do: the backward steps of TDVP make it
    grow."""
    from . import thermalmps
    from .mps import MPS
    from .multioperatortk import charge as chargetk
    names = tuple(sorted(self.conserved_sector))
    q = chargetk.multioperator_charge(self, G, names)
    if q is None or any(q):
        raise ValueError("get_krylov_spectrum: G does not conserve %s, so it "
                         "has no levels in the sector" % ", ".join(names))
    if self.itensor_version == "julia_live":
        raise NotImplementedError(
            "get_krylov_spectrum in a conserved sector runs on "
            "itensor_version=\"python\" and 3, and with mode=\"ED\"")
    out = self.clone()
    out.set_conserved_sector()
    onto = thermalmps.sector_projector(
        out, *thermalmps._site_charges(self, doubled=False))
    starts = tuple(out.import_mps(self.random_mps()).cpp_handle
                   for _ in range(2))

    def project(handle):
        return onto(MPS(out, cpp_handle=handle)).cpp_handle
    return out, starts, project


OBS_KEPT = 32    # operators whose matrix obs() keeps, (2 nk)^2 numbers each


def _operator_key(O):
    """The terms of a MultiOperator as a dictionary key, None for an
    operator of another type."""
    if not isinstance(O, MultiOperator):
        return None
    return tuple((complex(t[0]),) + tuple((f[0], f[1]) for f in t[1:])
                 for t in O.op)


def _operator_matrix(ks, A, hermitian=False):
    """<rho_i|A|rho_j> over the stored states of the KrylovSpectrum ks, A
    an MPO from operator_handle. On "python" one batched sweep per ket for
    each chunk of bras, bounded in memory as clik.KrylovMatrices is. On a
    session (ks.ops) one contraction per pair, half of the pairs when A is
    Hermitian."""
    states = ks.states
    n = len(states)
    if hasattr(ks, "ops"):
        out = np.zeros((n, n), dtype=complex)
        for i in range(n):
            for j in range(i if hermitian else 0, n):
                out[i, j] = ks.ops.sandwich(states[i], A, states[j])
                if hermitian:
                    out[j, i] = np.conj(out[i, j])
        return out
    from .pyitensor.clik import KrylovMatrices
    from .pyitensor.mpsalgebra import (BatchedBras, _bond_dims,
                                       mpo_arrays_device)
    W = mpo_arrays_device(A)
    chi = max(max(_bond_dims(s).values(), default=1) for s in states)
    w = max(a.shape[0]*a.shape[1] for a in W)*max(a.shape[2] for a in W)
    size = max(1, KrylovMatrices._CHUNK_ENTRIES//(chi*chi*w))
    rows = []
    for i in range(0, n, size):
        bras = BatchedBras(states[i:i+size])
        rows.append(np.stack([bras.sandwiches(W, s) for s in states], axis=1))
    return np.concatenate(rows)


def operator_handle(self, O):
    """The session's MPO of the MultiOperator O, for ks.expectation."""
    if self.itensor_version == "python":
        return self._session._mpo(O.to_terms())
    if self.itensor_version == "julia_live":
        return self.toMPO(O).jlmpo
    return self.toMPO(O).cpp_handle


def _res(ks):
    """The exact residuals when they were computed, else the tracking."""
    return ks.residuals if ks.residuals is not None else ks.changes


def krylov_spectrum_dmrg(self, G, nk=20, dt=None, alpha=None, gram_tol=1e-12,
                         seed=0, starts=None, exact_residuals=False,
                         traceless=False, sector_charge=None, substeps=1,
                         project=None):
    """The clik.KrylovSpectrum of the MultiOperator G on this chain, with
    its stored states, for a caller that needs more than <r|O|r>
    (Lindblad_Chain reads traces off it). dt=None is the default step of
    get_krylov_spectrum. `starts`, `traceless`, `sector_charge` and
    `substeps`: see pyitensor Chain.krylov_spectrum and
    clik.krylov_spectrum. On itensor_version=3 it is cliksession.py's
    port, whose KrylovSpectrum reads its matrix elements on the session,
    and on "julia_live" the same port on mpsjulialive/clik.py's
    operations, with random starts only."""
    if self.itensor_version not in ("python", 3, "julia_live"):
        raise NotImplementedError(
            "get_krylov_spectrum runs on itensor_version=\"python\", 3 and "
            "\"julia_live\" only (got " + repr(self.itensor_version) + "); "
            "use mode=\"ED\" for a small chain or setup_python() to switch "
            "this one")
    if dt is None:
        dt = DT / generator_unit(G)
    if self.itensor_version == "julia_live":
        # only Lindblad_Chain passes these, and it puts the doubled chain
        # of a julia_live chain on "python" (lindblad.py)
        if starts is not None or traceless or sector_charge is not None:
            raise NotImplementedError(
                "get_krylov_spectrum on julia_live has random starts only: "
                "product starts and the traceless branch of a Lindbladian "
                "run on itensor_version=\"python\" and 3")
        from . import cliksession
        from .mpsjulialive import clik
        # before the operations read maxm: the probe sets it to 8 and back
        hermitian = self.is_hermitian(G)
        return cliksession.krylov_spectrum(
                self, G, hermitian, nk=nk, dt=dt, alpha=alpha,
                gram_tol=gram_tol, seed=seed, exact_residuals=exact_residuals,
                substeps=substeps, ops=clik.Session(self, hermitian))
    # decided before the sweep parameters go to the session: the witness
    # probe of is_hermitian() runs at a bond dimension of at most 8 and
    # leaves the session there, which put the whole v3 evolution at 8
    hermitian = self.is_hermitian(G) if self.itensor_version == 3 else None
    self._session.set_sweep_params(self.maxm, self.nsweeps, self.cutoff,
                                   self.noise)
    self._session.set_mpomaxm(max(self.maxm, self.mpomaxm))
    if self.itensor_version == 3:
        self._session.set_verbose(self.verbose)   # GSE prints unless quiet
        if not hasattr(self._session, "clik_random_starts"):
            raise NotImplementedError(
                "get_krylov_spectrum: the compiled v3 extension predates "
                "CLIK-MPS; rebuild it (make pybind in src/dmrgpy/mpscpp3)")
        from . import cliksession
        return cliksession.krylov_spectrum(
                self, G, hermitian, nk=nk, dt=dt, alpha=alpha,
                gram_tol=gram_tol, seed=seed, starts=starts,
                exact_residuals=exact_residuals, traceless=traceless,
                sector_charge=sector_charge, substeps=substeps,
                project=project)
    return self._session.krylov_spectrum(G.to_terms(), nk=nk, dt=dt,
                                         alpha=alpha, gram_tol=gram_tol,
                                         seed=seed, starts=starts,
                                         exact_residuals=exact_residuals,
                                         traceless=traceless,
                                         sector_charge=sector_charge,
                                         substeps=substeps, project=project)


def _krylov_spectrum_ed(self, G):
    """The ED reference: every eigenvalue of the dense G, in the DMRG
    order, with its exact residual."""
    ed = self.get_ED_obj()
    Gd = ed.get_operator(G)
    Gd = Gd.toarray() if hasattr(Gd, "toarray") else np.asarray(Gd)
    lam, V = np.linalg.eig(Gd)
    order = np.argsort(-lam.real, kind="stable")
    lam, V = lam[order], V[:, order]
    V = V / np.linalg.norm(V, axis=0)
    res = np.linalg.norm(Gd @ V - V * lam, axis=0)

    def obs(O, k):
        Od = ed.get_operator(O)
        v = V[:, k]
        return np.vdot(v, Od @ v) / np.vdot(v, v)
    return lam, res, obs
