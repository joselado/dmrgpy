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


# The default step between snapshots, in units of 1/generator_unit(G)
DT = 0.5


def coefficients(O, moving=False):
    """The magnitudes of the coefficients of an operator in canonical
    form, its constant left out; empty for a number, for None and for an
    operator set as an MPO, which carries no terms. moving=True keeps the
    terms that move one product state to another, the hoppings, flips and
    transverse fields (a factor that is not diagonal on its site), and all
    the terms when every one is diagonal."""
    if type(O) not in (MultiOperator, list, tuple):
        return []
    terms = [t for t in obj2MO(O).simplify().op
             if any(f[0] != "Id" for f in t[1:]) and t[0] != 0]
    if moving:
        terms = [t for t in terms
                 if any(not is_diagonal(f[0]) for f in t[1:])] or terms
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

    nk snapshots per branch, imaginary-time step dt (None: 0.5 over the
    typical coupling of G, generator_unit, so that the levels of s*H are s
    times those of H; a dt much longer or shorter than that loses the
    higher levels, and res does not show it), contour angle alpha of the
    second branch (None: estimated), gram_tol the relative deflation
    threshold, seed for the random starts. DMRG runs on
    itensor_version="python", 3 and "julia_live"; mode="ED" diagonalizes
    G densely and returns every eigenvalue, in the same order."""
    from . import groundstate
    if G is None:
        groundstate.require_hamiltonian(self)
        G = -1 * self.hamiltonian
    mode = self.get_mode(mode=mode)
    if mode == "ED":
        return _krylov_spectrum_ed(self, G)
    if mode != "DMRG":
        raise ValueError("get_krylov_spectrum: unrecognized mode " + repr(mode))
    if dt is None:
        dt = DT / generator_unit(G)
    ks = krylov_spectrum_dmrg(self, G, nk=nk, dt=dt, alpha=alpha,
                              gram_tol=gram_tol, seed=seed,
                              exact_residuals=exact_residuals)

    kept = {}    # the matrices of the last operators, for further levels

    def obs(O, k):
        key = _operator_key(O)
        Om = kept.get(key)
        if Om is None:
            Om = _operator_matrix(ks, operator_handle(self, O),
                                  key is not None and O.is_hermitian())
            if key is not None:
                if len(kept) >= OBS_KEPT:
                    kept.pop(next(iter(kept)))
                kept[key] = Om
        c = ks.coefficients[:, k]
        return np.vdot(c, Om @ c) / np.vdot(c, ks.M @ c)
    return ks.eigenvalues, _res(ks), obs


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
                         traceless=False, sector_charge=None, substeps=1):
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
    if self.conserved_sector:
        raise NotImplementedError(
            "get_krylov_spectrum does not support a conserved sector yet: "
            "its random starts are not confined to it")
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
                sector_charge=sector_charge, substeps=substeps)
    return self._session.krylov_spectrum(G.to_terms(), nk=nk, dt=dt,
                                         alpha=alpha, gram_tol=gram_tol,
                                         seed=seed, starts=starts,
                                         exact_residuals=exact_residuals,
                                         traceless=traceless,
                                         sector_charge=sector_charge,
                                         substeps=substeps)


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
