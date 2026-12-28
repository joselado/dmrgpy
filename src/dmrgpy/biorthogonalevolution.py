"""Biorthogonal real-time evolution after a non-Hermitian quench.

    O_LR(t) = <L(t)|O|R(t)> / <L(t)|R(t)>,
    |R(t)> = e^{-iHt}|psi0>,   |L(t)> = e^{-iH^dagger t}|psi0>,

so that <L(t)| = <psi0|e^{iHt}, and the numerator is the Heisenberg
operator e^{iHt} O e^{-iHt} in the start state. For a Hermitian H the two
states are one and O_LR(t) is the normalized <psi(t)|O|psi(t)>, what
timedependent.evolve_and_measure returns.

The scheme is the independent one of arXiv:2609.15099 (Javanmard and
Kazemian): R is evolved under H and the ket L under H^dagger, each by the
chain's own real-time step with its own truncation. The left ket is
evolved forward with e^{-i dt H^dagger}, H^dagger taken on the
MultiOperator; NH-DMRG's transposed left state is another object, and
conj(L) under H^T with the same step would be e^{+iH^dagger t}.

The certificate is exact: <L(t)|R(t)> = <psi0|psi0> for the exact
evolution, so eps(t) = |<L(t)|R(t)>/<psi0|psi0> - 1| is a check of the
truncation (Eq. 18 there). It is not a bound on the error of O_LR: the
ratio amplifies a truncation error by about 1/beta, beta = |<L|R>| for
unit states, and once beta falls below about 1e-5 the error can be 100
times eps. It does not see the time-step error: a
step error acts as a changed H', and e^{-i dt H'} on R with
e^{-i dt H'^dagger} on L conserves <L|R> just as well (measured on the
paper's chain, 3.8e-5 at dt=0.05 and 1.5e-5 at dt=0.025 with eps 3e-7);
dt is checked by halving it. The
norms carry physics under a non-Hermitian H, so each state is brought to
unit norm after a step and the logarithm of the factor is accumulated;
the observable is a ratio and does not see it, eps does. The plan and the
measured checks are in docs/biorthogonal_tdvp_plan.md.
"""

import warnings

import numpy as np

from . import multioperator
from .capabilities import REFUSAL
from .multioperatortk.staticoperator import symbolic


# The drift of <L|R> above which a result is warned (the author's pick of
# 2026-12-09).
EPS_WARN = 1e-3


class BiorthogonalDriftWarning(UserWarning):
    """The conserved overlap <L(t)|R(t)> drifted above EPS_WARN."""


def evolve_and_measure_biorthogonal(self, operator, wf, nt=1000, dt=1e-2,
                                    mode=None, info=False):
    """(ts, values) with values[k] = O_LR(k*dt), one column per operator for
    a list of operators, which are measured along one evolution, and a dict as
    a third element with info=True: "eps" (also as "residuals") and "beta" per
    time, "certificate" (the
    largest eps), "converged" (certificate <= EPS_WARN), "hermitian" (one
    state evolved), "log_norm_left"/"log_norm_right" (the accumulated
    log norms) and "cost" (number of steps per state)."""
    from .mpsalgebra import wavefunction_mode
    from .timedependent import _real_step
    dt = _real_step(dt)
    if wf is None:
        raise ValueError("wf is the start state of the quench and is "
                         "required: an eigenstate of H does not evolve")
    route = wavefunction_mode(wf, mode=mode)
    many = isinstance(operator, (list, tuple))
    if many and not operator:
        raise ValueError("evolve_and_measure_biorthogonal: give at least one "
                         "operator")
    Os = [multioperator.obj2MO(symbolic(x))
          for x in (operator if many else [operator])]
    h = multioperator.obj2MO(symbolic(self.hamiltonian))
    hermitian = bool(h.is_hermitian())
    nt = int(nt)
    if route == "ED":
        out = _evolve_ed(self, h, Os, wf, nt, dt, hermitian)
    else:
        out = _evolve_mps(self, h, Os, wf, nt, dt, hermitian)
    values, eps, beta, logl, logr = out
    ts = np.array([dt*k for k in range(nt)])
    certificate = float(np.max(eps)) if len(eps) else 0.0
    if certificate > EPS_WARN:
        k = int(np.argmax(eps))
        warnings.warn(
            "biorthogonal evolution: <L(t)|R(t)> drifted by %.2e from its "
            "conserved value at t=%.4g (warned above %.0e); raise maxm "
            "(now %s) or lower cutoff (now %s)"
            % (certificate, ts[k], EPS_WARN, getattr(self, "maxm", None),
               getattr(self, "cutoff", None)),
            BiorthogonalDriftWarning, stacklevel=3)
    values = np.array(values, dtype=complex).reshape(nt, len(Os))
    if not many: values = values[:, 0]
    if not info:
        return ts, values
    rep = {"eps": np.array(eps), "residuals": np.array(eps),
           "beta": np.array(beta),
           "certificate": certificate,
           "converged": bool(certificate <= EPS_WARN),
           "hermitian": hermitian,
           "log_norm_left": np.array(logl), "log_norm_right": np.array(logr),
           "cost": {"steps_per_state": nt,
                    "states": 1 if hermitian else 2},
           "route": route}
    return ts, values, rep


def _eps(lr, logl, logr, n0):
    """|<L|R>/<psi0|psi0> - 1| with <L|R> = e^{logl+logr} lr."""
    with np.errstate(over="ignore", invalid="ignore"):
        e = abs(np.exp(logl + logr)*lr/n0 - 1.0)
    return float(e) if np.isfinite(e) else np.inf


def _loop(nt, overlap, braket, step_r, step_l, norm, scale, psi0, n0,
          hermitian):
    """The measure-then-step loop shared by both routes. step_l is None
    when H is Hermitian, and then L is R."""
    r = psi0
    l = psi0
    n_start = norm(psi0)
    r = scale(r, 1.0/n_start)
    l = r
    logr = logl = float(np.log(n_start))
    values, eps, beta, logls, logrs = [], [], [], [], []
    for k in range(nt):
        # measure before stepping, so entry k is time k*dt, as in
        # timedependent.evolve_and_measure
        lr = overlap(l, r)
        values.append(braket(l, r)/lr)
        beta.append(abs(lr))
        eps.append(_eps(lr, logl, logr, n0))
        logls.append(logl)
        logrs.append(logr)
        if k == nt - 1:
            break
        r = step_r(r)
        nr = norm(r)
        r = scale(r, 1.0/nr)
        logr += float(np.log(nr))
        if hermitian:
            l, logl = r, logr
        else:
            l = step_l(l)
            nl = norm(l)
            l = scale(l, 1.0/nl)
            logl += float(np.log(nl))
    return values, eps, beta, logls, logrs


def _evolve_ed(self, h, Os, wf, nt, dt, hermitian):
    from .edtk import tdtk
    edobj = self.get_ED_obj()
    H = edobj.get_operator(h)
    As = [edobj.get_operator(O) for O in Os]
    # state_vector refuses a state of another conserved sector, also one
    # of the same dimension
    v0 = np.array(edobj.state_vector(
        wf, what="evolve_and_measure_biorthogonal"), dtype=complex)
    n0 = complex(np.vdot(v0, v0))
    # tdtk.evolve applies e^{+iht}, so -H gives e^{-iHt}
    step_r = tdtk.stepper(-H, dt)
    step_l = None if hermitian else tdtk.stepper(-H.conj().T, dt)
    return _loop(nt, lambda l, r: complex(np.vdot(l, r)),
                 lambda l, r: np.array([np.vdot(l, A@r) for A in As]),
                 step_r, step_l, lambda v: float(np.linalg.norm(v)),
                 lambda v, c: v*c, v0, n0, hermitian)


def _evolve_mps(self, h, Os, wf, nt, dt, hermitian):
    from .timedependent import check_tevol_method
    if self.itensor_version not in (3, "python", "julia_live"):
        raise REFUSAL("evolve_and_measure_biorthogonal runs on "
                      "itensor_version=3, \"python\" and \"julia_live\" "
                      "only (got %r); "
                      "mode=\"ED\" is the exact route"
                      % (self.itensor_version,))
    check_tevol_method(self)
    from . import mpsinterop
    wf = mpsinterop.native(self, wf)  # a state of this chain, norm kept
    if self.tevol_method not in ("TDVP", "AUTO"):
        # the step is two-site TDVP with its norm change kept, which the
        # other integrators do not offer; said, not done silently
        warnings.warn("evolve_and_measure_biorthogonal: tevol_method=%r is "
                      "not available for this method, two-site TDVP is "
                      "used instead" % (self.tevol_method,), UserWarning,
                      stacklevel=4)
    if self.itensor_version != "julia_live":  # it has no session
        from .groundstate import send_hamiltonian
        send_hamiltonian(self)
    Hop = self.toMPO(h)
    Hd = None if hermitian else self.toMPO(h.get_dagger())
    Aops = [self.toMPO(O) for O in Os]
    n0 = complex(wf.dot(wf))
    route = "evolve_and_measure_biorthogonal"

    def make_step(op, hop):
        return mps_stepper(self, op, hop, dt, wf, bras=[wf], observable=Aops,
                           route=route, hermitian=hermitian)
    return _loop(nt, lambda l, r: complex(l.dot(r)),
                 lambda l, r: np.array([complex(A.aMb(l, r)) for A in Aops]),
                 make_step(Hop, h),
                 None if hermitian else make_step(Hd, h.get_dagger()),
                 lambda psi: float(psi.norm()),
                 lambda psi, c: psi*c, wf.copy(), n0, hermitian)


def mps_stepper(self, op, h, dt, wf, bras, observable=None, route="evolution",
                hermitian=False):
    """step(psi) = e^{-i dt h}|psi> by one step of two-site TDVP, the change
    of the norm kept, for the MultiOperator h and its MPO op, from the state
    wf on. bras are the states that the evolved one is contracted with, and
    observable the MPO between them, or a list (None for overlaps)."""
    if self.itensor_version == "julia_live":
        from .mpsjulialive import timedependent as tdjl
        return tdjl.mps_stepper(self, op, h, dt, wf, route, hermitian)
    from .timedependent import (_skips_a_site, _below_full_bonds,
                                StartExpansion, expansion_operator)
    from . import mps as mpsmod
    self._session.set_sweep_params(self.maxm, self.nsweeps, self.cutoff,
                                   self.noise)
    self._session.set_mpomaxm(max(self.maxm, self.mpomaxm))
    # a two-site step from a product state does not see a term that skips a
    # site, so the start takes an expansion with the operator of its own
    # evolution (timedependent.StartExpansion)
    expands = _skips_a_site(h) and _below_full_bonds(self, wf.cpp_handle)

    def hints():
        """What the charge blocks of "python" ask for (blocks.blind): the
        bras, and the observable between them and the state"""
        out = {"bras": [b.cpp_handle for b in bras]}
        if observable is not None:
            many = isinstance(observable, list)
            out["observable"] = [A.cpp_handle for A in observable] if many \
                else observable.cpp_handle
        return out

    cache = hints()  # kept from step to step
    # v3 has its Arnoldi local steps in a method of their own, which
    # keeps the norm change; "python" picks them inside
    # tdvp_step. The Lanczos ones need more iterations the larger the
    # loss of the state, and stop unconverged at their cap
    s = self._session
    if (self.itensor_version == 3 and not hermitian
            and not s.mpo_is_hermitian(op.cpp_handle)):
        def plain(psi):
            handle = s.tdvp_arnoldi_step(op.cpp_handle, psi.cpp_handle,
                                         dt, 50)
            return mpsmod.MPS(self, cpp_handle=handle).copy()
    else:
        # normalize=0: under a non-Hermitian H the norm change at real dt
        # is physics, and the certificate needs it (v3 normalizes after a
        # real dt by default)
        kwargs = {} if self.itensor_version == 3 else {"env_cache": cache}

        def plain(psi):
            handle = self._session.tdvp_step(op.cpp_handle, psi.cpp_handle,
                                             dt, 2, 50, 0, **kwargs)
            return mpsmod.MPS(self, cpp_handle=handle).copy()
    if not expands: return plain
    K = expansion_operator(self, h, wf.cpp_handle)
    start = StartExpansion(self, h, dt, route)
    at = [0, 0]  # the step, and that of the next look (None: no more)

    def step(psi):
        k, look = at
        if look is not None and k >= look:
            n = start.stride(k, psi.cpp_handle)
            at[1] = None if n is None else k + n
            if n is not None:
                handle = start.expand(K, psi.cpp_handle, stacklevel=8)
                psi = mpsmod.MPS(self, cpp_handle=handle)
                cache.clear()  # its environments are of the old state
                cache.update(hints())
        at[0] = k + 1
        return plain(psi)
    return step
