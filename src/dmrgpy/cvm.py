import contextlib
import numpy as np
from .multioperatortk.staticoperator import symbolic
from . import operatornames
from . import multioperator

def dynamical_correlator(self,es=np.linspace(0.,10.0,100),
        delta=1e-1,name="XX",i=0,j=0,info=False):
    """
    Compute the dynamical correlator using CVM method in DMRG.

    chain.cvm_solver picks the solver of the linear system:

    - "direct" (the default): the two-site sweeps on (z-H) y = B|GS> of
      cvmexplicit.py, the solve of submode="CVM_explicit", with its
      certificate and its warnings. On "python" and v3, for operators
      given as MultiOperators. In a conserved sector it runs on a copy
      without the sector, for a Hermitian H. Any other
      call takes the conjugate gradient, with a warning on "python" and
      v3 (cvmexplicit.applies).
    - "cg": the global conjugate gradient below, on every backend. Under
      truncation it stops far from the solution: 1.1 of the peak off on 12
      sites at maxm=30, where the direct solve is 1e-5 off.
    - "variational": dynamical_correlator_ddmrg, for an adjoint pair.

    The rest is about the conjugate gradient. Everything that does not
    depend on the frequency is hoisted out of the loop over es (operator
    resolution, the ground state, and the right-hand side b = -eta*B|GS>,
    which cvm_correction_vector's linear system shares across all
    frequencies). Each frequency point is
    solved independently from the same cold start -- warm-starting a
    point's CG from the previous point's correction vector was tried and
    measured to be actively harmful (on a 12-site Heisenberg chain it
    left several points stagnating at a ~100x worse residual than the
    cold start reached, shifting the correlator by ~50%), so it is
    deliberately not done.

    info=True also returns a dict as a third element, "solver" in it: for
    the direct solve the record of cvmexplicit.dynamical_correlator, for
    the global CG the iterations and the residual per frequency, for
    cvm_solver="variational" the operator check, the local solves, those
    at the cap and those with negative curvature, W per sweep, the cost,
    and the certificate "truncation_loss" with "b_norm_lost" (see
    dynamical_correlator_ddmrg).
    """
    solver = resolve_cvm_solver(self) # a misspelled value raises here
    check_delta(delta)
    correction_vector_maxm(self) # cvm_maxm is checked before any work
    AB = operatornames.str2MO(self,name,i=i,j=j) # resolve operators once
    A,B = symbolic(AB[0]),symbolic(AB[1]) # the terms of toMPO() operators
    if solver=="variational":
        # the other solvers can apply an operator that has no terms
        A,B = [operatornames.require_symbolic(x,"cvm_solver='variational'")
               for x in (A,B)]
    if _use_ddmrg(self,A,B): # variational solver (python, v3, julia_live)
        return dynamical_correlator_ddmrg(self,A,B,es=es,delta=delta,
                                          info=info)
    if solver=="variational": _warn_variational_fallback(self,A,B)
    if solver=="direct":
        from . import cvmexplicit
        direct,why = cvmexplicit.applies(self,A,B)
        if direct:
            out = cvmexplicit.dynamical_correlator(self,A,B,es,delta,
                                                   info=info,submode="CVM")
            if info: out[2]["solver"] = "direct"
            return out
        if why is not None: _warn_direct_fallback(self,why)
    wf0 = self.get_gs() # computes or returns the cached GS; also sets self.e0
    # sweep parameters used both by b below and by every CG solve
    with _cvm_sweep_params(self):
        b = _cvm_rhs(self,B,wf0,delta) # identical for every frequency
        bnorm = np.sqrt(abs(b.dot(b).real)) # the scale of the residuals
        out = [] # empty list
        nits,ress = [],[]
        for e in es: # loop over energies
            o,_,nit,res = cvm_correction_vector(self,A,B,e,delta,
                    tol=self.cvm_tol,max_it=int(self.cvm_nit),b=b,wf0=wf0,
                    warn=False)
            print("CVM in E = ",e," iterations = ",nit," residual = ",res)
            out.append(o) # store
            nits.append(nit); ress.append(res)
    _warn_if_unconverged(es,ress,self.cvm_tol,bnorm) # one for the curve
    out = np.array(out)
#    from .inference import points2function
#    (es,out) = points2function(es,out)
    if info:
        return (es,out,dict(solver="cg",iterations=nits,residual=ress,
                            tol=self.cvm_tol))
    return (es,out) # return result




CVM_SOLVERS = ("direct","cg","variational")


def resolve_cvm_solver(self):
    """chain.cvm_solver, checked: "direct" (the default), "cg" or
    "variational", anything else raises ValueError (it used to run the
    conjugate gradient for every value but "variational", a misspelling
    included)."""
    s = getattr(self,"cvm_solver","direct")
    if not (isinstance(s,str) and s in CVM_SOLVERS):
        raise ValueError("cvm_solver must be 'cg' or 'variational', or "
                         "'direct' for the default sweeps, got "+repr(s))
    return s


def check_delta(delta):
    """The broadening of a resolvent route must be a positive number, as
    on submode="TASK"; the wording is TASK's."""
    try: ok = float(delta)>0.0
    except (TypeError,ValueError): ok = False
    if not ok: raise ValueError("delta must be positive, got %r" % (delta,))


def _integer_at_least_one(value):
    if isinstance(value,(bool,np.bool_)): return False
    try: f = float(value)
    except (TypeError,ValueError): return False
    return np.isfinite(f) and f.is_integer() and f>=1.0


def inverse_nsweeps(self):
    """chain.inverse_nsweeps, checked: an integer >= 1. With 0 the direct
    sweeps of CVM_explicit returned exact zeros with a clean
    certificate."""
    n = self.inverse_nsweeps
    if not _integer_at_least_one(n):
        raise ValueError("inverse_nsweeps must be an integer >= 1, got %r"
                         % (n,))
    return int(n)


def check_resolvent_call(self,submode,**kwargs):
    """The settings and the broadening of submode="CVM", "CVM_explicit"
    and "CVMimag", checked before the ground state is touched
    (dynamics.get_dynamical_correlator); the routes check them again for
    their direct callers."""
    if "delta" in kwargs: check_delta(kwargs["delta"])
    correction_vector_maxm(self)
    from .cvmexplicit import weight_tolerance
    if submode=="CVM":
        if resolve_cvm_solver(self)=="direct" and \
                self.itensor_version in ("python",3):
            inverse_nsweeps(self)
            weight_tolerance(self)
    else: inverse_nsweeps(self)
    if submode=="CVMimag":
        weight_tolerance(self)
        if "es" in kwargs: check_continuation_grid(kwargs["es"])


def check_continuation_grid(es):
    """The frequencies of submode="CVMimag" as an array: not empty, and
    spanning a range, since the fit points are spread over [min(es),
    max(es)]. On a grid of zero width the 20 points coincide and the fit
    is 0/0: es=[1.0] gave a NaN curve with spread and bias 0.0."""
    es = np.asarray(es,dtype=float)
    if es.size==0: raise ValueError("es must not be empty")
    if not (np.max(es)>np.min(es)):
        raise ValueError("submode='CVMimag' needs es to span a range of "
                "frequencies: its %d fit points are spread over [min(es), "
                "max(es)], here of width %r. Give es a range, or take "
                "submode='CVM_explicit' for single frequencies"
                % (CONTINUATION_POINTS,float(np.max(es)-np.min(es))))
    return es


def _first_time(self,what):
    """True the first time a chain asks for this warning: the record is
    kept on the chain, so a new chain warns again"""
    seen = self.__dict__.setdefault("_cvm_warned",set())
    if what in seen: return False
    seen.add(what)
    return True


def _warn_variational_fallback(self,A,B):
    """cvm_solver="variational" on a call it cannot serve takes the
    conjugate gradient, a correct route; this says so, once per chain."""
    if self.itensor_version not in ("python",3,"julia_live"):
        why = "itensor_version=%r has no variational solver" % (
                self.itensor_version,)
    else:
        why = ("the pair is not proven to be an adjoint pair A = B^dagger, "
               "which the variational functional needs")
    if not _first_time(self,"variational fallback: "+why): return
    import warnings
    warnings.warn("cvm_solver='variational': %s, so this correlator takes "
                  "the conjugate gradient (cvm_solver='cg') instead" % why,
                  RuntimeWarning,stacklevel=3)


def _warn_direct_fallback(self,why):
    """The default solver on a call its sweeps cannot serve takes the
    conjugate gradient; this says so, once per chain and reason."""
    if not _first_time(self,"direct fallback: "+why): return
    import warnings
    warnings.warn("CVM: %s, so this correlator takes the conjugate "
                  "gradient (cvm_solver='cg') instead of the direct sweeps"
                  % why,RuntimeWarning,stacklevel=3)


def _use_ddmrg(self,A,B):
    """Whether to route this correlator through the variational
    (Jeckelmann DDMRG) solver instead of the global conjugate gradient.

    Three conditions, all necessary:

    * `self.cvm_solver == "variational"` -- opt-in (see
      manybodychain.py). A value not in CVM_SOLVERS raises
      (resolve_cvm_solver).
    * `itensor_version in ("python", 3, "julia_live")` -- the backends
      that have the two-site sweep (`pyitensor/ddmrg.py`,
      `Chain::ddmrg_correction_vector` in `mpscpp3/chain_session.h`,
      `mpsjulialive/ddmrg.py`); v2 uses the CG.
    * A == B^dagger -- the variational principle needs a real quadratic
      form bounded below, i.e. the same operator on both sides. A general
      off-diagonal <GS|A (z-H)^-1 B|GS> has no such functional, so it
      falls back to CG rather than silently minimizing the wrong thing.

    The fallback of the last two is warned by dynamical_correlator.
    """
    if resolve_cvm_solver(self)!="variational": return False
    if self.itensor_version not in ("python",3,"julia_live"): return False
    # Symbolically first, as the TD route decides the same question
    # (timedependent._pair_is_self_adjoint): the canonical form proves an
    # adjoint pair at any scale and refuses a name whose adjoint it does
    # not know. Only when that proof does not land (an alias pair such as
    # Sx against (Sp+Sm)/2, a same-site identity) does the numerical test
    # run, and is_zero_operator is relative to the difference's own
    # largest coefficient. It used to be the numerical test alone, with an
    # absolute 1e-4 on a squared norm, so any pair of operators below
    # about 1e-2 in size came through as adjoint and this solver, which
    # reads only B, returned C[B^dagger,B] for C[A,B]: 2.124 of the peak
    # off for (1e-2*Sz0, 1e-2*Sz3) (2026-09-25b audit, finding 16). "Not
    # adjoint" is always safe here, since it only sends the call to CG.
    from .multioperatortk import canonical
    if canonical.is_dagger_pair(A,B): return True
    return self.is_zero_operator(A.get_dagger()-B)


def dynamical_correlator_ddmrg(self,A,B,es=None,delta=1e-1,info=False):
    """Frequency sweep using the variational correction vector.

    Each point seeds its sweep with the previous point's converged
    correction vector. That is the opposite of what the CG path does, and
    deliberately so: warm-starting CG was measured to be actively harmful
    (see dynamical_correlator's docstring), because a global CG inherits
    the whole error history of whatever it starts from, while a
    variational sweep is non-increasing in W from *any* start -- a closer
    start can only reduce the number of sweeps needed.

    On v3 and "python" the operator (H-E0-omega)^2+eta^2 is an operator
    set (two layers of H, H, a number) and is never compressed; it is
    checked on the ground state at every frequency and raises if off. The
    two-site solves are conjugate gradients of at most cvm_local_maxiter
    iterations, and a warning names the count of solves of the last sweep
    that ended there unconverged. info=True returns a third element, a
    dict with one entry per frequency: "operator_check" (the error of
    <GS|M|GS> in units of eta^2), "W" (per sweep), "solves",
    "solves_at_cap" and "negative_curvature" (all sweeps),
    "min_curvature" (the smallest p.Mp/p.p of all solves, in units of
    eta^2),
    "solves_at_cap_last_sweep", "max_residual" (of the last sweep),
    "matvecs" and "seconds" (all sweeps), "truncation_loss" (the weight
    the truncations of the last sweep lost, relative to the returned
    weight, _truncation_loss), "b_norm_lost" (the part of ||B|GS>||^2 the
    density-matrix apply of a v3 sector lost, 0 elsewhere), and
    "last_change" (the change of W over the last sweep relative to W, None
    where the sweeps ended by their own stop, ddmrg._settled), and
    "converged" (no solve of the last sweep at the cap, the truncation
    loss at most cvm_weight_tol and the last change at most a tenth of
    it). A truncation loss above cvm_weight_tol warns naming cvm_maxm, and
    a last change above a tenth of it, at the cap of the sweeps, warns
    naming cvm_nsweeps. On julia_live the entries the backend does not
    report are None.
    """
    # experimental while its row of the capability table says so
    from . import capabilities
    from .groundstate import coefficient_scale
    capabilities.warn_experimental("dynamical.cvm_variational",
                                   what="cvm_solver=\"variational\"")
    wf0 = self.get_gs() # ensure the ground state (and self.e0) exist
    keys = ("operator_check","W","solves","solves_at_cap",
            "negative_curvature","min_curvature",
            "solves_at_cap_last_sweep","max_residual",
            "matvecs","seconds","truncation_loss","b_norm_lost",
            "last_change","converged")
    if self.itensor_version=="julia_live": # no session: ddmrg.jl
        # No _cvm_sweep_params here: on julia_live it sets self.maxm, which
        # is part of the solved state's solver key, so any get_gs() inside
        # would re-solve at cvm_maxm and overwrite wf0/e0. Nothing in this
        # route reads self.maxm (cvm_maxm and cutoff go to ddmrg.jl
        # explicitly), so the state is taken once, here.
        from .mpsjulialive import ddmrg as ddmrgjl
        sws = []
        es,out = ddmrgjl.dynamical_correlator_ddmrg(self,A,B,es,delta,
                                    wf0=wf0,e0=self.e0,sweeps=sws)
        rep = {k:[None]*len(es) for k in keys}
        floor = 1e-12*(coefficient_scale(B)[0] or 0.0)**2
        rep["W"] = [[r["W"] for r in sw] for sw in sws]
        rep["solves"] = [sum(r["solves"] for r in sw) for sw in sws]
        rep["solves_at_cap"] = [sum(r["at_cap"] for r in sw) for sw in sws]
        rep["solves_at_cap_last_sweep"] = [sw[-1]["at_cap"] if sw else 0
                                           for sw in sws]
        rep["max_residual"] = [sw[-1]["max_residual"] if sw else 0.0
                               for sw in sws]
        rep["truncation_loss"] = [_truncation_loss(sw) for sw in sws]
        rep["b_norm_lost"] = [0.0]*len(es) # b is never truncated
        rep["last_change"] = [_last_change(sw,floor) for sw in sws]
        rep["converged"] = [c==0 and l<=float(self.cvm_weight_tol) and
                            not _still_moving(self,m) for c,l,m in
                            zip(rep["solves_at_cap_last_sweep"],
                                rep["truncation_loss"],rep["last_change"])]
        _check_ddmrg_values(B,wf0,delta,es,out)
        _warn_ddmrg_cap(es,rep,int(self.cvm_local_maxiter))
        _warn_ddmrg_truncation(self,es,rep)
        _warn_ddmrg_sweeps(self,es,rep)
        rep["omega"] = list(np.asarray(es)); rep["backend"] = "julia_live"
        return (es,out,rep) if info else (es,out)
    out,x = [],None
    rep = {k:[] for k in keys}
    nmax = int(self.cvm_local_maxiter)
    # W is at most ||B|GS>||^2; one far below the square of the coefficients
    # of B is the rounding of a weight that vanishes
    floor = 1e-12*(coefficient_scale(B)[0] or 0.0)**2
    with _cvm_sweep_params(self):
        terms = self._session.ddmrg_operator_check() # once per call
        for e in es:
            err = _check_ddmrg_operator(terms,self.e0+e,delta)
            o,x,sw = self._session.ddmrg_correction_vector(
                    A.to_terms(),B.to_terms(),e,delta,self.e0,
                    correction_vector_maxm(self),int(self.cvm_nsweeps),x0=x,
                    local_maxiter=nmax)
            print("DDMRG in E = ",e," value = ",o)
            out.append(o)
            rep["operator_check"].append(err)
            rep["W"].append([r["W"] for r in sw])
            rep["solves"].append(sum(r["solves"] for r in sw))
            rep["solves_at_cap"].append(sum(r["at_cap"] for r in sw))
            rep["negative_curvature"].append(sum(r["negative"] for r in sw))
            rep["min_curvature"].append(
                min([r["min_curvature"] for r in sw]+[np.inf])/delta**2)
            last = sw[-1] if sw else dict(at_cap=0,max_residual=0.0)
            rep["solves_at_cap_last_sweep"].append(last["at_cap"])
            rep["max_residual"].append(last["max_residual"])
            rep["matvecs"].append(sum(r["matvecs"] for r in sw))
            rep["seconds"].append(sum(r["seconds"] for r in sw))
            loss = _truncation_loss(sw)
            rep["truncation_loss"].append(loss)
            # 0 where b is applied exactly; v3 in a sector applies it by
            # the density matrix at cutoff 1e-16
            rep["b_norm_lost"].append(sw[-1].get("b_lost",0.0) if sw else 0.0)
            change = _last_change(sw,floor)
            rep["last_change"].append(change)
            rep["converged"].append(last["at_cap"]==0 and
                    loss<=float(self.cvm_weight_tol) and
                    not _still_moving(self,change))
    _check_ddmrg_values(B,wf0,delta,es,np.array(out))
    _warn_ddmrg_cap(es,rep,nmax)
    _warn_ddmrg_truncation(self,es,rep)
    _warn_ddmrg_sweeps(self,es,rep)
    rep["omega"] = list(np.asarray(es))
    rep["backend"] = self.itensor_version
    if info: return (es,np.array(out),rep)
    return (es,np.array(out))


def _check_ddmrg_operator(terms,c,eta):
    """<GS|M|GS> of M = (H-c)^2 + eta^2 as the backend's operator set gives
    it, against its exact value ||H gs||^2 - 2c<H> + c^2 + eta^2 from H
    applied without truncation; raises above a tenth of eta^2, the
    smallest eigenvalue of the exact M, plus 1e-10 of the terms that
    cancel. `terms` is the session's ddmrg_operator_check(), (<HH> set,
    <H> set, ||H gs||^2 exact, <H> exact) on the normalized ground state.
    The operator set is exact by construction, so this guards the
    machinery; the compressed MPO it replaced was -0.152 against +4.0e-4
    on 44 sites at eta = 0.02. Returns the error in units of eta^2."""
    hh_got,e_got,hh,e = terms
    exact = hh - 2.0*c*e + c*c + eta*eta
    got = hh_got - 2.0*c*e_got + c*c + eta*eta
    tol = 0.1*eta*eta + 1e-10*(hh + c*c)
    if not abs(got-exact)<=tol:
        raise RuntimeError(
            "cvm_solver='variational': the operator (H-E0-omega)^2+eta^2 "
            "gives %.6g on the ground state against an exact %.6g (%.3g "
            "eta^2 off), so the variational functional may have no minimum "
            "and the spectral weight would be wrong. The operator is a set "
            "of uncompressed terms and should be exact; use submode='TASK' "
            "or cvm_solver='cg'" % (got,exact,(got-exact)/(eta*eta)))
    return (got-exact)/(eta*eta)


def _truncation_loss(sw):
    """The certificate of the variational route from the cvm_maxm side:
    half the sum over the two-site updates of the last sweep of
    W(after the split) - W(after the local solve), the functional the
    truncations lost in an average half sweep, relative to |W| of the
    returned state, which is the same ratio as the lost weight over the
    returned weight. Measured against ED on a Kondo chain (eta=0.02, 8 to
    14 sites, docs/known_issue_ddmrg_compressed_operator.md) it is 0.99 to
    1.55 times the true relative error of the weight below an error of
    0.2, and up to 27 times above it. The route
    is low by its construction near a pole at fixed cvm_maxm, with no
    local solve at the cap (31% low at 14 sites and cvm_maxm=32), so the
    cap count alone said nothing there. Infinite when nothing was swept
    or W is 0."""
    if not sw: return float("inf")
    W = sw[-1]["W"]
    if not (abs(W)>0.0): return float("inf")
    return 0.5*abs(sw[-1].get("loss",0.0))/abs(W)


def _last_change(sw,floor=0.0):
    """|W - W of the sweep before| over |W| for the last sweep of a
    correction vector, None when the sweeps ended by their stop
    (ddmrg._settled, the rule of every backend). Infinite after one sweep,
    which has nothing to compare with, and 0 where W is below floor."""
    from .pyitensor.ddmrg import _settled
    if not sw or _settled(sw): return None
    W = sw[-1]["W"]
    if abs(W)<=floor: return 0.0
    if len(sw)<2: return float("inf")
    return abs(W-sw[-2]["W"])/abs(W)


def _still_moving(self,change):
    """Whether the last sweep moved W, and so the weight, by more than a
    tenth of cvm_weight_tol, the rule of CVM_explicit
    (cvmexplicit.SWEEP_FRACTION): where the solve is slow W goes down by a
    small amount per sweep, and the error left is several of them."""
    from .cvmexplicit import SWEEP_FRACTION
    return change is not None and \
            change>SWEEP_FRACTION*float(self.cvm_weight_tol)


def _warn_ddmrg_sweeps(self,es,rep):
    """Warn, naming cvm_nsweeps, at the frequencies whose sweeps ended at
    their cap with the weight still moving. The weights are still
    returned."""
    ch = rep["last_change"]
    bad = [k for k,c in enumerate(ch) if _still_moving(self,c)]
    if not bad: return
    import warnings
    worst = max(bad,key=lambda k: ch[k])
    if np.isinf(ch[worst]):
        moved = "after one sweep, which has no change to judge it by,"
    else:
        moved = ("with the weight still moving, by %.2g of itself in the "
                 "last sweep at omega=%.4g, above a tenth of "
                 "cvm_weight_tol=%g," % (ch[worst],np.asarray(es)[worst],
                                         float(self.cvm_weight_tol)))
    warnings.warn(
        "cvm_solver='variational': the sweeps ended at cvm_nsweeps=%d %s at "
        "%d of %d frequencies. The weight there can be low by several times "
        "its last change; raise chain.cvm_nsweeps, or take "
        "submode='CVM_explicit'"
        % (int(self.cvm_nsweeps),moved,len(bad),len(ch)),
        RuntimeWarning,stacklevel=3)


def _warn_ddmrg_truncation(self,es,rep):
    """Warn, naming cvm_maxm, at the frequencies whose truncation loss is
    above cvm_weight_tol. The weights are still returned."""
    tol = float(self.cvm_weight_tol)
    loss = rep["truncation_loss"]
    bad = [k for k,l in enumerate(loss) if l>tol]
    if not bad: return
    import warnings
    worst = max(bad,key=lambda k: loss[k])
    warnings.warn(
        "cvm_solver='variational': the weight lost by the truncations of "
        "the last sweep is %.2g of the returned weight at omega=%.4g, above "
        "cvm_weight_tol=%g at %d of %d frequencies. Near a pole the weight "
        "of this route is too low at a fixed bond dimension; raise "
        "chain.cvm_maxm (now %d), or take submode='CVM_explicit'"
        % (loss[worst],np.asarray(es)[worst],tol,len(bad),len(loss),
           correction_vector_maxm(self)),RuntimeWarning,stacklevel=3)


def _warn_ddmrg_cap(es,rep,nmax):
    """Warn when two-site solves of the last sweep ended at the cap. The
    result is still returned (an uncertified result is returned and
    warned); a solve of an earlier sweep at the cap is counted in info
    but not warned, since the next sweep starts from it again."""
    capped = rep["solves_at_cap_last_sweep"]
    nbad = sum(1 for c in capped if c>0)
    if nbad==0: return
    import warnings
    worst = max(rep["max_residual"])
    warnings.warn(
        "cvm_solver='variational': %d two-site solves of the last sweep "
        "ended at cvm_local_maxiter=%d without converging, at %d of %d "
        "frequencies (largest relative residual %.2g against 1e-10). "
        "Raising cvm_local_maxiter converges the local solves but does not "
        "certify the weights: near a pole the weight of this route is a "
        "lower bound that converges slowly in chain.cvm_maxm. "
        "submode='CVM_explicit' solves the resolvent directly and reports "
        "its error"
        % (sum(capped),nmax,nbad,len(capped),worst),
        RuntimeWarning,stacklevel=3)


def _check_ddmrg_values(B,wf0,delta,es,out):
    """The variational route serves only an adjoint pair (B^dagger,B),
    whose spectral density is not negative. A value below -1e-6 of the
    peak scale ||B|GS>||^2/(pi*delta) means the sweep did not minimize
    the functional: on a 44-site Kondo chain every value came back
    negative while TASK gave 0.0097 (the MPO of (H-E0-w)^2+eta^2 had
    lost positivity, which the backends now check as well)."""
    bw = B*wf0
    scale = abs(bw.dot(bw))/(np.pi*delta)
    out = np.real(np.asarray(out))
    bad = np.flatnonzero(out < -1e-6*scale)
    if len(bad):
        k = bad[0]
        raise RuntimeError(
            "cvm_solver='variational' returned a negative spectral weight, "
            "%.3g at omega=%g (peak scale %.3g): the variational sweep did "
            "not minimize its functional; use submode='TASK' or "
            "cvm_solver='cg'" % (out[k],np.asarray(es)[k],scale))

def correction_vector_maxm(self):
    """The bond dimension of the correction vector: chain.cvm_maxm, or
    the chain's maxm at the time of the call when cvm_maxm is None (the
    default since 2026-12-02), so that a script that raises maxm after
    building the chain also raises it for every CVM route. Any other value
    than None or an integer >= 1 raises ValueError: 0 meant no cap on
    "python" and raised on v3"""
    m = self.cvm_maxm
    if m is None: return int(self.maxm)
    if not _integer_at_least_one(m):
        raise ValueError("cvm_maxm must be None (follow maxm) or an integer "
                         ">= 1, got %r" % (m,))
    return int(m)


@contextlib.contextmanager
def _cvm_sweep_params(self):
    """Point every MPO application/MPS truncation at cvm_maxm rather than
    the DMRG maxm, for the duration of a CVM computation. The C++
    backends do this via self._session.set_sweep_params(...) (no
    _session object exists to call on julia_live), so this temporarily
    overrides self.maxm instead -- mpsjulialive/mpo.py's MPO.__mul__ and
    mps.py's MPS.__add__ both read self.MBO.maxm directly, no other
    channel to override the bond dimension exists for that backend.
    A context manager (not a plain set-and-return-the-old-value function)
    so self.maxm is restored via `finally` even if the CG solve inside
    raises -- confirmed directly that the previous plain-function version
    left self.maxm permanently stuck at cvm_maxm on any exception, since
    its restore was a bare statement after the frequency loop. Safe to
    nest: cvm_correction_vector wraps itself in this too (so it stays
    correct when called standalone, not just from dynamical_correlator's
    loop), and each nested entry/exit only ever restores the self.maxm
    value that was live when *it* was entered."""
    maxm0 = self.maxm
    cmaxm = correction_vector_maxm(self)
    if self.itensor_version=="julia_live":
        self.maxm = cmaxm
        try:
            yield
        finally:
            self.maxm = maxm0
        return
    # MPS sums and StaticOperator products send the truncation at the
    # point of use (mpsalgebra.push_sweep_params), and inside the block it
    # is cvm_maxm; on exit the session is set back to the chain's maxm. It
    # stayed at cvm_maxm before, so a later MPS sum truncated there
    # (2026-12-06 hole hunt, a lead of the resolvent lens)
    from .mpsalgebra import truncation_override
    with truncation_override(self,cmaxm):
        yield










def _cvm_rhs(self,B,wf0,eta):
    """b = -eta*B|GS>, the right-hand side of the CG route, formed at
    cvm_maxm. Called inside _cvm_sweep_params, where StaticOperator*MPS
    truncates at the override it sets (on julia_live the MPO product
    reads self.maxm, which is cvm_maxm there). B*wf0 went through
    applyoperator, which keeps the chain's maxm by design, so b was cut
    at maxm and not at cvm_maxm: 4.2e-2 of ||B|GS>||^2 lost at maxm=4,
    cvm_maxm=32 on 10 sites, and the CVM value 3.7e-2 off, on v3 and
    "python" alike (2026-12-13 hole hunt). Unchanged with the default
    cvm_maxm=None, which follows maxm. An operator toMPO() already built
    (str2MO passes it through) is applied as it is, and its product
    sends the truncation at the point of use too."""
    if isinstance(B,multioperator.MultiOperator): B = self.toMPO(B)
    real = _real_rhs(self,B,wf0,eta)
    if real is not None: return real
    return (-eta)*(B*wf0)


# Whether the conjugate gradient of "python" runs in float64 when H, B
# and the ground state are real. The iterates are the same to rounding and
# an iteration is 1.3 to 1.7 times faster.
REAL_CG = True


def _real_cg_applies(self):
    """Whether float64 is tried: on "python" without a conserved sector
    (the states of a sector carry a charge grading the real copies do not
    handle)."""
    return (REAL_CG and self.itensor_version=="python"
            and not getattr(self,"conserved_sector",None))


def _own_state(self,wf):
    """Whether wf lives on the current site set of the session. A state of
    another chain or storage keeps the complex route, whose products
    convert it (mpsinterop.native)."""
    try: return self._session.mps_site_set(wf.cpp_handle)==0
    except Exception: return False


def _real_rhs(self,B,wf0,eta):
    """-eta*B|GS> formed in float64, as an ordinary state whose imaginary
    parts are exactly zero, or None when B or the ground state is not
    real. B is an MPO already built."""
    if not _real_cg_applies(self): return None
    if getattr(B,"MBO",None) is not self or not _own_state(self,wf0):
        return None
    from . import mps
    from .mpsalgebra import push_sweep_params
    from .pyitensor import backend as bk
    from .pyitensor.chain import _real_mpo
    from .pyitensor.mpsalgebra import real_copy, complex_copy_inplace
    with bk.real_arithmetic():
        g = real_copy(wf0.cpp_handle)
        if g is None: return None
        M = _real_mpo(B.cpp_handle)
        if M is None: return None
        push_sweep_params(self)
        h = self._session.apply_pure_operator(M,g)*(-float(eta))
    return mps.MPS(self,cpp_handle=complex_copy_inplace(h))


class _RealState():
    """A float64 MPS of the "python" session with the arithmetic of the
    conjugate gradient. MPS (mps.py) casts every scalar to complex, which
    would make every array complex again. Used inside
    backend.real_arithmetic() only."""
    __array_ufunc__ = None # numpy scalars leave the product to __rmul__
    def __init__(self,session,handle):
        self.session,self.handle = session,handle
    def __add__(self,x):
        return _RealState(self.session,
                          self.session.sum_mps(self.handle,x.handle))
    def __sub__(self,x): return self + (-1.0)*x
    def __rmul__(self,x):
        return _RealState(self.session,self.handle*float(x))
    def dot(self,x):
        return float(np.real(self.session.overlap(self.handle,x.handle)))
    def apply(self,H):
        return _RealState(self.session,
                          self.session.apply_pure_operator(H,self.handle))


def _real_system(self,Hshift,b):
    """(H-omega-E0) as a float64 MPO and b as a _RealState, or None when
    one of them is not real"""
    if not _real_cg_applies(self) or not _own_state(self,b): return None
    from .mpsalgebra import push_sweep_params
    from .pyitensor import backend as bk
    from .pyitensor.chain import _real_mpo
    from .pyitensor.mpsalgebra import real_copy
    with bk.real_arithmetic():
        br = real_copy(b.cpp_handle)
        if br is None: return None
        Hr = _real_mpo(Hshift.cpp_handle)
        if Hr is None: return None
    push_sweep_params(self)
    return Hr,_RealState(self._session,br)


def _conjugate_gradient(applyH,b,eta,bnorm,tol,max_it,patience,blowup):
    """The loop of cvm_correction_vector on [(H-omega-E0)^2+eta^2] xc = b,
    with applyH the product with H-omega-E0. b is an MPS or a _RealState,
    and the iterates are of the same kind. Returns (best xc, iterations,
    its residual), xc None when the loop never left xc = 0."""
    def applyA(v): return applyH(applyH(v)) + (eta*eta)*v # (H-omega-E0)^2+eta^2
    target = tol*bnorm # relative stop; b = 0 stops at once on xc = 0
    xc = None # xc = 0, so r = b (covariant under a change of units)
    r = b
    p = r
    rs_old = bnorm**2 # ||r||^2, real since the system is Hermitian PD
    best_xc,best_res,best_phi = None,bnorm,0. # phi(0) = 0
    # Early-termination guards. The MPS truncation (maxdim=cvm_maxm)
    # puts a floor on what the recurrence can reach, and once it hits
    # it, it diverges (traced on a 20-site Heisenberg chain at
    # cvm_maxm=30: the running residual grew monotonically to ~3e4 by
    # iteration 1000), so continuing to iterate is waste. Stop (a) after
    # `patience` iterations without a new minimum of phi, or (b) once
    # phi is above its minimum and the running residual `blowup` times
    # above the best iterate's. Exact CG lowers phi at every iteration,
    # so neither can fire on an untruncated solve until phi has
    # converged to its own rounding (`slack`, far below any cvm_tol).
    # They used to read ||r|| alone -- (a) counted iterations without a
    # 0.1% gain in it -- and fired on exact CG, whose ||r|| is not
    # monotone (finding 14; see the docstring). The best iterate is the
    # latest of the lowest phi, ties within the rounding going to the
    # latest; a solve that reaches tol returns the iterate that did.
    # Tunable as chain.cvm_patience / chain.cvm_blowup (manybodychain.py).
    slack = 1e-12 # relative rounding of phi, which sums two dot products
    since_best = 0 # iterations since the last new minimum of phi
    niter = 0
    for k in range(max_it):
        if best_res<=target: break # b = 0 (xc = 0 is exact), or converged
        Ap = applyA(p)
        alpha = rs_old/p.dot(Ap).real # real: <p|A|p> is real for Hermitian A
        xc = alpha*p if xc is None else xc + alpha*p
        r = r - alpha*Ap
        rs_new = r.dot(r).real
        res = np.sqrt(abs(rs_new))
        niter = k+1
        phi = -0.5*(xc.dot(b) + xc.dot(r)).real # the CG functional
        if res<=target: # converged: certified by its own residual
            best_xc,best_res,best_phi = xc,res,phi
            break
        s = slack*abs(best_phi)
        if phi<best_phi-s: since_best = 0 # progress
        else: since_best += 1
        if phi<=best_phi+s: best_xc,best_res,best_phi = xc,res,phi
        if since_best>=patience: break # the recurrence stopped improving
        if phi>best_phi and res>blowup*best_res: break # diverging
        p = r + (rs_new/rs_old)*p
        rs_old = rs_new
    return best_xc,niter,best_res


def cvm_correction_vector(self,A,B,omega,eta,tol=1e-5,max_it=1000,
        b=None,wf0=None,warn=True):
    """
    Correction Vector Method (Ramasesha; Kuhner & White 1999), returning
    dynamics.py's house convention -- the complex Lehmann density
    i*(G^R-G^A)/(2*pi) of the pair (A,B) -- computed by solving the
    Hermitian, positive-definite system

        [(H-omega-E0)^2 + eta^2] xc = -eta * B|GS> =: b

    by conjugate gradient, then recovering the correction vector as

        x = i*xc + (H-omega-E0)/eta * xc = (omega+E0+i*eta-H)^{-1} B|GS>

    This is the system the ED backend solves too
    (edtk/dynamics.py::solve_cv), carried out with MPS algebra
    (StaticOperator/MPS arithmetic) instead of dense matrices. Because
    (H-omega-E0)^2+eta^2 is Hermitian positive-definite whenever H is
    Hermitian, a Krylov method on it has no breakdown mode -- unlike the
    previous direct solve of the non-Hermitian (z-H) system via a
    hand-rolled BiCGSTAB (Chain::cvm_dynamical_correlator/bicstab in
    chain_session.h), which had no protection against BiCGSTAB's
    near-singular breakdown and could blow up.

    Stopping rule: ||r|| <= tol*||b||, relative to the right-hand side.
    It used to be ||r|| <= tol, absolute, while b carries the units of
    eta and of B, so wherever eta*||B|GS>|| was at or below tol (a small
    operator, a Hamiltonian in small units, or eta <= 2e-5 at unit scale,
    which includes get_kondo_spectrum's documented default delta=2e-6)
    the start already passed and every frequency returned the flat
    eta*<AB>/pi: 0.887 of the peak off at an operator scale of 1e-4, and
    a second-order Kondo dI/dV of 9.12e-09 against an exact 4.7124
    (2026-09-25b audit, finding 13). With b -> s*b and the system matrix
    -> s^2*(...) the relative residual is unchanged, and it bounds the
    answer: |dC|/(peak scale ||A|GS>|| ||B|GS>||/(pi*eta)) <= ||r||/||b||.
    The start is xc = 0 (r = b), not the xc = b the old BiCGSTAB used:
    b has the units of eta*B and the solution those of B/eta, so starting
    from b made the whole iteration depend on the units; from 0 it is
    exactly covariant.

    The best iterate and the two early exits read the CG functional
        phi(x) = <x|M|x>/2 - Re<b|x> = -Re(<x|b> + <x|r>)/2,
    M the system matrix and r = b - M x (the recurrence residual), and
    not the residual 2-norm they used to read. CG minimizes phi over a
    growing Krylov space, so in exact arithmetic phi falls at every
    iteration, by alpha*||r||^2/2, while ||r|| does not: on this system it
    rises by up to about the square root of the condition number, of order
    (level spacing/eta)^2, before it falls. Measured with float64 dense CG
    on a 6-site chain at eta=2e-3 on a line: 217 times its running
    minimum, and the MPS CG at full bond dimension tracked it digit for
    digit. So both exits fired on exact CG, and since the residual had
    never gone below its initial value, the "best iterate by ||r||" they
    returned was the initial guess: 1.5915e-04 against 13.2636 at
    eta=2e-3, and 7 of 121 points up to 0.989 of the peak off on a
    10-site chain at the test suite's own eta=0.05 (finding 14). Read off
    phi, "diverging" cannot happen on an untruncated solve and "no
    progress" only once phi has converged to its own rounding, the best
    iterate of one is the latest, and the first step always improves on
    the start. phi costs two MPS dot products per iteration.

    Why not the conjugate residual method, whose ||r|| is monotone too:
    it was tried and measured in the regime the exits exist for, and it
    loses them there. It carries M*p by recurrence as well as r, and
    under truncation its recurrence residual keeps falling while the
    iterate does not improve: on the 20-site Heisenberg chain at
    cvm_maxm=30 it ran 952 and 1000 iterations (228 s and 240 s per point
    against 11 s) and reported convergence at 1e-5 of ||b||, and on 14
    sites against exact ED it was no more accurate than CG (4.2e-2 against
    3.3e-2 at omega=0.3, eta=0.15, cvm_maxm=10) at up to three times the
    iterations. Truncated CG's recurrence does the opposite -- phi stops
    falling and ||r|| rises -- which is what the exits catch: on the same
    20-site chain (omega=0.3 and 1.0) this loop stops at 104 and 112
    iterations (41 s and 45 s single-core, against 50 iterations and 15 s
    and 21 s for the old exits, which returned the flat initial guess
    there), with a relative residual of 7.1 and 5.4, which the warning
    reports.

    b optionally supplies a precomputed right-hand side -eta*B|GS>,
    which is frequency-independent and can be shared across a sweep.
    Returns (value, best_xc, iterations_used, best_residual) so callers
    can report the solver effort and convergence quality per point;
    best_residual is the absolute ||r|| of best_xc, whose ratio to
    ||b|| is what tol is compared with. An unconverged solve warns, unless
    warn=False, for a caller that judges a whole curve
    (dynamical_correlator). Implemented purely with
    already-exposed Python primitives (self.toMPO()/StaticOperator for a
    build-once/apply-many MPO, MPS +/-/scalar-* and .dot() for the rest),
    so no new C++/pybind11 bindings and no recompilation are needed to
    tune this further -- unlike the KPM/TDVP paths, which run their inner
    loop in C++.
    """
    # a caller inside _cvm_sweep_params hands wf0 over: on julia_live the
    # context changes self.maxm, and a get_gs() there solves again from a
    # random start, a state of another phase than the one in b
    if wf0 is None: wf0 = self.get_gs() # also sets self.e0
    with _cvm_sweep_params(self):
        # (H-omega-E0) as an MPO, rebuilt per omega: measured at ~1 ms, i.e.
        # negligible next to a single CG iteration (~2 MPO applications,
        # ~0.03-0.1 s at 12-20 sites). Applying the shift at MPS level
        # instead (HmE0*v - omega*v, one shared MPO) was benchmarked ~2x
        # SLOWER per application (extra truncated sums), so don't "optimize"
        # this line by hoisting it out of the frequency loop.
        Hshift = self.toMPO(symbolic(self.hamiltonian)-(self.e0+omega))
        if b is None: b = _cvm_rhs(self,B,wf0,eta) # -eta*B|GS>
        bnorm = np.sqrt(abs(b.dot(b).real)) # ||b||, the scale of every residual
        pars = dict(eta=eta,bnorm=bnorm,tol=tol,max_it=max_it,
                    patience=int(getattr(self,'cvm_patience',50)),
                    blowup=float(getattr(self,'cvm_blowup',100.0)))
        real = _real_system(self,Hshift,b)
        if real is None:
            best_xc,niter,best_res = _conjugate_gradient(
                    lambda v: Hshift*v,b,**pars)
        else: # the same loop on float64 arrays ("python")
            from . import mps
            from .pyitensor import backend as bk
            from .pyitensor.mpsalgebra import complex_copy_inplace
            Hr,br = real
            with bk.real_arithmetic():
                x,niter,best_res = _conjugate_gradient(
                        lambda v: v.apply(Hr),br,**pars)
            best_xc = None if x is None else mps.MPS(self,
                    cpp_handle=complex_copy_inplace(x.handle.copy()))
        if warn: _warn_if_unconverged([omega],[best_res],tol,bnorm)
        # The house convention (dynamics.py) needs both resolvents,
        #   i*(G^R-G^A)/(2*pi),   G^R/G^A = <GS|A (w+E0 -+ ... i*eta-H)^-1 B|GS>,
        # and both come out of this one solve for free. The system
        # matrix (H-w-E0)^2+eta^2 is even in eta, so flipping eta only
        # negates the right-hand side: xc(-eta) = -xc(+eta), and the
        # recovery formula turns into
        #   x(-eta) = -i*xc + (H-w-E0)*xc/eta  (vs  +i*xc + ... for +eta).
        # Hence G^R-G^A = <GS|A (2i*xc)> and the whole correlator is just
        #   i*(2i*<GS|A|xc>)/(2*pi) = -<GS|A|xc>/pi,
        # with the (H-w-E0)*xc/eta piece -- the dispersive part -- cancelling
        # identically. So this is also one MPO application cheaper than the
        # -Im(G^R)/pi it replaces, which built the full correction vector
        # x = i*xc + Hshift*xc/eta first.
        #
        # That -Im(G^R)/pi equals this only for a real Lehmann weight
        # M_n = <GS|A|n><n|B|GS>, i.e. only for A = B^dagger. For a general
        # pair the two differ by more than the correlator's own peak
        # (measured 0.5746 against a peak of 0.4257 on a 4-site
        # complex-hopping fermionic chain), and it was this backend, not
        # mode="ED", that sat off the convention: only the density
        # satisfies integral dw = <GS|A B|GS>. (2026-09 audit, finding #5.)
        if best_xc is None: # never left xc = 0 (b = 0, or max_it = 0)
            return 0., 0.*b, niter, best_res
        C = -wf0.dot(A*best_xc)/np.pi # <GS|A|xc>, xc = -eta*[(H-w-E0)^2+eta^2]^-1 B|GS>
        return C, best_xc, niter, best_res


def _warn_if_unconverged(es,ress,tol,bnorm,factor=100.):
    """Say so, loudly, when the solves at the frequencies es stopped, with
    the residuals ress, far short of `tol`: one warning per call, for the
    worst of them. No record of past warnings is kept, so a silent curve
    has converged to factor*tol, whatever the chain warned about before.

    Relative to ||b||, as the stopping rule is: ress/||b|| is also a
    bound on the error of the returned value relative to the spectrum's
    peak scale (see cvm_correction_vector's docstring). It used to compare
    the absolute residual with 100*tol, so it was silent exactly where the
    absolute stop had failed -- a residual that was never reduced but sat
    below 1e-3 because b itself did (2026-09-25b audit, findings 13 and
    14) -- and it named the MPS-truncation floor as the cause when the
    early exits had fired on an untruncated solve.

    This is not a cosmetic nicety. Whenever the MPS truncation actually
    binds -- `cvm_maxm` below the bond dimension the correction vector
    needs -- the recurrence stops improving, and the returned best iterate
    can be far from converged. Measured on a 14-site Heisenberg chain
    against an exact ED correction vector with the residual-keyed exits
    this module used before, the returned spectrum was wrong by 1.3e-1
    (against peak values of ~1.5e-1) at cvm_maxm = 10, 20 and 40 alike,
    at eta*<Sz Sz>/pi, the value of that loop's initial guess. Before
    this warning existed, that came back looking like an ordinary answer.
    """
    bad = [k for k,res in enumerate(ress) if res>factor*tol*bnorm]
    if not bad: return
    worst = max(bad,key=lambda k: ress[k])
    import warnings
    warnings.warn(
        "CVM: the correction vector did not converge (relative residual "
        "%.3g at omega=%.4g, requested %.3g; %d of %d frequencies are "
        "unconverged), and the returned spectrum "
        "can be off by up to about that fraction of its peak scale. If "
        "cvm_maxm is below the bond dimension the correction vector needs, "
        "the MPS truncation floors the solve: raise cvm_maxm, or, on "
        "itensor_version='python' and 3 without a conserved sector, take "
        "the direct sweeps (chain.cvm_solver='direct', the default), which "
        "truncate inside the solve and estimate their error. If the "
        "residual was still falling, raise cvm_nit or cvm_patience."
        %(ress[worst]/bnorm,es[worst],tol,len(bad),len(ress)),
        RuntimeWarning,stacklevel=3)




# submode="CVMimag": the resolvent at CONTINUATION_POINTS frequencies
# CONTINUATION_HEIGHT*delta above the real axis, continued down to delta
# by a Pade fit. The continuation amplifies the error of its inputs by
# many orders of magnitude: inputs solved to 1e-5 (BiCGSTAB at cvm_tol)
# gave curves 0.38 to 0.61 of the peak off ED on 6 sites, inputs solved
# to about 1e-12 give the floor of the exact inputs. CONTINUATION_TOL is
# the relative tolerance of each input. The curve has two certificates,
# both in units of its peak and warned above CONTINUATION_SPREAD: the
# leave-one-out spread of the fit, which sees noisy inputs, and the bias,
# the distance to the continuation through the main grid together with a
# second grid of CONTINUATION_POINTS points CHECK_HEIGHT*delta above the
# axis. The spread cannot see the bias of a grid far from the axis: with
# exact inputs, an 8-site Heisenberg chain at delta=0.1 is 0.16 of the
# peak off with a spread of 0.013. The second grid doubles the solves.
CONTINUATION_POINTS = 20
CONTINUATION_HEIGHT = 40.
CHECK_HEIGHT = 20.
CONTINUATION_TOL = 1e-10
CONTINUATION_SPREAD = 0.1




def dynamical_correlator_analytic_continuation(self,name=None,
        delta=1e-1,es=np.linspace(0.,5.0,300),i=0,j=0,info=False):
    """
    The dynamical correlator by analytic continuation: the resolvent
    P_AB(z) = <GS|A (z+E0-H)^-1 B|GS> at CONTINUATION_POINTS points
    z = x + i*CONTINUATION_HEIGHT*delta, x on the range of es, continued
    to w + i*delta by a Pade fit (padetk). The result is the house density
    of dynamics.py for any pair, by the algebra of the real-time routes
    (timedependent.lehmann_density_from_one_sided): with
    F[(A,B)] = i*P_AB(w+i*delta)/pi,

        C_AB = ( F[(A,B)] + conj(F[(B^dagger,A^dagger)]) ) / 2,

    which is -Im P_AB/pi for a proven adjoint pair (one set of solves) and
    takes a second set of solves for any other pair. The array is complex.
    It used to continue P of the pair (B^dagger,A^dagger) and return
    -Im of it for every pair, 0.40 of the peak off for (C0,Cdag2) on a
    6-site fermion chain with complex hoppings.

    The inputs are the direct sweeps of CVM_explicit
    (session.resolvent_correlator: B|GS> applied exactly, bond dimension
    cvm_maxm, stop at a relative change of a tenth of CONTINUATION_TOL) on
    "python" and v3 (in a conserved sector on a copy without it, for a
    Hermitian H), and applyinverse with
    delta=CONTINUATION_TOL elsewhere. A BiCGSTAB solve there warns, since
    its inputs are not accurate enough for the continuation.

    The continuation is ill conditioned, and it has two certificates,
    in units of the peak of the curve. The spread is how much the curve
    moves when one of the points is left out of the fit (the median over
    the points); it sees noisy inputs. The bias is the distance to the
    continuation through the main grid and a second grid of
    CONTINUATION_POINTS points at Im z = CHECK_HEIGHT*delta, which costs
    one more solve per point; it sees the bias of a grid far from the
    axis, which the spread does not. The call warns when either is above
    CONTINUATION_SPREAD. The returned curve is the one of the main grid.
    A NaN or an infinity in the curve makes both read NaN, and warns.

    Neither sees a correction vector truncated by cvm_maxm, which biases
    both grids alike. The third certificate is that of the sweeps:
    "estimated_error", 100 times the discarded weight of the last sweep,
    with the rule of CVM_explicit, a warning naming cvm_maxm when it is
    above cvm_weight_tol at any input point.

    es must span a range (max(es) > min(es)): on a single frequency the
    points of the fit coincide, and the call raises ValueError before any
    solve.

    info=True returns a dict as a third element: "spread", "bias",
    "truncation" (the largest "estimated_error", None on applyinverse),
    "cvm_maxm", "cvm_weight_tol", "solves_per_point" (per point of the
    main grid), "solves" (all of them), "route", "solver" (that of
    applyinverse, None on the sweeps), and per input point,
    main grids first, "z", "change" and "estimated_error" of the sweeps
    (None on applyinverse).
    """
    from . import timedependent
    from .multioperatortk import canonical
    from . import cvmexplicit
    check_delta(delta)
    es = check_continuation_grid(es)
    tol = cvmexplicit.weight_tolerance(self)
    pair = [symbolic(x) for x in operatornames.str2MO(self,name,i=i,j=j)]
    wf = self.get_gs() # the chain's state
    e0 = self.gs_energy()
    xr = np.linspace(np.min(es),np.max(es),CONTINUATION_POINTS)
    xz = xr + CONTINUATION_HEIGHT*delta*1j
    xc = xr + CHECK_HEIGHT*delta*1j # the second grid, for the bias
    xall = np.concatenate([xz,xc]) # main grid first, a fixed order
    w = es + 1j*delta
    rep = dict(z=[],change=[],estimated_error=[],route=None,solver=None)
    from .padetk import bruteforcepade as pade
    def at_w(zs,vals):
        if not np.any(vals): return np.zeros(len(w),dtype=complex)
        p = pade.fit(zs,vals)
        return np.array([p(x) for x in w])
    def continuation(vals,vc):
        """the Pade continuation at w: from the main grid, from the main
        grid with each point left out, and from both grids"""
        loo = []
        for k in range(len(xz)):
            m = np.ones(len(xz),dtype=bool); m[k] = False
            loo.append(at_w(xz[m],vals[m]))
        both = at_w(xall,np.concatenate([vals,vc]))
        return at_w(xz,vals),loo,both
    # every main grid is solved before any second grid, so the inputs of
    # the returned curve are those of a call without the check
    inputs = lambda X,Y,x: _continuation_inputs(self,X,Y,wf,e0+x,rep)
    A,B = pair[0],pair[1]
    if timedependent._pair_is_self_adjoint(pair):
        vals = inputs(A,B,xz)
        p,loo,pb = continuation(vals,inputs(A,B,xc))
        density = lambda q: -q.imag/np.pi + 0.0j
        out = density(p)
        others = [density(q) for q in loo]
        check = density(pb)
        nsolve = 1
    else: # (F[(A,B)] + conj(F[(B^dagger,A^dagger)]))/2, F = i P/pi
        Bd,Ad = timedependent._adjoint_pair(pair)
        v1,v2 = inputs(A,B,xz),inputs(Bd,Ad,xz)
        p1,loo1,pb1 = continuation(v1,inputs(A,B,xc))
        p2,loo2,pb2 = continuation(v2,inputs(Bd,Ad,xc))
        density = lambda q1,q2: 0.5j*(q1-np.conj(q2))/np.pi
        out = density(p1,p2)
        others = [density(q,p2) for q in loo1]+[density(p1,q) for q in loo2]
        check = density(pb1,pb2)
        nsolve = 2
    # The spread: the median over the points of how far the curve moves
    # when that point is left out of the fit, in units of its peak. The
    # median and not the largest, since one left-out point can put a
    # spurious pole of the fit next to the axis. It sees noisy inputs but
    # not the bias of the grid: with exact inputs on an 8-site Heisenberg
    # chain at delta=0.1 the curve is 0.16 of the peak off with a spread
    # of 0.013. The bias: the largest distance to the continuation through
    # both grids, which differs from the returned one in the height of its
    # lowest points and in its number of points. Against the exact Lehmann
    # sum, on 140 runs of the sweeps on "python" and v3 (Heisenberg and
    # interacting fermions, 6 to 8 sites, delta 0.05 and 0.1), it was
    # above 0.1 on every one of the 77 curves more than 0.1 off (0.101 to
    # 2.8, 0.3 to 6 times the error) and below it on 61 of the 63 others
    # (0.101 on a curve 0.092 off, 0.27 on one 0.072 off); on 6 sites it
    # equals the error to about 1e-3. The continuation of the second grid
    # alone missed curves where the main grid lacks the points for the
    # poles (2 of 83 on perturbed exact inputs), and the lower half of the
    # main grid, at no cost, read 0.02 on a curve 0.155 off.
    # A curve that is not finite (a NaN or an infinity of the fit) has no
    # certificate: both read NaN, which the warning below takes as above
    # the threshold, and never 0.0, the value of a clean fit.
    peak = np.max(np.abs(out))
    spread,bias = 0.0,0.0
    if not np.isfinite(peak): spread,bias = np.nan,np.nan
    elif peak>0.0:
        spread = float(np.median([np.max(np.abs(q-out)) for q in others]))
        spread /= peak
        bias = float(np.max(np.abs(check-out)))/peak
    if not (spread<=CONTINUATION_SPREAD and bias<=CONTINUATION_SPREAD):
        import warnings
        warnings.warn(
            "CVMimag: the analytic continuation is ill conditioned here: "
            "the continuation through a second grid of %d points %g delta "
            "above the axis is %.2g of the peak away from the returned "
            "curve, and leaving one of the %d points of the fit out moves "
            "it by %.2g (the median over the points), against %g. The "
            "returned curve can be off by about the larger of the two; "
            "submode='CVM_explicit' solves the resolvent at each frequency "
            "instead" % (CONTINUATION_POINTS,CHECK_HEIGHT,bias,
                         CONTINUATION_POINTS,spread,CONTINUATION_SPREAD),
            RuntimeWarning,stacklevel=3)
    # The third certificate: the truncation of the inputs by cvm_maxm, by
    # the rule of CVM_explicit. Truncation biases both grids the same way,
    # so the spread and the bias do not see it: on a 10-site XXZ chain
    # (Jz=2, (Sz0,Sz0), delta=0.2) cvm_maxm=4 gave inputs with an estimate
    # of 0.56 and a curve 0.23 of the peak off ED, with spread 0.009 and
    # bias 0.05, against 0.16 off untruncated (estimate 2e-10).
    est = rep["estimated_error"]
    known = [e for e in est if e is not None]
    truncation = max(known) if known else None
    maxm = correction_vector_maxm(self)
    bad = cvmexplicit.truncated(est,tol)
    if bad:
        import warnings
        warnings.warn(
            "CVMimag: the estimated relative error of the resolvent values "
            "it continues, from the bond dimension of the correction vector "
            "(100 times the discarded weight of the last sweep), is above "
            "cvm_weight_tol=%g at %d of %d points, up to %.2g. Truncation "
            "biases both grids alike, so the spread and the bias do not "
            "see it; raise chain.cvm_maxm (now %d). The curve is returned "
            "uncertified." % (tol,len(bad),len(est),truncation,maxm),
            RuntimeWarning,stacklevel=3)
    if info:
        rep["truncation"] = truncation
        rep["cvm_maxm"] = maxm
        rep["cvm_weight_tol"] = tol
        rep["spread"] = spread
        rep["bias"] = bias
        rep["solves_per_point"] = nsolve
        rep["solves"] = 2*nsolve*CONTINUATION_POINTS
        rep["tol"] = CONTINUATION_TOL
        return es,out,rep
    return es,out


def _continuation_inputs(self,X,Y,wf,zs,rep):
    """P_XY(z) = <GS|X (z-H)^-1 Y|GS> at the absolute frequencies zs:
    the direct sweeps where cvmexplicit.applies, applyinverse otherwise.
    Appends the certificate of each point to rep."""
    from . import cvmexplicit
    from .multioperatortk import canonical
    direct,_ = cvmexplicit.applies(self,X,Y)
    if direct:
        from .pyitensor.resolvent import DISCARDED_FACTOR
        hermitian = bool(self.is_hermitian(self.hamiltonian))
        from .mpsalgebra import handle_of, session_of, terms_of
        terms_x = None if canonical.is_dagger_pair(X,Y) else \
                terms_of(self,X.get_dagger())
        recs = cvmexplicit.resolvent_records(self,
                terms_of(self,symbolic(self.hamiltonian)),terms_of(self,Y),
                terms_x,handle_of(wf),zs,
                correction_vector_maxm(self),inverse_nsweeps(self),
                CONTINUATION_TOL,hermitian,"complex")
        from .pyitensor.gse import warn_session_rejections
        warn_session_rejections(session_of(self),"CVMimag") # see cvmexplicit
        rep["route"] = "sweeps"
        for z,r in zip(zs,recs):
            rep["z"].append(complex(z))
            rep["change"].append(r["change"])
            rep["estimated_error"].append(DISCARDED_FACTOR*(
                    r["discarded"][-1] if r["discarded"] else 0.0))
        return np.array([r["G"] for r in recs],dtype=complex)
    from .mpsalgebra import resolve_inverse_solver
    wx = X.get_dagger()*wf # X^dagger|GS>, whose conjugate is <GS|X
    wy = Y*wf
    vals = []
    for z in zs:
        op = -symbolic(self.hamiltonian)+complex(z)
        solver = resolve_inverse_solver(self,op)
        if solver=="bicgstab" and rep["solver"]!=solver: # once per call
            _warn_bicgstab_continuation(self)
        rep["solver"] = solver
        vals.append(wx.dot(self.applyinverse(op,wy,delta=CONTINUATION_TOL)))
        rep["z"].append(complex(z))
        rep["change"].append(None)
        rep["estimated_error"].append(None)
    rep["route"] = "applyinverse"
    return np.array(vals,dtype=complex)


def _warn_bicgstab_continuation(self):
    import warnings
    warnings.warn(
        "CVMimag: the resolvent values of the continuation come from "
        "BiCGSTAB here (%s), whose solves are not accurate enough for it: "
        "on 6 sites they gave curves 0.4 to 0.6 of the peak off. Clear the "
        "sector, set inverse_solver='sweep' where the backend has it, or "
        "take submode='CVM_explicit'" % (
            "conserved sector %s" % (self.conserved_sector,)
            if getattr(self,"conserved_sector",None) else
            "itensor_version=%r, inverse_solver=%r" % (
                self.itensor_version,getattr(self,"inverse_solver",None))),
        RuntimeWarning,stacklevel=5)



from .nonhermitian.dynamics import dynamical_correlator_cvm_explicit

#def dynamical_correlator_cvm_explicit(self,name=None,
#        delta=1e-1,es=np.linspace(0.,5.0,300)):
#    """
#    Compute the dynamical correlator using analytic continuation
#    """
#    ### So far this just works for onsite correlators
#    A,B = name[0],name[1]
#    if not self.is_zero_operator(A.get_dagger()-B): 
#        print("Only implemented for A^\dagger=B")
#        raise
#    wf = self.get_gs() # get the ground state
#    wfa = A.get_dagger()*wf # apply A to the GS
#    wfb = B*wf # apply B to the GS
#    e0 = self.gs_energy() # ground state energy
#    Hp = self.hamiltonian - e0
#    def f(e,delta): # function to compute
#        wfi = self.applyinverse(-self.hamiltonian+(e0+e+1j*delta),wfa)
#        return wfb.dot(wfi) # return result
#    from .analyticcontinuation import imag2real
#    outz = np.array([f(z,delta) - f(z,-delta) for z in es]) # complex axis
#    return es,1j*outz/np.pi





