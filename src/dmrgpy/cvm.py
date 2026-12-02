import contextlib
import numpy as np
from . import operatornames
from . import multioperator

def dynamical_correlator(self,es=np.linspace(0.,10.0,100),
        delta=1e-1,name="XX",i=0,j=0,info=False):
    """
    Compute the dynamical correlator using CVM method in DMRG.

    Everything that does not depend on the frequency is hoisted out of
    the loop over es (operator resolution, the ground state, and the
    right-hand side b = -eta*B|GS>, which cvm_correction_vector's linear
    system shares across all frequencies). Each frequency point is
    solved independently from the same cold start -- warm-starting a
    point's CG from the previous point's correction vector was tried and
    measured to be actively harmful (on a 12-site Heisenberg chain it
    left several points stagnating at a ~100x worse residual than the
    cold start reached, shifting the correlator by ~50%), so it is
    deliberately not done.

    info=True also returns a dict as a third element: for the global CG
    the iterations and the residual per frequency, for
    cvm_solver="variational" the operator check, the local solves, those
    at the cap and those with negative curvature, W per sweep, the cost,
    and the certificate "truncation_loss" with "b_norm_lost" (see
    dynamical_correlator_ddmrg).
    """
    AB = operatornames.str2MO(self,name,i=i,j=j) # resolve operators once
    A,B = AB[0],AB[1]
    if _use_ddmrg(self,A,B): # variational solver (python, v3, julia_live)
        return dynamical_correlator_ddmrg(self,A,B,es=es,delta=delta,
                                          info=info)
    wf0 = self.get_gs() # computes or returns the cached GS; also sets self.e0
    # sweep parameters used both by B*wf0 below and by every CG solve
    with _cvm_sweep_params(self):
        b = (-delta)*(B*wf0) # -eta*B|GS>, identical for every frequency
        out = [] # empty list
        nits,ress = [],[]
        for e in es: # loop over energies
            o,_,nit,res = cvm_correction_vector(self,A,B,e,delta,
                    tol=self.cvm_tol,max_it=int(self.cvm_nit),b=b)
            print("CVM in E = ",e," iterations = ",nit," residual = ",res)
            out.append(o) # store
            nits.append(nit); ress.append(res)
    out = np.array(out)
#    from .inference import points2function
#    (es,out) = points2function(es,out)
    if info:
        return (es,out,dict(solver="cg",iterations=nits,residual=ress,
                            tol=self.cvm_tol))
    return (es,out) # return result




def _use_ddmrg(self,A,B):
    """Whether to route this correlator through the variational
    (Jeckelmann DDMRG) solver instead of the global conjugate gradient.

    Three conditions, all necessary:

    * `self.cvm_solver == "variational"` -- opt-in, so the default path
      stays byte-identical on every backend (see manybodychain.py).
    * `itensor_version in ("python", 3)` -- the two backends that have
      the two-site sweep (`pyitensor/ddmrg.py`, `Chain::ddmrg_correction_vector`
      in `mpscpp3/chain_session.h`); v2 and julia_live use the CG.
    * A == B^dagger -- the variational principle needs a real quadratic
      form bounded below, i.e. the same operator on both sides. A general
      off-diagonal <GS|A (z-H)^-1 B|GS> has no such functional, so it
      falls back to CG rather than silently minimizing the wrong thing.
    """
    if getattr(self,"cvm_solver","cg")!="variational": return False
    if self.itensor_version not in ("python",3,"julia_live"): return False
    # Unlike the CG path below, which only ever *applies* A and B (so the
    # already-built operators toMPO() returns work there unchanged), this
    # solver hands their symbolic term lists to ddmrg_correction_vector.
    # Checked here rather than in dynamical_correlator_ddmrg because the
    # A==B^dagger test just below already needs operator algebra a
    # StaticOperator does not have (operator_norm calls .simplify()).
    operatornames.require_symbolic(A,"cvm_solver='variational'")
    operatornames.require_symbolic(B,"cvm_solver='variational'")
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
    "converged" (no solve of the last sweep at the cap and the truncation
    loss at most cvm_weight_tol). A truncation loss above cvm_weight_tol
    warns naming cvm_maxm. On julia_live the entries the backend does not
    report are None.
    """
    # experimental while its row of the capability table says so
    from . import capabilities
    capabilities.warn_experimental("dynamical.cvm_variational",
                                   what="cvm_solver=\"variational\"")
    wf0 = self.get_gs() # ensure the ground state (and self.e0) exist
    keys = ("operator_check","W","solves","solves_at_cap",
            "negative_curvature","min_curvature",
            "solves_at_cap_last_sweep","max_residual",
            "matvecs","seconds","truncation_loss","b_norm_lost",
            "converged")
    if self.itensor_version=="julia_live": # no session: ddmrg.jl
        # No _cvm_sweep_params here: on julia_live it sets self.maxm, which
        # is part of the solved state's solver key, so any get_gs() inside
        # would re-solve at cvm_maxm and overwrite wf0/e0. Nothing in this
        # route reads self.maxm (cvm_maxm, cutoff and mpomaxm go to
        # ddmrg.jl explicitly), so the state is taken once, here.
        from .mpsjulialive import ddmrg as ddmrgjl
        es,out = ddmrgjl.dynamical_correlator_ddmrg(self,A,B,es,delta,
                                                    wf0=wf0,e0=self.e0)
        _check_ddmrg_values(B,wf0,delta,es,out)
        if info:
            rep = {k:[None]*len(es) for k in keys}
            rep["omega"] = list(np.asarray(es)); rep["backend"] = "julia_live"
            return (es,out,rep)
        return (es,out)
    out,x = [],None
    rep = {k:[] for k in keys}
    nmax = int(self.cvm_local_maxiter)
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
            rep["converged"].append(last["at_cap"]==0 and
                                    loss<=float(self.cvm_weight_tol))
    _check_ddmrg_values(B,wf0,delta,es,np.array(out))
    _warn_ddmrg_cap(es,rep,nmax)
    _warn_ddmrg_truncation(self,es,rep)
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
    building the chain also raises it for every CVM route"""
    m = self.cvm_maxm
    return int(self.maxm if m is None else m)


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
    else:
        self._session.set_sweep_params(cmaxm,self.nsweeps,self.cutoff,self.noise)
        self._session.set_verbose(self.verbose)
        self._session.set_mpomaxm(max(cmaxm,self.mpomaxm))
    try:
        yield
    finally:
        if self.itensor_version=="julia_live":
            self.maxm = maxm0










def cvm_correction_vector(self,A,B,omega,eta,tol=1e-5,max_it=1000,
        b=None):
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
    ||b|| is what tol is compared with. Implemented purely with
    already-exposed Python primitives (self.toMPO()/StaticOperator for a
    build-once/apply-many MPO, MPS +/-/scalar-* and .dot() for the rest),
    so no new C++/pybind11 bindings and no recompilation are needed to
    tune this further -- unlike the KPM/TDVP paths, which run their inner
    loop in C++.
    """
    wf0 = self.get_gs() # ground state (cheap/cached; also sets self.e0)
    with _cvm_sweep_params(self):
        # (H-omega-E0) as an MPO, rebuilt per omega: measured at ~1 ms, i.e.
        # negligible next to a single CG iteration (~2 MPO applications,
        # ~0.03-0.1 s at 12-20 sites). Applying the shift at MPS level
        # instead (HmE0*v - omega*v, one shared MPO) was benchmarked ~2x
        # SLOWER per application (extra truncated sums), so don't "optimize"
        # this line by hoisting it out of the frequency loop.
        Hshift = self.toMPO(self.hamiltonian-(self.e0+omega))
        def applyA(v): return Hshift*(Hshift*v) + (eta*eta)*v # (H-omega-E0)^2+eta^2
        if b is None: b = (-eta)*(B*wf0) # -eta*B|GS>
        bnorm = np.sqrt(abs(b.dot(b).real)) # ||b||, the scale of every residual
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
        # Tunable as self.cvm_patience / self.cvm_blowup (manybodychain.py).
        patience = int(getattr(self,'cvm_patience',50))
        blowup = float(getattr(self,'cvm_blowup',100.0))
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
        _warn_if_unconverged(self,omega,best_res,tol,bnorm)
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


_UNCONVERGED_WARNED = set()

def _warn_if_unconverged(self,omega,best_res,tol,bnorm,factor=100.):
    """Say so, loudly, when the solve stopped far short of `tol`.

    Relative to ||b||, as the stopping rule is: best_res/||b|| is also a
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

    Warned once per (chain, tolerance) rather than per frequency, so a
    300-point sweep does not print 300 identical paragraphs.
    """
    if not (best_res>factor*tol*bnorm): return
    key = (id(self),float(tol))
    if key in _UNCONVERGED_WARNED: return
    _UNCONVERGED_WARNED.add(key)
    import warnings
    warnings.warn(
        "CVM: the correction vector did not converge (relative residual "
        "%.3g at omega=%.4g, requested %.3g), and the returned spectrum "
        "can be off by up to about that fraction of its peak scale. If "
        "cvm_maxm is below the bond dimension the correction vector needs, "
        "the MPS truncation floors the solve: raise cvm_maxm, or -- on "
        "itensor_version='python', 3 or 'julia_live' with a diagonal "
        "correlator -- set "
        "chain.cvm_solver='variational' to use the variational (Jeckelmann "
        "DDMRG) solver instead, which truncates inside the ansatz (see "
        "src/dmrgpy/pyitensor/ddmrg.py). If the residual was still falling, "
        "raise cvm_nit or cvm_patience."%(best_res/bnorm,omega,tol),
        RuntimeWarning,stacklevel=3)




def dynamical_correlator_analytic_continuation(self,name=None,
        delta=1e-1,es=np.linspace(0.,5.0,300)):
    """
    Compute the dynamical correlator using analytic continuation
    """
    A,B = name[0],name[1]
    wf = self.get_gs() # get the ground state
    wfa = A.get_dagger()*wf # apply A to the GS
    wfb = B*wf # apply B to the GS
    e0 = self.gs_energy() # ground state energy
    Hp = self.hamiltonian - e0
    def f(e): # function to compute
        wfi = self.applyinverse(-self.hamiltonian+(e0+e),wfa)
        return wfb.dot(wfi) # return result
#    return es,-np.array([f(e+1j*delta*10) for e in es]).imag*2/np.pi # brute force
    from .analyticcontinuation import imag2real
    xz = es*1j
    xz = np.linspace(delta*10,10.,100)*1j
    xz = np.concatenate([-xz,xz])
    xz = np.linspace(min(es),max(es),20) + delta*40*1j
#    xz = [np.random.random()-.5+1j*np.random.random()+0.5j for i in range(40)]
#    xz = 40.*np.array(xz)
    outz = np.array([f(z) for z in xz]) # complex axis
    esz,out = imag2real(xz,outz,x=es+1j*delta)
    # -Im G/pi, the Lehmann density of dynamics.py's convention; this was
    # -2 Im G/pi, twice the weight of every other route, unnoticed while
    # dmrgpy.padetk was missing and the route could not run (2026-10-23)
    out = -out.imag/np.pi
    return es,out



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





