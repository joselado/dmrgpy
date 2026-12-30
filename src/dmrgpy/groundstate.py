from contextlib import contextmanager
from . import mps
import warnings
import numpy as np


def best_gs(sc,n=1,**kwargs):
    """Compute many ground states, and retain only the best one.

    Every other keyword goes to each of the n gs_energy() calls, which reads
    it (maxde=, reconverge=, ...) or raises TypeError on it, as
    get_gs(best=False) does: get_gs(best=True, **kwargs) used to hand them
    to this function, which took none, so any keyword next to best=True
    raised "best_gs() got an unexpected keyword argument" (2026-09-25
    record, "Left open"). wf0= is refused by name: the n solves each start
    from the backend's own state, which is what makes the lowest of them
    worth keeping, and n solves from one given state are one solve.

    On a non-Hermitian Hamiltonian the best solve is the one of smallest
    real part among those whose pair is certified (among all of them when
    none is), and the chain keeps that solve as a whole: its left state and
    its certificate belong to its right state."""
    if kwargs.get("wf0") is not None:
        raise TypeError("get_gs(best=True) keeps the lowest of n solves, "
                "each from the backend's own starting state, so it takes "
                "no wf0=; call get_gs(wf0=...) without best=True to start "
                "from a given state")
    kwargs.pop("wf0",None)
    hermitian = sc.is_hermitian(sc.hamiltonian)
    best = None # rank of the best solve
    wf0 = None
    for i in range(n): # loop
        sc.computed_gs = False # initialize
        # a state set before, or carried over as a warm start, is not one
        # of the n solves: the first of them would take or sweep it
        sc._gs_injected = None
        sc._gs_warm = None
        # force a fresh session solve: with the Hamiltonian unchanged the
        # send-cache in gs_energy_single would otherwise return the
        # previous iteration's cached energy instead of re-running DMRG
        sc._session_ham_cache = None
        # ...and from a fresh random MPS: the session kept its own state, so
        # every solve after the first was warm-started from the previous
        # one's answer, and on "python" the n solves were the same solve
        session = getattr(sc,"_session",None)
        if session is not None and hasattr(session,"clear_wavefunction"):
            session.clear_wavefunction()
        e0 = sc.gs_energy(**kwargs) # ground state energy
        rank = (not hermitian and
                getattr(sc,"_gs_unconverged",None) is not None,
                float(np.real(e0)))
        if best is None or rank<best: # it improves on the best so far
            best = rank
            wf0 = sc.wf0
            if hermitian: solve = held_state(sc)
            else: solve = {k:getattr(sc,k,None) for k in _NH_SOLVE}
    if wf0 is None: return # no solve was asked for
    # the state with the energy, the certificate and the warnings of its solve.
    # Do not call a public setter: the state is no state of the caller, whose
    # correlators then drop dex= (2026-12-27 hole hunt, finding 19)
    if hermitian: hold_state(sc,solve)
    else:
        for k in _NH_SOLVE: setattr(sc,k,solve[k])
        sc.computed_gs = True


# what a non-Hermitian solve leaves on the chain (nhdmrg.store_nh_pair and
# the certificate of the pair), kept together by best_gs()
_NH_SOLVE = ("wf0","e0","nh_left_wf","_nh_left_for","_gs_unconverged",
        "_gs_solver_key","_nh_last_residual","_nh_last_backward",
        "_nh_last_truncated","_nh_filter_info")

def ramp_key(self):
    """The bond-ramp settings, as part of gs_energy_single()'s send-cache
    key: the session caches its own energy across a skipped Hamiltonian
    re-send, so a user changing the ramp between two bare gs_energy()
    calls must get a fresh solve rather than the energy computed under the
    old schedule -- exactly the same reasoning as for
    maxm/nsweeps/cutoff/noise there."""
    return (self.bond_ramp,self.bond_ramp_start,self.bond_ramp_fraction,
            self.bond_ramp_noise_decay)


DMRG_METHODS = ("TWO_SITE","CBE")
CBE_BACKENDS = ("python",3,"julia_live") # dmrg_method="CBE"
TDVP_CBE_BACKENDS = ("python",3,"julia_live") # tevol_method="TDVP_CBE"


def check_dmrg_method(self):
    """Validate self.dmrg_method and self.cbe_delta, and refuse "CBE" on a
    backend that does not implement it.

    "CBE" (one-site DMRG with controlled bond expansion) exists on
    itensor_version="python" (pyitensor/cbe.py), 3 (mpscpp3/cbe.h,
    dense indices only, see _sector_method for a sector) and julia_live
    (mpsjulialive/cbe.jl). v2 has no such solver, and quietly running their two-site DMRG, or the
    ED fallback of a missing extension, would answer a different question
    than the one asked (docs/development.md 4.10), so the request raises
    there. Called by Many_Body_Chain.gs_energy()/
    get_gs() before the mode is resolved, and again by gs_energy() here."""
    method = getattr(self,"dmrg_method","TWO_SITE")
    if method not in DMRG_METHODS:
        raise ValueError("Unrecognized dmrg_method "+repr(method)
                +"; expected "+", ".join(repr(m) for m in DMRG_METHODS))
    delta = getattr(self,"cbe_delta",0.1)
    if not (isinstance(delta,(int,float)) and delta>=0):
        raise ValueError("cbe_delta must be a number >= 0, got %r"%(delta,))
    if method=="CBE" and self.itensor_version not in CBE_BACKENDS:
        raise NotImplementedError(
            "dmrg_method='CBE' (one-site DMRG with controlled bond "
            "expansion) is implemented on itensor_version=\"python\", 3 and "
            "\"julia_live\" only, and this chain uses itensor_version=%r. "
            "Switch the chain with setup_python() or setup_cpp(version=3), "
            "or set "
            "dmrg_method=\"TWO_SITE\"."
            %(self.itensor_version,))
    if method=="CBE": require_cbe_session(self,"dmrg_method='CBE'")


def require_cbe_session(self,what):
    """Refuse CBE on itensor_version=3 when the compiled extension cannot
    run it: missing (get_mode would fall back to ED, which answers a
    different question), or built before mpscpp3/cbe.h existed."""
    if self.itensor_version!=3: return
    from . import cppext
    if not cppext.available(3):
        raise NotImplementedError(
            "%s on itensor_version=3 needs the compiled v3 extension, which "
            "is not available here; run install.py, or use "
            "itensor_version=\"python\"."%(what,))
    session = getattr(self,"_session",None)
    if session is not None and not hasattr(session,"set_dmrg_method"):
        raise NotImplementedError(
            "%s: the compiled v3 extension predates controlled bond "
            "expansion; rebuild it (make pybind in src/dmrgpy/mpscpp3)."
            %(what,))


def warn_two_site(self,where,solver="two-site DMRG runs"):
    """Say that a solve runs without controlled bond expansion under
    dmrg_method="CBE" (excited states, the generalized and the non-Hermitian
    eigenproblem)."""
    if getattr(self,"dmrg_method","TWO_SITE")=="CBE":
        warnings.warn("%s has no version with controlled bond expansion "
            "(dmrg_method=\"CBE\"): %s" % (where,solver),
            RuntimeWarning,stacklevel=4)


def method_key(self):
    """The ground-state solver, as part of the send-cache key and of
    solver_key(): a change of dmrg_method, cbe_delta or nh_gs_method
    between two bare gs_energy() calls must give a fresh solve, as for
    ramp_key()."""
    return (getattr(self,"dmrg_method","TWO_SITE"),
            getattr(self,"cbe_delta",0.1),
            getattr(self,"nh_gs_method","imaginary_time"))


def sector_key(self):
    """The conserved sector, as part of gs_energy_single()'s send-cache key:
    the session caches its own energy across a skipped Hamiltonian re-send,
    so a user changing sector between two bare gs_energy() calls must get a
    fresh solve rather than the previous sector's energy. Same reasoning as
    ramp_key() above (set_conserved_sector() also calls restart(), which
    clears the cache outright -- this keeps the key honest regardless)."""
    sector = getattr(self,"conserved_sector",None)
    return None if not sector else tuple(sorted(sector.items()))


def solver_key(self):
    """The solver parameters a stored ground state was computed under.

    Same fields as gs_energy_single()'s own send-cache key, minus the
    Hamiltonian itself: changing that goes through set_hamiltonian(),
    which resets computed_gs outright, restart=False included (it used to
    keep computed_gs, so every read but the public correlator answered for
    the old Hamiltonian, 2026-09-24c audit, finding 5). Used by gs_is_current() below to
    decide whether a cached self.e0/self.wf0 still answers the question
    being asked."""
    return (self.maxm,self.nsweeps,self.cutoff,self.noise,
            max(self.maxm,self.mpomaxm),ramp_key(self),sector_key(self),
            method_key(self))


def gs_is_current(self):
    """True if the stored ground state may be returned as-is.

    computed_gs alone is not enough: gs_energy()/get_gs() used to short-
    circuit on it, which returned before gs_energy_single() -- and hence
    before its send-cache, which does key on maxm/nsweeps/cutoff/noise/
    ramp/sector -- was ever entered. The textbook convergence check

        for m in [10,20,40]: sc.maxm = m; print(sc.gs_energy())

    therefore printed the m=10 energy three times, silently: no warning,
    a perfectly plausible flat curve, and (measured on a 6-site
    Heisenberg chain) an answer 5% above the true ground state. The
    fluctuation-based retry inside gs_energy_single() bumps maxm the same
    way and was equally affected. Comparing the solver parameters against
    the ones in force when the state was stored makes the short circuit
    honest while keeping a repeated call with unchanged parameters as
    cheap as it was before.

    A state the caller injected on a session backend (set_gs(),
    set_initial_wf(), set_initial_wf_guess(), see mark_injected() below)
    is never current until gs_energy_single() has taken it: that is the
    step that hands it to the DMRG session, which KPM, TD and the
    excited-state search read instead of the Python-side wf0, and that
    gives it its own energy <wf|H|wf>. Returning it before that step is
    what made every correlator measure the session's own solved state
    after a set_gs() (2026-09-24b hole hunt, findings 11 and 12).

    A state with no recorded key and no injection mark was put there with
    nothing to hand it to, by a backend with no session (a restored
    julia_live snapshot, a set_gs() on a chain that fell back to ED), and
    is returned as-is."""
    if not self.computed_gs: return False
    if pending_injection(self) is not None: return False # see above
    key = getattr(self,"_gs_solver_key",None)
    if key is None: return True # no session to hand it to, see above
    return key==solver_key(self)


# What every reader of a chain with no Hamiltonian raises, in the words of
# Many_Body_Chain.get_hamiltonian(), which uses it too
NO_HAMILTONIAN = ("this chain has no Hamiltonian yet; call set_hamiltonian() "
                  "first")


def require_hamiltonian(self):
    """Raise ValueError naming set_hamiltonian() on a chain that has none.

    Readers used to fail wherever the missing Hamiltonian was first
    touched: "'NoneType' object has no attribute 'get_dagger'" in the
    Hermiticity probe on every DMRG backend, and on mode="ED" "No active
    exception to reraise" (Spin_Chain), "'NoneType' object has no
    attribute 'op'" (the fermion chains) or 'shape'/'T' (boson and
    parafermion chains) inside the ED builders (2026-09-25b hole hunt,
    finding 6). Many_Body_Chain.is_hermitian() calls it for every DMRG
    reader, which all probe the Hamiltonian first, and
    Many_Body_Chain._ed_reader() for the ED readers."""
    if getattr(self,"hamiltonian",None) is None:
        raise ValueError(NO_HAMILTONIAN)


def warn_unconverged(self):
    """Repeat the warning of a solve that did not converge whenever its
    stored state is handed out again: the Hermitian sweep check
    (check_gs_convergence()) and NH-DMRG's residual below, both a
    RuntimeWarning, as at the solve. The NH-DMRG one was a print until
    2026-12-06 (the author's pick of 2026-12-01: an uncertified result
    warns, it never prints).

    NH-DMRG's warning is repeated whenever a stored state it did not converge
    is handed out again. It printed once, at the solve, and every later
    gs_energy(), get_gs() and vev() reused the state silently: past the
    exceptional point of a PT-symmetric chain, a relative residual of 0.1
    to 0.4 and an energy up to 0.18 from every eigenvalue (2026-10-23 hole
    hunt, leads, finding 8). Keyed to the state object, so set_gs() or a new
    solve clears it."""
    v = getattr(self,"_gs_sweeps_unconverged",None)
    if v is not None and v[0] is self.wf0: # the Hermitian sweep check
        warnings.warn("reusing the stored ground state: "+
                      _sweep_message(v[1]),_sweep_warning(v[1]),stacklevel=3)
    f = getattr(self,"_gs_frozen_wrong",None) # check_frozen_charge
    if f is not None and f[0]==getattr(self,"e0",None):
        warnings.warn("reusing the stored ground state, which leaves a "
                "frozen spin site empty or doubly occupied (weight %.3e "
                "outside one electron per site)" % f[1],
                FrozenChargeWarning,stacklevel=3)
    s = getattr(self,"_gs_sector_wrong",None) # check_sector_solve
    if s is not None and s[0] is self.wf0:
        warnings.warn("reusing the stored ground state: "+s[1],
                      RuntimeWarning,stacklevel=3)
    u = getattr(self,"_gs_unconverged",None)
    if u is None or u[0] is not self.wf0: return
    warnings.warn("reusing the stored ground state, the best attempt of "
          "an NH-DMRG solve that did not converge (relative residual "+
          str(u[1])+", tol "+str(u[2])+"); consider raising nsweeps, maxm "
          "or krylovdim and solving again",RuntimeWarning,stacklevel=3)


# The convergence check of a Hermitian ground-state solve
# (check_gs_convergence): the energy change over the last sweep, relative to
# the energy scale of H, above which the solve warns naming nsweeps.
GS_SWEEP_TOL = 1e-9
# A large diagonal term (a charge penalty, a large U) enters the energy scale
# of H and not the levels that the sweeps have to resolve, so the tolerance is
# relative to at most MOVING_SHARE times the coefficients of the terms that
# move something (sweep_tolerance). Not below SWEEP_TOL_FLOOR of the full
# scale, where the change of the energy is the rounding of the sweeps.
MOVING_SHARE = 10.0
SWEEP_TOL_FLOOR = 1e-12
# The estimate of what the truncation leaves on the energy, relative to the
# same scale, above which the solve warns naming maxm. The estimate is the
# spread of the local energies over the last sweep, what one cut costs, times
# max(1, n/TRUNCATION_SITES) for the cuts of n sites. In 281 solves (random
# chains, Kondo, J1-J2, Hubbard, 5 to 40 sites) against ED or a larger maxm,
# 87 were more than 3e-6 of the scale off: 84 of them are flagged, and
# nothing below 1e-6 is. At a local minimum the estimate can be 30 times too
# small, so 1e-5 left 2 of 12 starts of a Kondo chain 2e-4 off silent.
GS_TRUNCATION_TOL = 3e-6
TRUNCATION_SITES = 5
# The same estimate of a CBE solve takes the spread this many times. A local
# solve of CBE has (1+cbe_delta)*maxm states on a bond, and not all of those of
# two sites, so a cut costs less there and the spread is smaller: 1.0 to 3.9
# times at cbe_delta=0.1 on chains of spins, bosons, fermions and electrons,
# for the same error of the energy.
CBE_SPREAD = 3.0


class TruncatedGroundStateWarning(RuntimeWarning):
    """The bond dimension truncates the ground state enough to move its
    energy, so the solve can stop above the lowest state of that maxm."""


def coefficient_scale(MO):
    """(s, c) of a MultiOperator: s the sum of the magnitudes of the
    coefficients of its non-constant terms, which bounds the spectral
    range of its non-constant part, and c the sum of its constant terms.
    (None, None) for anything that has no terms."""
    terms = getattr(MO,"op",None)
    if terms is None: return None,None
    s,c = 0.0,0.0j
    for t in terms:
        if any(f[0]!="Id" for f in t[1:]): s += abs(complex(t[0]))
        else: c += complex(t[0])
    return s,c


def energy_scale(self,e0=None):
    """The energy scale the sweep check is relative to: the sum of the
    magnitudes of the coefficients of H, constants left out, which bounds
    its spectral range for spins 1/2 and fermions. An H set as an MPO (a
    StaticOperator) carries the same bound, propagated from the MultiOperators it was
    built from through its algebra (StaticOperator.coefficient_scale), so
    that toMPO(H) and H get one scale. Only an operator with neither
    falls back to |e0|, floored at 1e-300."""
    h = self.hamiltonian
    tot = getattr(h,"coefficient_scale",None) # a StaticOperator
    if hasattr(h,"op"): tot = coefficient_scale(h)[0]
    if tot is not None and tot>0.0: return float(tot)
    return max(abs(float(np.real(e0))) if e0 is not None else 0.0,1e-300)


# The most terms that hamiltonian_terms() writes out of the recipe of an MPO
MPO_TERMS = 20000


def hamiltonian_terms(self):
    """H as a MultiOperator, for the checks that read its terms; that of an
    MPO of toMPO() is its recipe written out, and None when a product of sums
    in it has too many terms."""
    from .multioperatortk.staticoperator import StaticOperator
    h = self.hamiltonian
    if not isinstance(h,StaticOperator): return h if hasattr(h,"op") else None
    c = getattr(self,"_mpo_terms_cache",None)
    if c is None or c[0] is not h:
        few = h.count_terms()<=MPO_TERMS
        c = (h,h.multioperator() if few else None)
        self._mpo_terms_cache = c
    return c[1]


def moving_scale(self):
    """The sum of the magnitudes of the coefficients of the terms of H that
    move something, 0 for a diagonal H and for one without terms
    (hamiltonian_terms)."""
    return _moving_sum(hamiltonian_terms(self))


def _moving_sum(h):
    from .multioperatortk.canonical import moves_nothing
    return sum(abs(complex(t[0])) for t in getattr(h,"op",None) or []
               if not moves_nothing(t[1:]))


def is_stiff(self):
    """True when the diagonal terms of H are more than MOVING_SHARE times
    those that move something: a charge penalty, a large U, a high power of a
    boson number. The levels that the sweeps have to tell apart are then a
    small part of the local spectrum, and the first sweeps of a random start
    choose between them badly. On sites of more than four levels a term
    counts with the norms of its operators, which reach 7e5 for N^4 on a boson
    site of 30 levels."""
    moving = moving_scale(self)
    if not moving>0.0: return False
    if energy_scale(self)>MOVING_SHARE*moving: return True
    from .multioperatortk.charge import chain_sites
    sites = chain_sites(self)
    if max(sites.dim(i+1) for i in range(sites.length()))<=4: return False
    norms = _term_norms(self)
    return norms is not None and bool(norms[0]>MOVING_SHARE*norms[1])


def _term_norms(self):
    """(diagonal, moving, squares): the sums of the norms of the diagonal terms
    of H and of those that move something, constants left out, each a bound on
    its part of H, and the sum of the squares of all of them. None when a name
    is not one of the site."""
    from .multioperatortk.canonical import moves_nothing
    from .multioperatortk.charge import chain_sites
    sites = chain_sites(self)
    norms,out = {},[0.0,0.0,0.0]
    try:
        for t in hamiltonian_terms(self).op:
            w = abs(complex(t[0]))
            for name,i in t[1:]:
                if name[0]=="C": name = "A"+name[1:] # without its string
                key = (sites.site_type(int(i)+1),name)
                if key not in norms:
                    norms[key] = float(np.linalg.norm(key[0].matrix(name),2))
                w *= norms[key]
            if not moves_nothing(t[1:]): out[1] += w
            elif any(f[0]!="Id" for f in t[1:]): out[0] += w
            else: continue
            out[2] += w*w
    except (KeyError,IndexError,ValueError,NotImplementedError): return None
    return out


def sweep_tolerance(self,scale):
    """The tolerance of the sweep check, relative to scale = energy_scale():
    GS_SWEEP_TOL, or less where the diagonal terms of H are more than
    MOVING_SHARE times those that move something. With couplings of order 1
    and a penalty P*(Sz_tot-m)^2 on 8 sites, 1e-9 of the scale is 6e-5 at
    P=1e3: v3 ended a gap (0.25) above the ground state while its energy
    still moved by 5e-5 per sweep, and said nothing. An H that is diagonal
    keeps GS_SWEEP_TOL."""
    moving = moving_scale(self)
    if not moving>0.0: return GS_SWEEP_TOL
    return min(GS_SWEEP_TOL,max(GS_SWEEP_TOL*MOVING_SHARE*moving/scale,
                                SWEEP_TOL_FLOOR))


def sweep_certificate(self,record,e0=None):
    """The certificate of a Hermitian ground-state solve, from the session's
    sweep record (gs_sweep_record()): one dict per sweep with the energy
    after it, the lowest and highest local eigenvalue of the sweep, its
    largest truncation error and its maxdim.

    The check is the energy change over the last sweep, dE, relative to
    energy_scale(): converged when dE <= tol*scale, with tol of
    sweep_tolerance(), GS_SWEEP_TOL for most H. A solve of one
    sweep has no dE and is not judged. truncation_limits says that the
    local energies of the last sweep spread over more than ten times dE,
    so that the truncation, not the number of sweeps, is what moves the
    energy; the warning then names maxm instead of nsweeps.

    error is the estimate of what the truncation leaves on the energy
    (GS_TRUNCATION_TOL), and truncated says that it is above the tolerance:
    the sweeps can then have converged to a local minimum. Returns None for
    an empty record."""
    if not record: return None
    rec = [r if isinstance(r,dict) else dict(zip(("energy","emin","emax",
            "truncerr","maxdim"),r)) for r in record]
    last = rec[-1]
    spread = float(last["emax"]-last["emin"])
    scale = energy_scale(self,e0 if e0 is not None else last["energy"])
    cert = dict(nsweeps=len(rec),energy=float(last["energy"]),
                spread=spread,truncerr=float(last["truncerr"]),
                maxdim=int(last["maxdim"]),scale=scale,
                tol=sweep_tolerance(self,scale),
                cutoff=None if int(last["maxdim"])>=self.maxm
                    else float(sweep_cutoff(self)), # what truncates
                dE=None,converged=None,truncation_limits=None,
                error=None,truncated=None)
    if len(rec)>=2:
        dE = abs(float(last["energy"])-float(rec[-2]["energy"]))
        cert["dE"] = dE
        cert["converged"] = bool(dE<=cert["tol"]*scale)
        cert["truncation_limits"] = bool(spread>10.0*dE)
        cert["error"] = spread*max(1.0,self.ns/TRUNCATION_SITES)
        if _sector_method(self)=="CBE": cert["error"] *= CBE_SPREAD
        cert["truncated"] = bool(cert["error"]>GS_TRUNCATION_TOL*scale)
    return cert


# A penalty P (sum_i a_i O_i - m)^2 is taken for one when its terms are this many
# times the largest of the others (large_penalty).
PENALTY_RATIO = 30.0
# The residual ||(H-E) psi||, relative to the sum of the other terms, above which
# the ground state under a penalty that is not diagonal is not certified. Under
# P (Sx_tot-m)^2 with 6 to 8 sites and P = 1e2 to 1e6 the states less than 1e-5
# off had 4e-5 or less, and above 1e-4 all were 6e-5 to 5 off.
PENALTY_RESIDUAL_TOL = 1e-4
# What two Lanczos steps may take from the energy, relative to the same sum
PENALTY_ENERGY_TOL = 3e-7
# The rounding of <H-E> relative to the energy scale of H
PENALTY_ROUNDING = 1e-14


def large_penalty(self):
    """(rest, moves) when H has a large penalty, the square of a sum over three
    or more sites, and None otherwise: rest is the sum of the magnitudes of the
    other terms, and moves says that the penalty is not diagonal. Read from
    the terms: those PENALTY_RATIO times above the next one act on one or two
    sites, and join every pair of their sites."""
    from .multioperatortk.canonical import moves_nothing
    terms = [(abs(complex(t[0])),t[1:],complex(t[0]).real)
             for t in getattr(hamiltonian_terms(self),"op",None) or []
             if any(f[0]!="Id" for f in t[1:])]
    terms = sorted([t for t in terms if t[0]>0.0],key=lambda t: -t[0])
    cut = next((k for k in range(1,len(terms))
                if terms[k-1][0]>PENALTY_RATIO*terms[k][0]),None)
    if cut is None: return None
    sites,pairs,signs = set(),set(),set()
    for _,ops,c in terms[:cut]:
        ops = [f for f in ops if f[0]!="Id"]
        at = frozenset(int(f[1]) for f in ops)
        if len(at)>2: return None
        sites |= at
        if len(at)==2: pairs.add(at)
        if len(at)==2 and len(ops)==2 and ops[0][0]==ops[1][0]: signs.add(c>0)
    n = len(sites)
    if signs=={False}: return None # P < 0, a ferromagnet and no penalty
    if n<3 or len(pairs)<n*(n-1)//2: return None
    return (sum(t[0] for t in terms[cut:]),
            not all(moves_nothing(t[1]) for t in terms[:cut]))


def penalty_certificate(self):
    """The check of a ground state under a large penalty in the units of the
    other terms, or None when H has no such penalty (large_penalty). The sweep
    check reads the change of the energy, and sweeps that a penalty of 1e6 holds
    at a wrong state change nothing: P (Sx_tot-m)^2 was 0.6 to 3 off, silent.

    lowering is what two Lanczos steps take from the energy: the state is that
    much above the ground state at least, whatever the truncation of the
    vectors. Two, since the first vector can hold more of the penalty than of a
    lower state. residual is the norm of (H-E)|psi>. It says nothing for a
    diagonal penalty, where a right state truncated at the cutoff has one of
    1e-1, but tells the two apart for one that is not diagonal. bad says that
    one of them is above its tolerance, or that the rounding of H is."""
    found = large_penalty(self)
    if found is None or self.itensor_version not in (3,"python"): return None
    from .mpsalgebra import truncation_override
    rest,moves = found
    tol = PENALTY_ENERGY_TOL*rest
    rounding = PENALTY_ROUNDING*energy_scale(self)
    x = unit_copy(self.wf0)
    H = hamiltonian_terms(self)
    H = H - x.aMb(H,x).real
    H = H - x.aMb(H,x).real # the rounding of the first one
    vs,r = [x],0.0
    with truncation_override(self,self.maxm,1e-20):
        for k in range(2):
            y = H*vs[-1]
            norm = np.sqrt(abs(y.dot(y)))
            if k==0: r = norm
            if not norm>rounding: break
            vs.append(y*(1.0/norm))
    g = np.array([[a.dot(b) for b in vs] for a in vs])
    h = np.array([[a.aMb(H,b) for b in vs] for a in vs])
    w,u = np.linalg.eigh((g+np.conj(g.T))/2)
    u = u[:,w>1e-8]/np.sqrt(w[w>1e-8])
    h = np.conj(u.T)@h@u
    low = max(-np.linalg.eigvalsh((h+np.conj(h.T))/2)[0],0.0)
    return dict(lowering=float(low),residual=float(r),rest=float(rest),
                rounding=float(rounding),
                bad=bool(low>max(tol,rounding) or rounding>tol
                         or (moves and r>PENALTY_RESIDUAL_TOL*rest)))


# A cutoff above LOOSE_CUTOFF is one that the sweeps are checked for by the
# variance of H (loose_cutoff_certificate), and LOOSE_VARIANCE is the variance, in
# units of the mean square of the terms of H per site, above which the state is
# taken for a wrong one. It is at most 0.04 for the right end of a solve, at a
# cutoff of 1e-4, and 1.7 and more where a coupling is not in the state.
LOOSE_CUTOFF = 1e-11
LOOSE_VARIANCE = 0.3


def loose_cutoff_certificate(self):
    """The check of a ground state solved at a loose cutoff, or None at the
    default one. The first sweeps then drop the weak correlations between far
    sites, a coupling between them has no channel, and the later sweeps change
    nothing: 10 spins in pairs far from each other ended 0.3 to 1.1 above the
    ground state, converged and with a truncation that looks right. In such a
    state the coupling that is missing fluctuates by its own size. bad says that
    the variance of H is of that order."""
    cutoff = sweep_cutoff(self)
    if (not cutoff>LOOSE_CUTOFF or self.itensor_version not in (3,"python")
            or large_penalty(self) is not None): return None
    norms = _term_norms(self)
    if norms is None or not norms[2]>0.0: return None
    from .vev import energy_variance
    var = float(np.real(energy_variance(self,self.hamiltonian,wf=self.wf0)))
    unit = norms[2]/self.ns
    return dict(variance=var,cutoff=float(cutoff),unit=float(unit),
                bad=bool(var>LOOSE_VARIANCE*unit))


def _loose_message(p):
    return ("the DMRG ground state is not certified: its sweeps converged, but "
            "the variance of H is %.1e in it, much more than the cutoff of %.0e "
            "leaves in a ground state. The sweeps can have stopped far above "
            "it, as they do where H couples sites far from each other. Lower "
            "cutoff, to 1e-12 if you can" % (p["variance"],p["cutoff"]))


def _penalty_message(p):
    if p["rounding"]>PENALTY_ENERGY_TOL*p["rest"]:
        why = ("its rounding, about %.1e, is not small against them"
               % p["rounding"])
    else:
        why = ("the residual ||H x - E x|| is %.1e, and two Lanczos steps "
               "lower the energy by %.1e" % (p["residual"],p["lowering"]))
    return ("the DMRG ground state under a large penalty is not certified: the "
            "other terms of H add up to %.3g, and %s. The energy can be off by "
            "much more than that. Lower the penalty, or fix the charge with "
            "set_conserved_sector() in place of it" % (p["rest"],why))


def _sweep_message(cert):
    if cert.get("maxde") is not None: return _fluctuation_message(cert)
    if (cert.get("penalty") or {}).get("bad"):
        return _penalty_message(cert["penalty"])
    if (cert.get("loose") or {}).get("bad"):
        return _loose_message(cert["loose"])
    if cert["converged"]: return _truncation_message(cert)
    head = ("the DMRG ground state did not converge: the energy changed by "
            "%.2e over the last of %d sweeps, above %.0e of the energy scale "
            "of H (%.3g); the energy and state are returned as they are. "
            % (cert["dE"],cert["nsweeps"],cert["tol"],cert["scale"]))
    if cert["truncation_limits"]:
        return head+("%s: the local energies of the last sweep spread "
                "over %.2e, more than ten times that change, so the "
                "truncation at maxdim=%d moves the energy, and more sweeps "
                "will not." % (_cure(cert),cert["spread"],cert["maxdim"]))
    if (cert.get("cutoff") or 0.0)>LOOSE_CUTOFF:
        return head+_cure(cert)+", or raise nsweeps."
    return head+"Raise nsweeps."


def _cure(cert):
    """The keyword that lets the state have larger bonds"""
    if (cert.get("cutoff") or 0.0)>LOOSE_CUTOFF:
        return "Lower cutoff (now %.0e)" % cert["cutoff"]
    return "Raise maxm"


def _truncation_message(cert):
    """The warning of a solve that converged in its sweeps to a state that
    the bond dimension truncates."""
    return ("the bond dimension truncates the DMRG ground state: the "
            "estimated error of the energy is %.1e (%.0e of the energy scale "
            "of H, warned above %.0e). The sweeps can have stopped at a local "
            "minimum, and the error is then larger. %s: "
            "the largest bond has %d states."
            % (cert["error"],cert["error"]/cert["scale"],GS_TRUNCATION_TOL,
               _cure(cert),cert["maxdim"]))


def _sweep_warning(cert):
    """The category of _sweep_message(cert)."""
    if cert.get("maxde") is None and cert["converged"] and \
            not (cert.get("penalty") or {}).get("bad") and \
            not (cert.get("loose") or {}).get("bad"):
        return TruncatedGroundStateWarning
    return RuntimeWarning


def _fluctuation_message(cert):
    """The warning of a gs_energy(maxde=) that missed its tolerance."""
    return ("gs_energy(maxde=...) did not reach its tolerance: the energy "
            "fluctuation per site is %.2e, above maxde=%.2e, after the "
            "refinements that maxdepth= allows, the last at maxm=%d; the "
            "energy and state are returned as they are. Raise maxdepth= or "
            "maxm, or lower cutoff where it keeps the state below that maxm."
            % (cert["fluctuation"],cert["maxde"],cert["maxm"]))


def check_fluctuation(self,de,maxde,maxm):
    """The certificate of a solve with maxde=, judged by the energy
    fluctuation per site de of the state it ended with, reached at the bond
    dimension maxm. gs_certificate is that of the last sweeps (nothing on a
    backend that keeps no record of them) with "fluctuation", "maxde" and
    "maxm", and its "converged" says whether de <= maxde. A miss warns and is
    marked, so that every reuse of the state warns again, as
    check_gs_convergence() does; not inside seed_solve."""
    old = getattr(self,"gs_certificate",None)
    cert = dict(sweep_certificate(self,_session_record(self),e0=self.e0)
                or {})
    if old is not None and "frozen_charge" in old: # the sweeps keep it
        cert["frozen_charge"] = old["frozen_charge"]
    cert.update(fluctuation=float(de),maxde=float(maxde),maxm=int(maxm),
                converged=bool(de<=maxde))
    self.gs_certificate = cert
    bad = not cert["converged"] and not getattr(self,"_gs_seed",False)
    self._gs_sweeps_unconverged = (self.wf0,cert) if bad else None
    # stacklevel 5: the caller of Many_Body_Chain.gs_energy()
    if bad: warnings.warn(_sweep_message(cert),RuntimeWarning,stacklevel=5)


def _session_record(self):
    """The sweep record of the last ground-state solve of the session, or of
    the chain on julia_live, empty when there is none. A state that went
    back to the session after a second solve that did not end lower
    (_keep_first_solve) has the record of its own solve."""
    session = getattr(self,"_session",None)
    if session is None and self.itensor_version=="julia_live":
        return list(getattr(self,"_gs_sweep_record",()))
    kept = getattr(self,"_gs_record_kept",None)
    if kept is not None and kept[0] is self.wf0: return list(kept[1])
    return (list(session.gs_sweep_record())
            if session is not None and hasattr(session,"gs_sweep_record")
            else [])


def note_dropped(self):
    """Keep on the ground state of the chain the amplitude that the truncation of
    its solve took, from the last sweep of the record. A copy or a multiple of the
    state has it too, and an operator applied to it (dropped_after). A time
    evolution reads it (timedependent._start_error)"""
    wf = self.wf0
    if (self.itensor_version not in (3,"python") or wf is None
            or getattr(wf,"dropped",None) is not None
            or state_supplied(self)): return
    record = _session_record(self)
    if not record: return
    last = record[-1]
    cut = float(last["truncerr"] if isinstance(last,dict) else last[3])
    if np.isfinite(cut): wf.dropped = float(np.sqrt(max(cut,0.))),0.


def dropped_after(self,wf,out,scale):
    """out, an operator with norm at most scale applied to wf and truncated, with
    what the truncations took from it, unknown when it is for wf or for scale"""
    d = getattr(wf,"dropped",None)
    if d is not None and scale is not None and np.isfinite(scale):
        out.dropped = d[0]*float(scale),max(d[1],float(np.sqrt(self.cutoff)))
    return out


class seed_solve:
    """Context in which the ground-state solves of a chain are seeds: the
    start of a later solve of the same chain, by a library routine that
    solves first at a small maxm, with few sweeps or with a helper term in
    H (ysr._seed_impurity_charge, surrogate._warm_sector_solve), or in
    blocks with a stopping test of its own (subgapscan's adaptive warm
    solve). Their certificate is kept on the chain, but they do not warn
    and do not mark the state as unconverged; the solve that starts from
    the seed is checked as usual.

        with groundstate.seed_solve(c):
            c.gs_energy()"""
    def __init__(self,chain): self.chain = chain
    def __enter__(self):
        self.old = getattr(self.chain,"_gs_seed",False)
        self.chain._gs_seed = True
        return self.chain
    def __exit__(self,*exc):
        self.chain._gs_seed = self.old
        return False


def check_gs_convergence(self):
    """Check the Hermitian ground-state solve the session just ran (or whose
    state and energy it just handed back) and warn when it has not
    converged in its sweeps, or when the truncation moves its energy
    (sweep_certificate()). The energy and the state
    are returned anyway, by the caller. The certificate is kept on the chain
    as gs_certificate, and an unconverged one as _gs_sweeps_unconverged,
    keyed to the state object as NH-DMRG's mark is, so that
    warn_unconverged() repeats the warning on every reuse of that state and
    set_gs() or a new solve clears it. "python" and v3 keep a sweep record
    with both dmrg_method, julia_live with "TWO_SITE" only, and are checked;
    on the others the certificate is None."""
    cert = sweep_certificate(self,_session_record(self),e0=self.e0)
    self.gs_certificate = cert
    bad = (cert is not None and (cert["converged"] is False
                                 or cert["truncated"])
           and not getattr(self,"_gs_seed",False)) # see seed_solve
    if cert is not None and not bad and not getattr(self,"_gs_seed",False):
        # what the sweeps cannot tell
        cert["penalty"] = penalty_certificate(self)
        cert["loose"] = loose_cutoff_certificate(self)
        bad = any(cert[k] is not None and cert[k]["bad"]
                  for k in ("penalty","loose"))
    self._gs_sweeps_unconverged = (self.wf0,cert) if bad else None
    # stacklevel 5: the caller of Many_Body_Chain.gs_energy()
    if bad: warnings.warn(_sweep_message(cert),_sweep_warning(cert),stacklevel=5)


# The check of the frozen spins of a solved state (check_frozen_charge):
# the weight outside one electron per frozen site, sum_p <(N_p-1)^2>, above
# which the state is not the ground state.
FROZEN_CHARGE_TOL = 1e-6


class FrozenChargeWarning(RuntimeWarning):
    """A DMRG ground state left a frozen spin site empty or doubly
    occupied (check_frozen_charge)."""


def frozen_sites(self):
    """The sites of self.penalized whose number of electrons no term of H
    changes. A chain lists in penalized the sites that a penalty
    Upen (N-1)^2 holds at one electron: the spins of the chains of ysr
    (kondo_chain, spin_chain_on_metal, island_chain, and
    anderson_spin_chain without its Anderson levels) and of
    ysrtk.surrogate.surrogate_kondo_chain. The charge of such
    a site is a conserved local charge, and the ground state holds one
    electron there, since an empty or doubly occupied site is Upen
    higher. Read term by term with the charge tables of the site types,
    as kondoscreening._impurity_charge_frozen reads it; a term whose
    charge is not defined there counts as moving the charge. An empty list
    for a chain with no such list or no fermion number. fc.impurity is
    not read: on wilsonchain, kondocloud or nrgclustermps it lists levels
    whose ground charge need not be one."""
    from .multioperator import MultiOperator
    imps = getattr(self,"penalized",None)
    H = getattr(self,"hamiltonian",None)
    if (not imps or not isinstance(H,MultiOperator)
            or not hasattr(self,"Nup") or not hasattr(self,"Ndn")):
        return []
    from .multioperatortk import charge
    if "Nf" not in charge.offered_qn_names(self): return []
    terms = H.to_terms()
    cache = getattr(self,"_frozen_sites_cache",None)
    imps = tuple(sorted(set(int(p) for p in imps)))
    if cache is not None and cache[0]==imps and cache[1]==terms:
        return list(cache[2])
    from .pyitensor.sector import combine_terms, expand_xy_terms, op_charge
    sites = charge.chain_sites(self)
    moved = set() # the sites on which some term changes the charge
    for _,factors in combine_terms(expand_xy_terms(sites,terms)):
        q = {}
        for name,site in factors:
            c = op_charge(sites,name,site,("Nf",))
            q[site] = None if (c is None or q.get(site,0) is None) \
                    else q.get(site,0)+c[0]
        moved.update(s for s,v in q.items() if v!=0)
    out = []
    for p in imps:
        on = {s for _,f in (self.Nup[p]+self.Ndn[p]).to_terms() for _,s in f}
        if not on & moved: out.append(p)
    self._frozen_sites_cache = (imps,terms,tuple(out))
    return out


def frozen_charge_weight(self,sites):
    """sum_p <(N_p-1)^2> over the frozen sites of the state the chain
    holds: zero when every one holds one electron, and one for each site
    that is empty or doubly occupied, since the state is an eigenstate of
    each N_p."""
    q = 0
    for p in sites:
        n = self.Nup[p]+self.Ndn[p]-1
        q = q+n*n
    return float(np.real(self.vev(q,wf=self.wf0)))


def _frozen_message(self,sites,w):
    return ("the DMRG ground state has weight %.3e outside one electron "
            "per frozen spin site %s (sum of <(N-1)^2>): a spin site is "
            "empty or doubly occupied. No term of H moves charge on those "
            "sites, so the sweeps cannot leave the block their start fell "
            "into" % (w,list(sites)))


def check_sector_solve(self,out):
    """The check a builder hands its chain for a DMRG solve in a conserved
    sector: self.sector_check(self, energy), when the chain has one and the
    solve is not a seed (seed_solve). It returns None, or the text of a
    RuntimeWarning, which is warned here; the energy is returned as it is.
    surrogate_kondo_chain sets it to surrogate.check_cold_split, which
    compares the solve with the exact lowest energy of the sector when no
    term joins the blocks of the chain. A reuse of a state that warned
    warns again (warn_unconverged)."""
    self._gs_sector_wrong = None
    hook = getattr(self,"sector_check",None)
    if hook is None or not getattr(self,"conserved_sector",None): return
    if getattr(self,"_gs_seed",False): return
    msg = hook(self,out)
    if msg is None: return
    self._gs_sector_wrong = (self.wf0,msg)
    # stacklevel 5: the caller of Many_Body_Chain.gs_energy()
    warnings.warn(msg,RuntimeWarning,stacklevel=5)


# Draws of check_product_bound, and how far below the solve a product state
# must be, relative to the sum of the coefficients of H, to prove a miss.
# 0 draws turn the check off.
PRODUCT_BOUND_STATES = 512
PRODUCT_BOUND_TOL = 1e-8


def _moving_coefficients(terms):
    """|c| of the terms (c, factors) that are not a constant."""
    return [abs(complex(c)) for c,fs in terms if any(f[0]!="Id" for f in fs)]


def _sector_product_bound(self):
    """(E, plan, tol, extra): the lowest product state found in the
    conserved sector (pyitensor/sector.py's lowest_product_state), the
    tolerance of the comparison, and whether H conserves a charge that the
    sector does not fix. None for an H without terms (hamiltonian_terms).
    Cached on the terms."""
    h = hamiltonian_terms(self)
    if h is None: return None
    sector = sorted((str(k),int(v)) for k,v in
                    (getattr(self,"conserved_sector",None) or {}).items())
    terms = h.to_terms()
    c = getattr(self,"_product_bound_cache",None)
    if c is not None and c[0]==sector and c[1]==terms: return c[2]
    from .multioperatortk.charge import chain_sites
    from .pyitensor import sector as sectortk
    from .pyitensor.autompo import AutoMPO
    from .pyitensor.qndmrg import extra_charge
    sites = chain_sites(self)
    ampo = AutoMPO.from_terms(sites,sectortk.sector_terms(sites,sector,terms))
    e,plan = sectortk.lowest_product_state(sites,sector,ampo,
                                           PRODUCT_BOUND_STATES)
    tol = sectortk.bound_tolerance(terms,PRODUCT_BOUND_TOL)
    if is_stiff(self): # the penalty is in no level, as in sweep_tolerance
        tol = min(tol,max(PRODUCT_BOUND_TOL*MOVING_SHARE*moving_scale(self),
                          SWEEP_TOL_FLOOR*energy_scale(self)))
    out = (e,plan,tol,
           extra_charge(sites,sector,ampo) is not None)
    self._product_bound_cache = (sector,terms,out)
    return out


def _expanded_product(self,state,e):
    """The session handle of the product state `state` of energy e, as the
    start of a solve: when a term of H skips a site, after a global subspace
    expansion, as "python" takes it. A two-site sweep cannot make such a move
    from a product state, and only the noise term opened it. The operator is
    H - e + s with s the largest coefficient of H, whose Krylov vectors do
    not vanish when the product state is an eigenstate."""
    from .timedependent import START_GSE_CUTOFF,terms_skip_a_site
    from .vevtk.mettsvev import GSE_ORDER
    wf = state.cpp_handle
    terms = list(hamiltonian_terms(self).to_terms())
    if self.maxm<2 or not terms_skip_a_site(terms): return wf
    shift = max(_moving_coefficients(terms),default=1.0) - e
    s = self._session
    if shift!=0.0: terms = terms + [(shift,[("Id",1)])]
    try:
        wf = s.global_subspace_expand(s.build_operator(terms),wf,GSE_ORDER,
                START_GSE_CUTOFF,self.maxm)
    except (RuntimeError,ValueError,NotImplementedError) as exc:
        warnings.warn("gs_energy: a term of H skips a site and the product "
                "state could not be expanded ("+str(exc)+"), so the second "
                "solve may stay close to it",RuntimeWarning,stacklevel=6)
        return wf
    from .pyitensor.gse import warn_session_rejections
    warn_session_rejections(s,"gs_energy",stacklevel=7)
    return wf


def _keep_first_solve(self,old,record):
    """Put the state old of a first solve back on the session, after a second
    one that did not end lower. The sweep record of the session is that of the
    second solve, or gone, so the record of the first one is kept with its
    state: the certificate and the warnings speak of the state returned."""
    self._session.set_wavefunction(detached_copy(old).cpp_handle)
    self._gs_record_kept = (old,record)


def check_product_bound(self,out):
    """Check a v3 solve in a conserved sector against the lowest product
    state found in the sector, a variational bound (_sector_product_bound),
    and outside a sector that of a stiff H (is_stiff) on v3 and "python".
    A solve above it is in a wrong block of a charge that H conserves and
    the sector does not fix, which no local solve leaves, or in a local
    minimum, a wrong pattern of domains for example. It is solved again from
    that product state, the lower state is kept, and a RuntimeWarning says
    so. Returns the energy. The bound is one-sided: a wrong state below
    every product state is not seen.
    "python" does the same for a sector inside its session, on a fresh start
    (pyitensor/chain.py's _extra_charge_probe)."""
    inside = bool(getattr(self,"conserved_sector",None))
    if (self.itensor_version not in ((3,) if inside else (3,"python"))
            or not PRODUCT_BOUND_STATES
            or getattr(self,"_no_block_probe",False)
            or not (inside or is_stiff(self))): return out
    bound = _sector_product_bound(self)
    if bound is None: return out
    e,plan,tol,extra = bound
    out0 = float(np.real(out))
    if not e<out0-tol: return out
    from . import mpsinterop
    from .multioperatortk.charge import chain_sites
    sites = chain_sites(self)
    arrays = []
    for i,x in enumerate(plan):
        a = np.zeros((1,sites.dim(i+1),1),dtype=complex)
        a[0,x,0] = 1.0
        arrays.append(a)
    old,record = self.wf0,_session_record(self)
    start = mpsinterop.from_arrays(self,arrays)
    where = " of the sector" if inside else ""
    msg = ("gs_energy: the solve%s ended at %.10g, above the product state"
        "%s at %.10g: " % (" in the sector" if inside else "",out0,where,e))
    try:
        self._session.set_wavefunction(_expanded_product(self,start,e))
        new = self._session.gs_energy(skip_dmrg=False)
    except (RuntimeError,ValueError,NotImplementedError) as exc:
        new = np.inf # the first solve is kept
        msg += "The solve from that state failed ("+str(exc)+"). "
    msg += ("H conserves a charge that %s, and the sweeps stayed in a wrong "
        "block of it. " % ("the sector does not fix" if inside else
            "no sector fixes") if extra else
        "the sweeps stayed in a local minimum. ")
    if float(np.real(new))<out0-tol:
        out = new
        self.e0 = out
        self.wf0 = mps.MPS(MBO=self,
                cpp_handle=self._session.gs_wavefunction()).copy()
        msg += ("Solved again from that product state, which gives %.10g, "
            "and that state is returned" % float(np.real(new)))
        if float(np.real(new))>e+tol:
            msg += (", still above the product state, so it is not the "
                    "ground state"+where)
    else: # the state of the first solve goes back
        _keep_first_solve(self,old,record)
        msg += ("A second solve from that product state did not end lower, "
            "and the first one is returned: it is not the ground state"+
            where+"; raise nsweeps or maxm")
    # a seed does not warn; stacklevel 5: the caller of gs_energy()
    if not getattr(self,"_gs_seed",False):
        warnings.warn(msg,RuntimeWarning,stacklevel=5)
    return out


# The blocks of check_sector_blocks: how many are probed, and the bond
# dimension and sweeps of a probe. 0 blocks turn the check off.
BLOCK_PROBES = 6
BLOCK_PROBE_MAXM = 12
BLOCK_PROBE_SWEEPS = 4


def _sector_block_starts(self):
    """[(E, plan)]: the lowest product state of each of the BLOCK_PROBES
    blocks of lowest product energy (sector.lowest_product_states_by_block),
    or None when H conserves no charge that the sector does not fix, when
    the blocks cannot be read, or when there is one block only. A stiff H
    (is_stiff) then has the lowest product state alone. Cached on the
    terms."""
    bound = _sector_product_bound(self)
    if bound is None: return None
    one = [bound[:2]] if is_stiff(self) else None
    if not bound[3]: return one
    c = self._product_bound_cache # (sector, terms, bound), just checked
    b = getattr(self,"_block_starts_cache",None)
    if b is not None and b[0] is c[1] and b[1]==c[0]: return b[2] or one
    from .multioperatortk.charge import chain_sites
    from .pyitensor import sector as sectortk
    from .pyitensor.autompo import AutoMPO
    sites = chain_sites(self)
    ampo = AutoMPO.from_terms(sites,sectortk.sector_terms(sites,c[0],c[1]))
    out = sectortk.lowest_product_states_by_block(sites,c[0],ampo,
            PRODUCT_BOUND_STATES,BLOCK_PROBES,low=c[2][:2])
    if out is not None and len(out)<2: out = None
    self._block_starts_cache = (c[1],c[0],out)
    return out or one


def _probe_blocks(self,starts):
    """(E, state): the lowest energy of short solves at a small bond
    dimension from the product states of starts, one per block, and its
    state. They run on a copy of the chain with a session of its own, so
    the session of the chain keeps its state, its energy and its sweep
    record."""
    from copy import deepcopy
    from . import mpsinterop
    from .multioperatortk.charge import chain_sites
    light = self._same_attributes() # the states and caches of the chain are not copied
    for k in ("wf0","_dcex_excited_cache","_sector_states_cache",
              "_n_gs_manifold","pychain_object","ed_obj","_ED_obj"):
        if k in light.__dict__: light.__dict__[k] = None
    c = deepcopy(light)
    c._no_block_probe = True
    c.mpomaxm = max(int(self.maxm),int(self.mpomaxm)) # the H of the chain
    c.maxm = max(2,min(int(self.maxm),BLOCK_PROBE_MAXM))
    c.nsweeps = max(1,min(int(self.nsweeps),BLOCK_PROBE_SWEEPS))
    _session_parameters(c)
    send_hamiltonian(c)
    sites = chain_sites(c)
    best = None
    for e,plan in starts:
        arrays = []
        for i,x in enumerate(plan):
            a = np.zeros((1,sites.dim(i+1),1),dtype=complex)
            a[0,x,0] = 1.0
            arrays.append(a)
        start = mpsinterop.from_arrays(c,arrays)
        c._session.set_wavefunction(_expanded_product(c,start,e))
        en = float(np.real(c._session.gs_energy(skip_dmrg=False)))
        if best is None or en<best[0]:
            best = (en,mps.MPS(MBO=c,
                    cpp_handle=c._session.gs_wavefunction()).copy())
    return best


def check_sector_blocks(self,out):
    """Check a v3 or "python" solve in a conserved sector whose H conserves
    a charge the sector does not fix, against the other blocks of that
    charge. A two-site solve does not leave the block its first sweeps
    choose, and check_product_bound sees only a solve that ends above a
    product state. Here the lowest product state of each of the
    BLOCK_PROBES blocks of lowest product energy is the start of a short
    solve (BLOCK_PROBE_SWEEPS sweeps at maxm BLOCK_PROBE_MAXM) on a copy of
    the chain. When one of them ends below the solve, the solve is in a
    wrong block or in a local minimum: it goes on from that state with the
    settings of the chain, the lower state is kept, and a RuntimeWarning
    says so. Returns the energy. Nothing runs when H has no such charge.

    Outside a sector it runs when the solve started from a state whose block
    no solve of this H chose (_gs_block_open): one that was promoted out of a
    sector, came from another backend, was set by hand, or was the state of
    another H (restart=False). A fresh start there has weight in every block.
    It also runs when H is stiff (is_stiff), since the first sweeps then keep
    a wrong state of the many that a random start holds.

    What it does not cover: a block that is not among the BLOCK_PROBES
    lowest in product energy, or that none of the product states searched
    is in; a block whose advantage over the solve is smaller than the error
    of a probe at that small bond dimension, as on a long critical chain or
    for a small splitting; a local minimum inside the right block that the
    probes fall into as well; a constraint that is not a charge diagonal in
    the product states; a solve from a start the caller gave (wf0=, an
    injected guess); an H given as an MPO of too many terms; excited states and the band
    edges of the session, which make their own solves; v2. julia_live starts
    from the best of such short solves (mpsjulialive/groundstate.py).
    A silent check is not a certificate."""
    if (self.itensor_version not in (3,"python") or not BLOCK_PROBES
            or getattr(self,"_no_block_probe",False)
            or not (getattr(self,"conserved_sector",None)
                    or getattr(self,"_gs_block_open",False)
                    or is_stiff(self))): return out
    starts = _sector_block_starts(self)
    if starts is None: return out
    if not (getattr(self,"conserved_sector",None)
            or getattr(self,"_gs_block_open",False)) and len(starts)>1:
        # H of a block is at least its lowest diagonal element less the norm of
        # the moving terms, so a penalty leaves few blocks to look at
        norms = _term_norms(self)
        if norms is not None:
            low = min(s[0] for s in starts)
            starts = [s for s in starts if s[0]-norms[1]<=low]
    out0 = float(np.real(out))
    tol = self._product_bound_cache[2][2]
    if int(self.maxm)<=BLOCK_PROBE_MAXM:
        # a probe is as good as the solve there, and two solves differ by
        # their truncation, which the local energies of the last sweep show
        cert = sweep_certificate(self,_session_record(self),e0=out0)
        if cert is not None: tol = max(tol,cert["spread"])
    try: best = _probe_blocks(self,starts)
    except (RuntimeError,ValueError,NotImplementedError,TypeError,
            AttributeError) as exc:
        if not getattr(self,"_gs_seed",False):
            warnings.warn("gs_energy: H conserves a charge that no sector "
                "fixes, and the check of its other blocks could not "
                "run ("+str(exc)+"), so the solve may be in a wrong block",
                RuntimeWarning,stacklevel=5)
        return out
    if best is None or not best[0]<out0-tol: return out
    from . import mpsinterop
    old,record = self.wf0,_session_record(self)
    inside = bool(getattr(self,"conserved_sector",None))
    kept = getattr(self,"_gs_block_open",False)
    msg = ("gs_energy: the solve%s ended at %.10g, and a short "
        "solve at maxm %d from the lowest product state%s "
        "ended lower, at %.10g. " % (" in the sector" if inside else
        ", which started from a state kept from before," if kept else "",out0,
        max(2,min(int(self.maxm),BLOCK_PROBE_MAXM)),
        "" if len(starts)<2 else " of one of the blocks of a charge that H "
        "conserves and "+("the sector does not fix" if inside else
            "that state fixed" if kept else "no sector fixes"),best[0]))
    try:
        start = unit_copy(mpsinterop.native(self,best[1]))
        self._session.set_wavefunction(detached_copy(start).cpp_handle)
        new = self._session.gs_energy(skip_dmrg=False)
    except (RuntimeError,ValueError,NotImplementedError) as exc:
        new = None
        msg += "That state could not be taken over ("+str(exc)+"). "
    if new is not None and float(np.real(new))<out0-tol:
        out = new
        self.e0 = out
        self.wf0 = mps.MPS(MBO=self,
                cpp_handle=self._session.gs_wavefunction()).copy()
        msg += ("Solved on from that state, which gives %.10g, and that "
            "state is returned; " % float(np.real(new)))
        msg += ("set_conserved_sector on the other charge too when H has one"
            if inside else "to stay in the block of the state before, set it "
            "with set_conserved_sector" if kept else "the diagonal terms of H "
            "are far larger than the others, and the sweeps stayed in a wrong "
            "state")
    else: # the state of the first solve goes back
        _keep_first_solve(self,old,record)
        msg += ("The solve from that state with the settings of the chain "
            "did not end lower, and the first one is returned: it is not "
            "the ground state; raise nsweeps or maxm")
    # a seed does not warn; stacklevel 5: the caller of gs_energy()
    if not getattr(self,"_gs_seed",False):
        warnings.warn(msg,RuntimeWarning,stacklevel=5)
    return out


def check_frozen_charge(self,out):
    """Check the frozen spins of the state a DMRG solve just left
    (frozen_sites()): one electron on each, to FROZEN_CHARGE_TOL. A state
    that has another number on one of them is in a block of a conserved
    local charge that the sweeps cannot leave, Upen or more above the
    ground state, and its sweep check says converged. It is solved again
    from a fresh start with a FrozenChargeWarning; if that solve misses
    too, its state is returned with the warning, and the weight is kept as
    gs_certificate["frozen_charge"] by gs_energy_single. Returns the
    energy, and keeps (energy, weight) of a state that missed in
    _gs_frozen_wrong, so that a later call that gets the same stored
    answer warns again without solving again (warn_unconverged). Skipped
    in a conserved sector, whose solves have their own guards
    (ysr._seed_impurity_charge)."""
    self._gs_frozen_weight = None
    if getattr(self,"conserved_sector",None): return out
    sites = frozen_sites(self)
    if not sites: return out
    w = frozen_charge_weight(self,sites)
    self._gs_frozen_weight = w
    if not w>FROZEN_CHARGE_TOL:
        self._gs_frozen_wrong = None
        return out
    mark = getattr(self,"_gs_frozen_wrong",None)
    if mark is not None and mark[0]==out: # the stored answer of a miss
        warnings.warn(_frozen_message(self,sites,w)+"; the state is "
                "returned as it is",FrozenChargeWarning,stacklevel=5)
        return out
    head = _frozen_message(self,sites,w)
    self._session.clear_wavefunction() # a fresh start
    out = self._session.gs_energy(skip_dmrg=False)
    self.e0 = out
    self.wf0 = mps.MPS(MBO=self,cpp_handle=self._session.gs_wavefunction()).copy()
    w = frozen_charge_weight(self,sites)
    self._gs_frozen_weight = w
    if w>FROZEN_CHARGE_TOL:
        self._gs_frozen_wrong = (out,w)
        warnings.warn(head+"; solved again from a fresh start, which "
                "misses too (weight %.3e), and that state is returned as it "
                "is: raise nsweeps or maxm, start from a state with one "
                "electron on every frozen site, or raise Upen, which has to "
                "exceed the energy scale of the rest of H" % w,
                FrozenChargeWarning,stacklevel=5)
    else:
        self._gs_frozen_wrong = None
        warnings.warn(head+"; solved again from a fresh start, which holds "
                "one electron on every frozen site, and that state is "
                "returned",FrozenChargeWarning,stacklevel=5)
    return out


def stored_answer_holds(self,kwargs):
    """True when gs_energy()/get_gs() may hand back the stored ground state
    (and its energy) for a call with these keywords, without reaching the
    solver. The one condition both entry points read, so that they cannot
    disagree about a call again.

    It used to be "current, and no wf0=", which returned the stored answer
    before any other keyword was read: a misspelled wf=x or reconverg=False
    was swallowed on a solved chain and raised TypeError on a fresh one,
    and maxde= came back unrefined, -3.3468165405 against -3.4061631313 on
    a fresh chain (2026-09-25b hole hunt, finding 5, and the 2026-09-25
    record's maxde= lead). The stored answer now comes back only for a call
    it already answers, and every other call goes to the solver, which
    honours the keyword or raises on it under its own signature, exactly as
    on a chain that is not current. Per route:

    - the session backends, Hermitian (gs_energy_single()) or not
      (gs_energy_nhdmrg()): besides wf0=None, only reconverge=False or
      None, maxde=None and maxdepth=, which does nothing without maxde=.
      maxde= goes to the solver, which refines; reconverge=True asks for a
      sweep from the state; any other keyword goes to the solver, which
      reads it (tol=, ntries=, ... of NH-DMRG) or refuses it;
      reconverge=False and maxdepth= stay here rather than going on: the
      session has no energy of its own for a state taken as it was set,
      so its gs_energy(skip_dmrg=True) would sweep it, and NH-DMRG would
      solve again over it;
    - julia_live (_gs_energy_julia()): the same rule. That solver takes
      reconverge=, maxde= and maxdepth= as gs_energy_single() does, with
      reconverge=True sweeping from the stored state; until it did, the
      stored answer there held for wf0=None only."""
    if not gs_is_current(self): return False
    if kwargs.get("wf0") is not None: return False
    extra = set(kwargs)-{"wf0"}
    if not extra: return True # nothing else asked
    if extra-{"reconverge","maxde","maxdepth"}: return False # for the solver
    if kwargs.get("reconverge") is True: return False # a sweep, asked for
    return kwargs.get("maxde") is None # maxde=: a refinement, asked for


def ed_ground_state(self,wf0=None,reconverge=None,maxde=None,maxdepth=5):
    """The ED route of gs_energy() and get_gs(): read the keywords
    gs_energy_single() takes the way an exact solve honours them, and
    return the ED object, holding the state they ask for.

    Both entry points used to pass none of them on, on every route that
    resolves to ED, v3's own fallback below three sites included: so
    gs_energy(wf0=x, reconverge=False) left the ED ground state on the
    chain (|<get_gs()|x>|^2 = 0.0732, and vev(Sz0) -0.2287 against
    <x|Sz0|x> = 0.0390, on a 4-site chain), a misspelled keyword was
    swallowed, and get_gs(wf0=x) raised TypeError from EDchain.get_gs()
    (2026-09-25b hole hunt, finding 2).

    - wf0=x with reconverge=False makes x the chain's state through
      set_gs(), so that every later reader measures x, as on DMRG. x must
      be an ED state (random_state() on this route gives one); an MPS
      raises TypeError, as it does from the setters (_require_ed_state).
    - wf0=x as a start, reconverge None or True: a sweep from x ends on
      the ground state, and the exact solve is that state, so x itself is
      not read; a state set by hand before is dropped, as the sweep
      replaces it on DMRG.
    - maxde= and maxdepth= are met by the exact state, whose energy
      fluctuation is zero, so they are accepted and change nothing: the
      same call on DMRG must not raise because mode.py fell back to ED.
    - any other keyword raises TypeError, from this signature, as
      gs_energy_single()'s does on DMRG.

    The energy the caller then reads is the ED object's gs_energy(), the
    lowest eigenvalue, also after wf0=x with reconverge=False: that is what
    gs_energy(mode="ED") returns after set_gs(x), the 2026-09-24c record's
    open choice, which this route does not decide on its own."""
    require_hamiltonian(self)
    ed = self.get_ED_obj()
    if wf0 is None: return ed
    _require_ed_state(wf0)
    if reconverge is False: set_gs(self,wf0) # x, as it is
    elif getattr(ed,"_injected_state",False):
        ed.computed_gs = False # the next read solves, replacing the set state
    return ed


def _require_ed_state(wf):
    """Refuse a state that is not an ED vector on a chain that answers by
    ED, whose readers would never see it."""
    if getattr(wf,"mode",None)!="ED":
        raise TypeError("a state given to a chain that answers by ED must be "
                "an ED state, as get_gs() and random_state() give on it; got "
                "%s. (mode.py routes this chain to ED: mode=\"ED\", "
                "itensor_version=3 below 3 sites, or no compiled extension.)"
                % type(wf).__name__)


def _own_mps(self,wf):
    """A state given to a DMRG solver as a state of this chain
    (mpsinterop.native). An ED state, which has no MPS, is refused."""
    if getattr(wf,"mode",None)=="ED":
        raise TypeError("a start state, or a state given with "
                "set_initial_wf(), has to be an MPS on a chain that answers "
                "by DMRG; got an ED state. set_gs() keeps an ED state for "
                "the calls with mode=\"ED\"")
    from . import mpsinterop
    return mpsinterop.native(self,wf)


def mark_injected(self,wf,reconverge=False,supplied=True):
    """Store `wf` (a unit-norm copy of it, see unit_copy()) as this chain's
    state, marked as injected by the caller rather than produced by a
    solve.

    This is the contract the file-based backend had and the pybind port
    lost (2026-09-24b hole hunt, findings 11 and 12): the next ground-state
    read, gs_energy() or get_gs(), reaches gs_energy_single(), which hands
    a copy of the state to the session and either takes it unswept, with
    e0 = <wf|H|wf> (reconverge=False: set_gs(), set_initial_wf()), or
    sweeps from it (reconverge=True: set_initial_wf_guess()). Only the
    public setters call this; a solver storing its own result assigns
    self.wf0 directly, since its state is already the session's.

    The mark holds the injected object itself and counts only while
    self.wf0 is that object, so anything that replaces or clears wf0 --
    restart(), a solve -- retires it without having to know it exists. A
    backend switch carries the state and marks it again, as a warm start
    (reconverge=True, supplied=False; Many_Body_Chain._carry_state). julia_live has no session either, but its solver takes
    a start state, so it is marked the same way and gs_energy()'s
    julia_live branch reads the mark (_gs_energy_julia()); before that,
    set_initial_wf() and set_initial_wf_guess() never reached the Julia
    solve, which started from its own random state (|<x|gs>|^2 anywhere
    from 0.0008 to 0.68 over runs, for a doublet member x of a 3-site
    chain), and set_gs() raised AttributeError on the Julia MPS. A chain
    that answers by ED takes ED states only, and the setters never bring
    one here. Returns whether the state was marked, which needs a session
    or julia_live.

    supplied=False is for the library's own re-marks of a state it
    computed (promote_to_dense): the state is taken unswept like any
    other, but does not count as the caller's, which is what
    submode="SECTOR" asks (see state_supplied()).

    The copy is normalized here, and not only when it is taken, because
    some readers use self.wf0 before any ground-state read does
    (evolve_and_measure() without wf=, for one)."""
    # a state of another backend, session or storage becomes one of this
    # chain first, exactly (mpsinterop.native: in its sector when one is
    # set, raising for weight outside it)
    self.wf0 = unit_copy(_own_mps(self,wf))
    if (getattr(self,"_session",None) is None
            and self.itensor_version!="julia_live"):
        self._gs_injected = None
        return False
    self._gs_injected = ("reconverge" if reconverge else "skip",self.wf0,
                         bool(supplied))
    self._gs_block_open = True # see check_sector_blocks()
    self.computed_gs = False
    self._gs_solver_key = None
    return True


def pending_injection(self):
    """"skip" or "reconverge" when the Python-side state was injected by
    the caller and has not been handed to the session yet, None
    otherwise (see mark_injected())."""
    mark = getattr(self,"_gs_injected",None)
    if mark is None or mark[1] is not self.wf0: return None
    copied = mark[3] if len(mark)>3 else None # see hold_state()
    if copied is not None and copied["key"] not in (None,solver_key(self)):
        # a setting changed since the solve of the chain it was copied from,
        # which would sweep from it too, or start fresh from a generalized one
        return None if generalized_state(self) else "reconverge"
    return mark[0]


# What a solve that did not converge leaves next to its state, keyed to the
# state object, for warn_unconverged()
_STATE_WARNINGS = ("_gs_sweeps_unconverged","_gs_sector_wrong",
        "_gs_unconverged")


def held_state(self):
    """The state of this chain and what goes with it, for hold_state() on a
    copy of the chain or on the chain restored from a pickle; None when it
    holds no state. Without it the copy solved again, and a state that a
    solve does not find was lost without a word: one of the caller, one
    promoted out of a sector, a member of a degenerate level (2026-12-24b
    hole hunt, finding 20). A state left as the start of the next solve by
    set_hamiltonian(H, restart=False) is not held.

    The states in it belong to this chain (MBO), whichever chain made them,
    so that a pickle restores them together with it."""
    from copy import deepcopy
    from . import mpsinterop
    wf = self.wf0
    if wf is None or mpsinterop.kind(wf) is None: return None
    def own(x):
        x = x.copy()
        x.MBO = self
        return x
    mark = getattr(self,"_gs_injected",None)
    if mark is not None and mark[1] is not wf: mark = None
    if mark is not None: # not read yet
        mode,supplied = mark[0],mark[2]
        copied = mark[3] if len(mark)>3 else None
    elif not self.computed_gs: return None
    else:
        mode,supplied = "skip",state_supplied(self)
        left = (self.nh_left_wf if getattr(self,"_nh_left_for",None) is wf
                else None)
        notes = {k:getattr(self,k,None) for k in _STATE_WARNINGS}
        copied = dict(key=getattr(self,"_gs_solver_key",None),e0=self.e0,
                supplied=bool(getattr(self,"_gs_supplied",False)),
                left=None if left is None else own(left),
                certificates={k:deepcopy(getattr(self,k,None)) for k in
                    ("gs_certificate","generalized_certificate")},
                notes={k:deepcopy(v[1:]) for k,v in notes.items()
                    if v is not None and v[0] is wf})
    promoted = getattr(self,"_gs_promoted",None)
    if promoted is not None and promoted[1] is not wf: promoted = None
    return dict(wf=own(wf),mode=mode,supplied=supplied,copied=copied,
            promoted=None if promoted is None else dict(promoted[0]),
            block_open=getattr(self,"_gs_block_open",False),
            generalized=generalized_state(self))


def hold_state(self,held):
    """Give this chain the state of held_state(), as one that no read has
    taken yet: the next read puts it on the session unswept, with the energy
    and the certificate it had (_take_injected_state). When a setting of the
    solver changed before that read, the chain solves again
    (pending_injection), as the chain it comes from does."""
    from . import mpsinterop
    mark_injected(self,held["wf"],reconverge=(held["mode"]=="reconverge"),
                  supplied=held["supplied"])
    self._gs_block_open = held.get("block_open",True)
    copied = held["copied"]
    if copied is not None:
        if copied["left"] is not None:
            copied = dict(copied,left=mpsinterop.native(self,copied["left"]))
        self._gs_injected = self._gs_injected[:3]+(copied,)
    if held["promoted"] is not None:
        self._gs_promoted = (held["promoted"],self.wf0)
    if held["generalized"]: self._gs_generalized = self.wf0


def ground_state_clone(self):
    """clone(), for a call that reads the ground state of the copy. clone()
    has no state on v2, v3 and "python", but keeps one set by hand on ED."""
    out = self.clone()
    if getattr(getattr(out,"ED_obj",None),"_injected_state",False):
        out._drop_ED_obj()
    return out


def generalized_state(self):
    """True while the chain's state is the eigenvector wg of
    gs_energy_generalized(), which solves H - lambda*A and not H. The mark
    holds the state itself, so any solve, setter or restart() retires it."""
    w = getattr(self,"_gs_generalized",None)
    return w is not None and w is self.wf0


def promoted_sector(self):
    """The conserved sector that promote_to_dense() left, while the chain
    still holds the state of that sector, else None. The mark holds the
    state itself, so a solve, a setter or restart() retires it, and a
    changed setting does too, since the next read then solves again."""
    mark = getattr(self,"_gs_promoted",None)
    if mark is None or mark[1] is not self.wf0: return None
    if pending_injection(self)=="skip" or gs_is_current(self): return mark[0]
    return None


def state_supplied(self):
    """True when the chain's current state is not a solve of H: set by the
    caller (set_gs(), set_initial_wf(), gs_energy(wf0=x,
    reconverge=False)), pending or already taken, or the generalized
    eigenvector of gs_energy_generalized(); retired by the next solve, by
    restart() and by set_hamiltonian(). submode="SECTOR", which measures
    the reference sector's own ground state, reads it to refuse a state it
    cannot see (2026-09-24c audit, finding 8)."""
    mark = getattr(self,"_gs_injected",None)
    if pending_injection(self) is not None:
        return mark[2] if len(mark)>2 else True
    return bool(getattr(self,"_gs_supplied",False)) or generalized_state(self)


def mark_lower_edge(self):
    """Record that self.e0 is the Hamiltonian's lower band edge: set by a
    plain Hermitian ground-state solve on julia_live (_gs_energy_julia()),
    and by nothing else.

    The julia_live KPM window takes its lower edge from e0 only when this
    holds, and from a solve of its own otherwise (mpsjulialive/dynamics.
    py). The mark holds the state and the energy it was made for and counts
    only while both are the chain's, the way mark_injected()'s does, so
    every other writer of e0 or wf0 -- a setter, gs_energy_generalized(),
    restart(), a take -- retires it without a line of its own. The window
    used to trust e0 unless the state was marked supplied, so a writer
    that knew nothing of the window was trusted by default: after
    gs_energy_generalized() e0 was lambda, and a metric that put lambda
    above E0 (A = 2*Id, A = 1.5+0.4*Sz0) raised "KPM moments diverging"
    where "python" and v3 returned (2026-09-25b hole hunt, finding 10)."""
    self._gs_lower_edge = (self.wf0,self.e0)


def e0_is_lower_edge(self):
    """True while self.e0 is marked as H's lower band edge, see
    mark_lower_edge()."""
    mark = getattr(self,"_gs_lower_edge",None)
    return (mark is not None and mark[0] is self.wf0 and mark[0] is not None
            and mark[1]==self.e0)


def solve_marks(self):
    """What a solve writes next to the chain's state and a helper that
    solves in place (mpsjulialive/dynamics.py's band-edge solves) must put
    back with it: the solver key and the lower-edge mark. See
    restore_solve_marks()."""
    return (getattr(self,"_gs_solver_key",None),
            getattr(self,"_gs_lower_edge",None))


def restore_solve_marks(self,marks):
    """Put back what solve_marks() read. The band-edge solves run at a
    clamped maxm/nsweeps, so the key they leave would make the restored
    state look stale to gs_is_current() at the chain's own parameters,
    and the next read would solve over it, a set state included."""
    self._gs_solver_key,self._gs_lower_edge = marks


def detached_copy(wf):
    """A copy of an MPS that no session call can mutate behind the
    caller's back. On itensor_version="python" set_wavefunction() stores
    the handle it is given and the next sweep rewrites that MPS's tensor
    list in place, so handing it the caller's own handle made
    gs_energy(wf0=x) move x itself onto the ground state (<H> of x went
    from -0.987 to -1.000 on a 3-site Heisenberg chain). MPS.copy()
    duplicates that list on "python" and is free on the C++ backends,
    whose MPS has value semantics."""
    return wf.copy()


def unit_copy(wf):
    """A copy of `wf` divided by its norm: the form in which a state becomes
    the chain's (mark_injected(), the wf0= of gs_energy(), and
    _take_injected_state(), which every unswept take goes through).

    A state set by hand is a ray. gs_energy() and the session vev() divided
    by <x|x>, while KPM, CVM, TD, TDZ, ROOTN, evolve_and_measure() without
    wf=, and every mode="ED" and julia_live reader took the vector as it
    was, so after set_gs(2*s) the KPM sum rule was 4 times the vev() of the
    same chain, gs_energy_fluctuation() of an exact eigenstate was 6|E0| on
    ED and julia_live, and get_gs() handed back a vector of norm 2
    (2026-09-25b hole hunt, finding 1). Normalizing once, where the state
    is taken, gives every reader the same unit vector, and get_gs() then
    returns it.

    Only a norm that double precision cannot divide out is refused: zero,
    or not finite (a NaN from an MPO applied to a state it annihilates).
    There is no floor above that. MPS.normalize()'s absolute 1e-8 is what
    it is not to copy: a state written in small units is still a ray
    (finding 22 of the same hunt), and nothing here knows the scale that
    produced the state, so a relative test has no reference either."""
    n2 = np.real(wf.dot(wf))
    if not (np.isfinite(n2) and n2>0.0):
        raise ValueError("the state given has norm^2 = %r, so it names no "
                "state: a set or start state is taken as the ray x/||x||, "
                "and x = 0 (for instance an operator applied to a state it "
                "annihilates) has no direction"%(n2,))
    return wf*(1.0/np.sqrt(n2))


# The least noise of the v3 sweeps in a sector where some sites carry none of
# its charges (the spins of a Kondo chain at fixed Nf). At the default 1e-7,
# 12 sites at maxm=80 stopped 3.6e-4 above the ground state in 5 of 7 runs;
# at 1e-6 and above in none. A chain where every site has a charge does not.
NEUTRAL_NOISE = 1e-5


def _has_neutral_sites(self):
    """Whether some site carries none of the charges of the sector"""
    if not self.conserved_sector: return False
    from .pyitensor.sites.siteset import (offered_qn_names,
                                          modular_names_of_site)
    types = list(self.sites)
    # of every site on its own, the additive charges and those modulo n
    spins = self._site_spins()
    return any(not (set(own)|set(modular_names_of_site(t,s)))
               &set(self.conserved_sector) for own,t,s in
               zip(offered_qn_names(types,spins),types,spins or [0]*len(types)))


def sweep_noise(self):
    """The noise of the sweeps of this chain, with that floor"""
    if self.itensor_version==3 and _has_neutral_sites(self):
        return max(self.noise,NEUTRAL_NOISE)
    return self.noise


# The least cutoff of the sweeps of a stiff H (sweep_cutoff)
STIFF_CUTOFF_FLOOR = 1e-17


def sweep_cutoff(self):
    """The cutoff of the sweeps of this chain. The weight that a split drops
    costs up to the diagonal of H, so under a large diagonal term, such as a
    charge penalty, the cutoff is less by the share of the terms that move
    something: 13 spins with a transverse field under P Sz^2 were 2e-7 to 2e-5
    off at P = 1e6, with no warning."""
    if (self.itensor_version==2 or not self.cutoff>STIFF_CUTOFF_FLOOR
            or not is_stiff(self)):
        return self.cutoff
    share = MOVING_SHARE*moving_scale(self)/energy_scale(self)
    return max(self.cutoff*min(share,1.0),STIFF_CUTOFF_FLOOR)


def _session_parameters(self):
    """Hand the chain's solver parameters to the session (every entry
    point that may sweep needs them)."""
    if int(self.nsweeps)<1: # the sessions raise an IndexError from inside
        raise ValueError("nsweeps must be >= 1, got "+repr(self.nsweeps))
    self._session.set_sweep_params(self.maxm,self.nsweeps,sweep_cutoff(self),
                                   sweep_noise(self))
    self._session.set_verbose(self.verbose)
    self._session.set_mpomaxm(max(self.maxm,self.mpomaxm))
    # Bond-dimension ramp for the ground-state sweep schedule, see
    # Many_Body_Chain.__init__ (manybodychain.py) for what it does and
    # Chain::make_sweeps_ramped() / pyitensor's _make_sweeps_ramped() for
    # the schedule itself. hasattr-guarded so an out-of-date compiled
    # extension (one built before this method existed) keeps working: it
    # then simply uses the C++-side defaults, which are the same as the
    # Python-side ones.
    if hasattr(self._session,"set_bond_ramp"):
        self._session.set_bond_ramp(self.bond_ramp,self.bond_ramp_start,
                                    self.bond_ramp_fraction,
                                    self.bond_ramp_noise_decay)
    # The ground-state solver. Only the "python" and v3 sessions have more
    # than one; check_dmrg_method() has already refused "CBE" everywhere
    # else, so no hasattr() guard here: on a session that should have it
    # that guard would be the silent path.
    check_dmrg_method(self)
    # hasattr-guarded like set_bond_ramp above, so that TWO_SITE keeps
    # working on a v3 extension built before cbe.h; check_dmrg_method has
    # refused "CBE" on such a build
    if self.itensor_version in CBE_BACKENDS and hasattr(self._session,"set_dmrg_method"):
        self._session.set_dmrg_method(_sector_method(self),self.cbe_delta)


def _sector_method(self,warn=False):
    """The ground-state solver of the session. The CBE of v3 has dense
    indices only, so in a conserved sector two-site DMRG runs there, whose
    space of a bond holds that of CBE; warn says so, at the solve."""
    if self.dmrg_method!="CBE" or self.itensor_version!=3 or \
            not self.conserved_sector:
        return self.dmrg_method
    if warn: warnings.warn("dmrg_method=\"CBE\" of itensor_version=3 has no version "
            "with quantum numbers: two-site DMRG solves the sector %s "
            "(dmrg_method=\"TWO_SITE\", the same at a higher cost)"
            %(dict(self.conserved_sector),),RuntimeWarning,stacklevel=3)
    return "TWO_SITE"


def _on_session(self):
    """True when the chain's states live in a DMRG session (v2, v3,
    "python"). Not the bare test on self._session: setup_julia() leaves the
    previous backend's session on the chain, so a chain switched to
    julia_live still has one, and a Julia MPS handed to it fails."""
    return (self.itensor_version in (2,3,"python")
            and getattr(self,"_session",None) is not None)


def _state_energy(self,wf,left=None):
    """<wf|H|wf>/<wf|wf> for the chain's own Hamiltonian, the energy a state
    that is not a solve's is measured from; real for a Hermitian H. With
    left= it is the biorthogonal <left|H|wf>/<left|wf> of a non-Hermitian
    pair. The chain's own aMb/overlap on the session backends, the Julia
    MPS's own algebra on julia_live."""
    bra = wf if left is None else left
    if _on_session(self):
        e = self.aMb(bra,self.hamiltonian,wf)/self.overlap(bra,wf)
    else: e = bra.aMb(self.hamiltonian,wf)/bra.dot(wf) # julia_live
    if left is None and self.is_hermitian(self.hamiltonian):
        e = float(np.real(e))
    return e


def _take_injected_state(self,wf,supplied=True):
    """Make `wf` this chain's ground state, unswept, on both sides.

    The session gets a detached copy with set_wavefunction(), and e0 is
    <wf|H|wf>, which is what the file-based backend's get_gs_energy()
    returned for a state read back under skip_dmrg_gs. The session's own
    energy is NOT used: set_wavefunction() drops it, so the session's
    gs_energy(skip_dmrg=True) would then run a sweep from the injected
    state, which is finding 13 of the 2026-09-24b hole hunt.

    The same drop used to leave one more sweep in the session: the lower
    band edge KPM rescales with (and the excited-state search sets its
    penalty weight from) was filled lazily by gs_energy(skip_dmrg=True),
    so the first KPM call after a push swept the pushed state in place
    (|<x|session>|^2 = 0.989 on "python", 0.987 on v3, for x not an
    eigenstate). 867e2b4 pre-filled both edges with excited_states(1)
    before every push, which cost an upper-edge -H solve and an energy
    fluctuation it threw away on the first read after an injection, 7.1 s
    on a 24-site "python" chain for a 0.04 s <x|H|x> (2026-09-24c audit,
    finding 9). Each session's minimum_energy() now solves from a fresh
    start when the state it holds has no energy, and puts the state back,
    so nothing needs filling here and the edges are paid by the first
    call that reads them. The edges are the Hamiltonian's, from a solve,
    not the injected state's energy; for a member of a degenerate ground
    manifold the two coincide.

    julia_live has no session, so there is nothing to push: the state is
    the chain's, with the same energy, read with the Julia MPS's own
    <wf|H|wf>, and no solver key (see gs_is_current()): a set state has no
    solver parameters, and stays the chain's until something replaces it.

    The state is taken as the unit vector x/||x|| (unit_copy()), whichever
    route brought it here, the non-Hermitian gs_energy(wf0=x,
    reconverge=False) included; for a state normalized when it was marked
    this is a no-op, and the division of e0 by <x|x> below with it.

    A state that hold_state() gave to a copy of a chain comes back with what
    the solve of that chain left next to it: its energy, its certificate, the
    warning of a solve that did not converge, and the left state of a
    non-Hermitian pair."""
    mark = getattr(self,"_gs_injected",None)
    copied = (mark[3] if mark is not None and len(mark)>3 and mark[1] is wf
              else None)
    if copied is not None: supplied = copied["supplied"]
    generalized = copied is not None and generalized_state(self)
    wf = unit_copy(_own_mps(self,wf))
    session = _on_session(self)
    if session:
        _session_parameters(self)
        send_hamiltonian(self) # precondition: H on the session
        self._session.set_wavefunction(detached_copy(wf).cpp_handle)
    e = _state_energy(self,wf) if copied is None else copied["e0"]
    left = None if supplied else promoted_sector(self)
    self.e0 = e
    self.wf0 = wf
    if left is not None: self._gs_promoted = (left,wf) # the same state
    self.gs_certificate = None # a set state, not a solve's
    self._gs_injected = None
    self._gs_supplied = supplied
    self.computed_gs = True
    self.sites_from_file = True
    self.gs_from_file = True
    self.skip_dmrg_gs = True
    self._gs_solver_key = solver_key(self) if session else None
    if copied is not None:
        for k,v in copied["certificates"].items(): setattr(self,k,v)
        for k,v in copied["notes"].items(): setattr(self,k,(wf,)+tuple(v))
        if copied["left"] is not None:
            self.nh_left_wf,self._nh_left_for = copied["left"],wf
        if generalized: self._gs_generalized = wf
        warn_unconverged(self)
    return e


def send_hamiltonian(self):
    """Put self.hamiltonian on the session, if it is not already there.

    Split out of gs_energy_single() so that the paths which drive the
    session DIRECTLY -- the real-time quench/evolve entry points in
    timedependent.py -- can establish the same precondition. They pass
    the Hamiltonian's terms to quench_tdvp()/quench_tebd()/... as an
    argument, but those C++/pyitensor methods start the trajectory from
    the session's OWN ground state (get_gs()), which needs set_hamiltonian
    to have been called. On a chain whose ground state had not been solved
    yet, that meant `Chain::gs_energy called before set_hamiltonian` --
    ITensor's Error(), i.e. abort(), taking the interpreter with it, from
    a plain `evolution_DC(mode="DMRG")` on a freshly built chain. It
    "worked" for every caller that happened to touch gs_energy() first,
    which is every test and example in this repo, and is why it survived
    both the 2026-08 and 2026-09 audits. Found writing the regression test
    for the 2026-09 audit's finding #7.

    The caching rationale below is the original from gs_energy_single, and
    is unchanged -- re-sending invalidates the session's energy and
    band-edge caches, so it must stay conditional.
    """
    key,terms = _send_key(self)
    if _sent(self,key): return
    if terms is None and self.itensor_version=="python":
        # its solvers read the terms: the recipe of the MPO written out
        self._session.set_hamiltonian(own_hamiltonian(self)
                                      .multioperator().to_terms())
    elif terms is None: # an already-built MPO
        if not hasattr(self._session,"set_hamiltonian_mpo"):
            raise NotImplementedError(
                "set_hamiltonian was given an already-built MPO "
                "(StaticOperator), which this backend cannot accept -- "
                "itensor_version=3 and \"python\" do. "
                "Pass a MultiOperator instead, or switch backend.")
        self._session.set_hamiltonian_mpo(key[-1])
        h = hamiltonian_terms(self)
        if h is not None: _send_scales(self,h.to_terms())
    else:
        self._session.set_hamiltonian(terms)
        _send_scales(self,terms,sent=True)
    sent = getattr(self,"_session_ham_cache",None)
    if (sent is not None and sent[0] is self._session
            and sent[1][-1]!=key[-1] and _terms_of_state(self) is None):
        self._gs_terms = (self.wf0,sent[1][-1]) # the H of the state stored
    self._session_ham_cache = (self._session,key)


def _send_scales(self,terms,sent=False):
    """Give the session of v3 the scales of H, read from the terms. It takes
    a term for diagonal when each of its names is, so the ones that move
    nothing although a name does (Cdag C) go under the name of a density:
    a charge penalty written with them was not seen, and the energies under
    P = 1e6 were up to 0.6 off with no warning. sent=True says that the
    session has read the terms as they are."""
    from .multioperatortk.canonical import is_diagonal,moves_nothing
    if not hasattr(self._session,"set_hamiltonian_scales"): return
    out,renamed = [],False
    for c,ops in terms:
        if not all(is_diagonal(o[0]) for o in ops) and moves_nothing(ops):
            ops = [o if is_diagonal(o[0]) else ("N",o[1]) for o in ops]
            renamed = True
        out.append((c,ops))
    if renamed or not sent: self._session.set_hamiltonian_scales(out)


def _terms_of_state(self):
    """The terms (or MPO) of the H that the stored state was computed for,
    when another H was sent to the session since then (send_hamiltonian),
    None otherwise. The mark holds the state itself, so a solve retires it."""
    mark = getattr(self,"_gs_terms",None)
    return mark[1] if mark is not None and mark[0] is self.wf0 else None


def own_operator(self,h):
    """h, or for an MPO built on another chain (toMPO) the same operator on
    this one (StaticOperator.on_chain, which refuses another site list)"""
    from .multioperatortk.staticoperator import StaticOperator
    if (isinstance(h,StaticOperator) and h.MBO is not self
            and (getattr(self,"_session",None) is not None
                 or self.itensor_version=="julia_live")):
        return h.on_chain(self)
    return h


def own_hamiltonian(self):
    """The Hamiltonian of the chain. One set as an MPO that was built on
    another chain, the one this chain is a copy of for instance, becomes
    first an operator of this chain: the solver contracts it with states on
    this session's sites, and ITensor aborts the process on an MPO that has
    others. set_hamiltonian() and a copy of the chain do it already; here it
    covers a Hamiltonian assigned directly."""
    h = own_operator(self,self.hamiltonian)
    if h is not self.hamiltonian: self.hamiltonian = h
    return h


def _send_key(self):
    """(key, terms): send_hamiltonian()'s cache key, and the term list to
    send (None for a Hamiltonian that is already an MPO, a StaticOperator,
    whose handle closes the key instead: the handle and not its id, which
    a later MPO could take once this one is freed)."""
    from .multioperatortk.staticoperator import StaticOperator
    base = (self.maxm,self.nsweeps,self.cutoff,self.noise,
            max(self.maxm,self.mpomaxm),ramp_key(self),sector_key(self),
            method_key(self))
    if isinstance(self.hamiltonian,StaticOperator):
        return base+(own_hamiltonian(self).cpp_handle,),None
    terms = self.hamiltonian.to_terms(native_strings=native_strings(self))
    return base+(terms,),terms


# Above this many F factors in the explicit Jordan-Wigner strings of its
# hoppings and pairings, the Hamiltonian of a v3 session keeps the names
# C and Cdag of those terms (native_strings below).
NATIVE_STRING_FACTORS = 10000


def native_strings(self):
    """True when the Hamiltonian goes to the v3 session with the names of
    its two-fermion terms kept (MultiOperator.to_terms(native_strings=)).

    ITensor's svdMPO keys its partial terms by their whole operator
    string, so an explicit string of span s costs it about s^2: the
    32020 terms of a Gaussian-basis Hamiltonian on 128 orbitals (2.76
    million factors) took 90 s to build and 18 s with the names kept, the
    same MPO dimension and the same energy to the solver noise. A name
    that starts with C is fermionic in ITensor's AutoMPO, which inserts
    the F string itself, and on a spinless fermion site (FermionSite,
    type 0) C, Cdag and F are the local matrices dmrgpy's own strings are
    made of; for a parity-even product the two give the same operator.
    So it is taken only on v3, only when every site is a spinless
    fermion (F on every site a string crosses), and only above
    NATIVE_STRING_FACTORS, so that the MPO of a short-range Hamiltonian
    is built exactly as before; the switch is for the whole Hamiltonian,
    since a mixture of both forms would split the channels of the MPO. A
    parity-odd term and a four-fermion term keep the explicit string in
    any case, and so does every operator other than the Hamiltonian of
    the session."""
    if self.itensor_version != 3:
        return False
    if any(s != 0 for s in getattr(self, "sites", [1])):
        return False
    total = 0
    for term in self.hamiltonian.op:
        if len(term) == 3 and term[1][0] in ("C", "Cdag") \
                and term[2][0] in ("C", "Cdag"):
            total += max(abs(term[1][1]-term[2][1])-1, 0)
    return total > NATIVE_STRING_FACTORS


def hamiltonian_on_session(self):
    """True when self.hamiltonian, under the current solver parameters, is
    what this chain last sent to its current session, i.e. when
    send_hamiltonian() would not re-send it."""
    return _sent(self,_send_key(self)[0])


def constant_free_mpo(self):
    """The MPO of the chain's Hamiltonian, a MultiOperator, without its
    constant terms, on a v3 or "python" session that holds it: the one the
    session solves with when H has no constant, one built from the terms
    of H otherwise, None when H is only a constant."""
    h,s = self.hamiltonian,self._session
    if coefficient_scale(h)[1]==0: return s.hamiltonian_mpo()
    terms = [t for t in h.to_terms(native_strings=native_strings(self))
             if any(name!="Id" for (name,_) in t[1])]
    if not terms: return None
    s.set_mpomaxm(max(self.maxm,self.mpomaxm))
    return s.build_operator(terms)


def two_layer_variance(session,H,x):
    """(<(H-E)^2>, E), E = <H>, of the handle x and the MPO H on a session
    (v3), as <H H> - 2E<H> + E^2 with two layers of H and nothing truncated.
    Its rounding is that of terms of order E^2."""
    nrm = session.overlap(x,x).real
    e = session.overlap_aMb_operator(x,H,x).real/nrm
    var = session.operator_set_matrix_element([(1.0,[H,H]),(-2.0*e,[H])],
            e*e,x,x).real/nrm
    return var,e


def session_energy_variance(self,h,wf):
    """<(H-<H>)^2> of wf, a state of this chain, from the MPO of H that the
    session holds: no MPO of H-E is built and H is not applied to the state
    (vev.energy_variance does both). None where this does not apply, and the
    caller then takes vev.energy_variance: a backend other than v3 and
    "python", an h that is not the Hermitian MultiOperator the session
    solves with under the present parameters, and on v3 a variance that is
    not above the rounding of the contraction (VARIANCE_ROUND_TOL; the
    "python" session has its own accurate route there)."""
    if self.itensor_version not in (3,"python") or not _on_session(self):
        return None
    if h is None or h is not self.hamiltonian: return None
    scale = coefficient_scale(h)[0]
    if not scale: return None # an H set as an MPO, or a constant
    if not hamiltonian_on_session(self) or not self.is_hermitian(h):
        return None
    x = unit_copy(wf).cpp_handle
    s = self._session
    if self.itensor_version=="python":
        return s._energy_fluctuation(x,s.hamiltonian_mpo())
    from .pyitensor.chain import VARIANCE_ROUND_TOL
    var,e = two_layer_variance(s,constant_free_mpo(self),x)
    return var if var>VARIANCE_ROUND_TOL*max(scale,abs(e))**2 else None


def _sent(self,key):
    cache = getattr(self,'_session_ham_cache',None)
    return (cache is not None and cache[0] is self._session
            and cache[1]==key)


def ground_state_on_session(self):
    """Make sure the ground state every session correlator reads is the
    chain's current one, on both sides, and that the session has the
    Hamiltonian; call it before driving the session directly.

    Four cases. A state that is current and whose Hamiltonian is the
    session's costs nothing, no session call at all, so a repeated
    correlator on a solved chain does not re-sweep. A state that is current,
    of the same H, which the session holds as another setting built it (an
    evolution at another maxm, and maxm put back), goes to the session again
    with that H, unswept: a sweep would replace a state set by hand, or one
    promoted out of a sector, by the ground state. A state the caller
    injected (set_gs(), set_initial_wf()) is handed to the session by
    get_gs() through gs_energy_single(), unswept. And a state that is
    stored but was computed for a Hamiltonian the session no longer
    has (set_hamiltonian(restart=False)) is solved again, warm-started
    from the session's previous state on v2/v3 and from a random one on
    "python", whose session drops its state when the terms change (2026-09
    audit, finding 2), since the session answers with the Hamiltonian it
    holds.

    This replaces the set_initial_wf(self.wf0) that every correlator used
    to open with, the trigger of the file-based backend's hand-off of the
    stored state to the C++ program. The pybind port kept the trigger and
    dropped the hand-off, so the line only reset computed_gs and the
    next get_gs() put the session's own solved state back over whatever
    set_gs() had set (2026-09-24b hole hunt, finding 11), or, after a
    set_wavefunction() had dropped the session's energy, ran a real
    sweep from it (finding 13)."""
    if gs_is_current(self):
        key = _send_key(self)[0]
        sent = getattr(self,"_session_ham_cache",None)
        terms = _terms_of_state(self)
        if terms is None and sent is not None and sent[0] is self._session:
            terms = sent[1][-1]
        if terms is not None and terms==key[-1]: # the state is for this H
            if not _sent(self,key):
                _session_parameters(self)
                send_hamiltonian(self)
                self._session.set_wavefunction(
                        detached_copy(self.wf0).cpp_handle)
            free_band_edge(self)
            warn_unconverged(self)
            return
        self.computed_gs = False # the stored state is not for this H
    self.get_gs()
    send_hamiltonian(self)
    free_band_edge(self)


def gs_energy_single(self,wf0=None,reconverge=None,maxde=None,maxdepth=5):
    """
    Return the ground state energy via the in-process session
    (mpscpp2/mpscpp3's chain_session.h Chain, or pyitensor's): the
    Hamiltonian, sweep parameters and wavefunction are passed as in-memory
    arguments to self._session.

    Where the answer comes from, in order of precedence:

    - wf0=, an explicit start: a unit-norm copy (unit_copy()) is handed to
      the session and swept from, or taken unswept with reconverge=False;
    - a state the caller injected (mark_injected()): taken unswept, with
      e0 = <wf|H|wf>, after set_gs()/set_initial_wf(), and swept from after
      set_initial_wf_guess() or with reconverge=True;
    - otherwise the session's own state: its cached energy when it has one
      under the current Hamiltonian and parameters (skip_dmrg_gs, which
      reconverge=True overrides), a sweep from it when it does not. The
      eigenvector of gs_energy_generalized() is dropped first, and the
      solve starts fresh: that state can lie in another sector of a charge
      H conserves than E0 does, and a sweep from it can stay there.
      reconverge=True and set_hamiltonian(H, restart=False) still sweep
      from it.

    maxde= is a tolerance on the energy fluctuation PER SITE,
    ||(H-<H>)|psi>||/ns, the intensive quantity, so gs_energy_fluctuation(),
    which returns the total ||(H-<H>)|psi>||, is to be divided by ns before
    it is compared with it. While the per-site value exceeds maxde, maxm is
    doubled and the state refined with two sweeps, at most maxdepth times;
    the refined energy is returned and the refined state kept. A state still
    above maxde after that warns, and gs_certificate keeps the fluctuation
    reached (check_fluctuation()).
    """
    supplied = True
    guess = True # a start the caller gave, whose block is his choice
    if wf0 is not None:
        mode = "skip" if reconverge is False else "reconverge"
        start = unit_copy(_own_mps(self,wf0)) # the ray, as a set state is (finding 1)
    else:
        mode = pending_injection(self)
        start = self.wf0
        if mode is not None and len(self._gs_injected)>2:
            supplied = self._gs_injected[2]
        # a sweep asked for by name starts from the state also when no read
        # has taken it yet
        if mode=="skip" and reconverge is True: mode,guess = "reconverge",False
        # a start that the library left (set_hamiltonian(H, restart=False), a
        # switch of backend, a copy) is not a choice of the block either
        if mode is None or not supplied or len(self._gs_injected)>3:
            guess = False
    if mode=="skip":
        out = _take_injected_state(self,start,supplied=supplied)
    else:
        _session_parameters(self)
        # Only re-send the Hamiltonian when it (or the MPO bond dimension it
        # is built with) actually changed since the last send to this same
        # session: the session's set_hamiltonian() invalidates its energy
        # and band-edge caches unconditionally, so an unconditional re-send
        # here turned every get_dynamical_correlator() call's internal
        # ground-state re-verification into a real warm re-sweep and forced
        # KPM to redo its band-edge DMRG on every call even with an
        # unchanged Hamiltonian. Keying on the session object itself (by
        # reference) makes the cache self-invalidating whenever a fresh
        # Chain is created (setup_cpp/setup_python/__deepcopy__); comparing
        # the to_terms() output (not the MultiOperator identity) catches
        # in-place mutation of self.hamiltonian. Every solver parameter that
        # a re-run would pick up (maxm, nsweeps, cutoff, noise, and the MPO
        # bond dimension the Hamiltonian is built with) is part of the key:
        # the session's energy cache survives a skipped re-send, so a user
        # bumping any of these between bare gs_energy() calls must get a
        # fresh solve, not the cached energy computed under the old params.
        # A Hamiltonian that is already an MPO (a StaticOperator, e.g. from
        # toMPO() and MPO algebra) is handed to the session directly -- it
        # has no symbolic term list to key a cache on, and building one
        # would defeat the point of having assembled it as an MPO. Identity
        # of the handle plus the solver parameters is the cache key instead.
        send_hamiltonian(self) # precondition: H on the session (see above)
        if wf0 is not None: self._gs_block_open = True
        elif (mode is None and self.itensor_version=="python"
                and self._session.wf0 is None): # a fresh start
            self._gs_block_open = False
        if mode=="reconverge":
            # after send_hamiltonian, which on "python" drops the session's
            # state when the terms changed (2026-09 audit, finding 2)
            self._session.set_wavefunction(detached_copy(start).cpp_handle)
            skip = False
        elif reconverge is not None: skip = not reconverge
        else: skip = self.skip_dmrg_gs
        if (mode is None and reconverge is not True
                and generalized_state(self) and _warm_start(self) is None):
            self._session.clear_wavefunction() # no start for H, see above
        if not skip: _sector_method(self,warn=True)
        out = self._session.gs_energy(skip_dmrg=skip)
        self.e0 = out # store ground state energy
        self.sites_from_file = True
        self.gs_from_file = True
        self.skip_dmrg_gs = True
        # the solve's own result, the session's state already: assigned,
        # not injected (mark_injected() is for the public setters only)
        self.wf0 = mps.MPS(MBO=self,cpp_handle=self._session.gs_wavefunction()).copy()
        self._gs_injected = None
        self._gs_supplied = False
        # the sweep check, except inside the maxde= refinement below, whose
        # two warm sweeps are judged by the fluctuation instead.
        # With maxde= the fluctuation below judges the state, so the sweep
        # check keeps its certificate and does not warn
        if not getattr(self,"_gs_refining",False):
            # the frozen spins first: a miss is solved again, and the sweep
            # check below then reads the solve whose state is kept
            out = check_frozen_charge(self,out)
            if not guess or getattr(self,"conserved_sector",None):
                out = check_product_bound(self,out)
            if not guess:
                out = check_sector_blocks(self,out)
                self._gs_block_open = False
            check_sector_solve(self,out)
            if maxde is None: check_gs_convergence(self)
            else:
                with seed_solve(self): check_gs_convergence(self)
            if self.gs_certificate is not None:
                self.gs_certificate["frozen_charge"] = getattr(self,
                        "_gs_frozen_weight",None)
    self.computed_gs = True # ground state has been computed
    self._gs_solver_key = solver_key(self) # ...under these parameters
    if maxde is not None: # enforce a maximum fluctuation in the energy
      # the variance of the state itself, not of its truncation to maxm
      # (2026-09-24c audit, finding 7), and per site: maxde is a
      # fluctuation per site, while gs_energy_fluctuation() is the total
      var = session_energy_variance(self,self.hamiltonian,self.wf0)
      if var is None:
          from . import vev as _vev
          var = _vev.energy_variance(self,self.hamiltonian,wf=self.wf0)
      de = np.sqrt(abs(var))/self.ns # normalize by the number of sites
      self._gs_fluctuation = (de,self.maxm) # the innermost call writes last
      refining = getattr(self,"_gs_refining",False)
      if de>maxde and maxdepth>0: # if a maximum energy fluctuation
          maxm,nsweeps = self.maxm,self.nsweeps
          noise = self.noise
          ramp = self.bond_ramp
          # labelled: the bare "Energy fluctuation =" read as the total
          # gs_energy_fluctuation() returns, ns times this number
          print("Energy fluctuation per site = ",de,maxm)
          self.maxm = maxm*2
          self.nsweeps = 2 # just two sweeps
          self.noise = 0.0
          # No bond ramp here: this is a deliberate, already-warm
          # refinement of a converged state at doubled maxm over just two
          # sweeps, so there is no cheap-early-sweep phase to win and
          # spending one of the two sweeps below the target bond dimension
          # would simply halve what the retry does.
          self.bond_ramp = False
          self._gs_refining = True # no sweep check on the refinement
          try:
              gs_energy_single(self,maxde=maxde,reconverge=True,
                      maxdepth=maxdepth-1) # execute again
          finally:
              self._gs_refining = refining
              mpo_cap = max(self.maxm,self.mpomaxm) # what the refined solve built H with
              self.maxm = maxm
              self.nsweeps = nsweeps # restore
              self.noise = noise
              self.bond_ramp = ramp
          self.computed_gs = True # ground state has been computed
          self._gs_solver_key = solver_key(self) # ...under these parameters
          # The session holds the refined state and its energy, and H built
          # at the same MPO cap, so record it as sent under the restored
          # parameters: left keyed on the doubled maxm, the next correlator
          # saw a Hamiltonian that was not on the session and re-solved at
          # the original maxm, discarding the refinement (2026-09-24c audit,
          # finding 6). Re-sending instead would drop the session's energy
          # cache and sweep the refined state at the original maxm anyway.
          if mpo_cap==max(self.maxm,self.mpomaxm):
              self._session_ham_cache = (self._session,_send_key(self)[0])
          out = self.e0 # the refined energy, the one left on the chain
      # the state is judged by its fluctuation, once, at the end
      if not refining:
          de,reached = self._gs_fluctuation
          check_fluctuation(self,de,maxde,reached)
    if guess and mode!="skip" and not getattr(self,"_gs_refining",False):
        self._gs_no_edge = self.wf0 # see free_band_edge()
    return out # return energy


def free_band_edge(self):
    """Make the session solve for the lower band edge of H when the state it
    holds was swept from a start of the caller. That solve can have stayed in
    the block of its start, so its energy, which the session takes for the
    edge, can be far above it: the KPM moments diverge then. Call it before a
    session method that reads the band edges. The energy is dropped here and
    not at the end of the solve, whose sweep record goes with it."""
    if getattr(self,"_gs_no_edge",None) is None: return
    if self._gs_no_edge is self.wf0 and _on_session(self):
        # without an energy, minimum_energy() solves from a fresh start
        self._session.set_wavefunction(detached_copy(self.wf0).cpp_handle)
    self._gs_no_edge = None


def mark_warm_start(self):
    """Record that the stored state is to be the warm start of the next
    julia_live solve: set_hamiltonian(H, restart=False) calls it. The
    session backends keep their own state across that call, and julia_live
    has none, so without the mark its next solve started from a random MPS
    and restart=False did nothing there. The mark holds the state itself
    and counts only while self.wf0 is that object, so restart() (which
    sets wf0 to None) and any solve or setter retire it."""
    self._gs_warm = self.wf0


def _warm_start(self):
    """The state mark_warm_start() recorded, while it is still the chain's,
    or None."""
    w = getattr(self,"_gs_warm",None)
    if w is None or w is not self.wf0: return None
    return w


def _gs_energy_julia(self,wf0=None,reconverge=None,maxde=None,maxdepth=5):
    """gs_energy() of a Hermitian H on julia_live, with
    gs_energy_single()'s precedence: an explicit wf0= (swept from, or taken
    unswept with reconverge=False), then a state the caller injected
    (taken unswept, with e0 = <wf|H|wf>, after set_gs()/set_initial_wf(), swept from after
    set_initial_wf_guess()), then the stored state when reconverge=True
    asks for a sweep from it or set_hamiltonian(H, restart=False) left it
    as the warm start (mark_warm_start()), then a solve from that
    backend's own random start. Both branches used to call get_gs_dmrg()
    directly, so the mark was never read and every setter was dropped
    (2026-09-24b hole hunt, finding 12, recorded there as open for
    julia_live). The caller's state is not moved: get_gs_dmrg() hands the
    solver a Julia-side copy, and ITensorMPS's dmrg() sweeps a copy of
    that again (dmrg.jl, psi = copy(psi0)). reconverge=False without wf0=
    is a plain call, as on the session backends, whose stored answer
    stored_answer_holds() hands back when it is current.

    maxde= is gs_energy_single()'s tolerance on the energy fluctuation per
    site, with the same refinement: while ||(H-<H>)|psi>||/ns exceeds it,
    maxm is doubled and the state swept twice from where it is, without
    noise or ramp, at most maxdepth times, and the refined energy is
    returned, with the same warning and certificate when it ends above
    maxde.

    A solve records its solver key, as gs_energy_single() does, so that a
    stored state is current only under the parameters it was solved with:
    none was recorded here, and gs_is_current() reads a missing key as
    "nothing to hand it to", so a convergence ramp over maxm on one chain
    returned the first energy every time (-3.194321 at maxm 2, 4 and 16 on
    an 8-site Heisenberg chain; 2026-09-25 open items, "Left open").

    A call that reaches here on a current chain with nothing to sweep from
    (maxde= alone, or with reconverge=False) keeps the stored state and
    energy, as skip_dmrg_gs does on the session backends, so that maxde=
    refines the stored state and a fluctuation already below maxde hands
    it back unchanged. The state of gs_energy_generalized() is not one to
    refine, and the call solves from the random start, as on the session
    backends.

    Only a cold solve, from the random start, marks its energy
    as H's lower band edge (mark_lower_edge()), which the julia_live KPM
    window reads. A warm start (wf0=, reconverge=True, restart=False, a
    guess) can stay in an eigenstate of an old Hamiltonian that is also
    one of H, and julia_live has no quantum numbers to keep it out, so the
    window then solves for its own edge. The maxde= refinement keeps the
    mark only if the state it refines carried it."""
    supplied = True
    if wf0 is not None:
        mode = "skip" if reconverge is False else "reconverge"
        start = unit_copy(_own_mps(self,wf0)) # the ray, as a set state is (finding 1)
    else:
        mode = pending_injection(self)
        start = self.wf0
        if mode is not None and len(self._gs_injected)>2:
            supplied = self._gs_injected[2]
        if mode is None and self.wf0 is not None and (reconverge is True
                or _warm_start(self) is not None):
            mode = "reconverge" # from the stored state, see above
        elif (mode is None and gs_is_current(self)
                and not generalized_state(self)):
            mode = "stored" # keep it, as skip_dmrg_gs does, see above
    cold = mode is None # a solve from the random start, see above
    if mode=="stored":
        out = self.e0
    elif mode=="skip":
        out = _take_injected_state(self,start,supplied=supplied)
    else:
        from .mpsjulialive.groundstate import get_gs_dmrg
        out,wf = get_gs_dmrg(self,wf0=start if mode=="reconverge" else None)
        # the solve's own result: assigned, not injected
        self.wf0 = wf
        self.e0 = out
        self._gs_injected = None
        self._gs_supplied = False
        self._gs_warm = None
        self._gs_solver_key = solver_key(self) # see gs_is_current
        self.gs_certificate = None # that of an earlier maxde=
        if cold: mark_lower_edge(self)
        # the sweep check, as in gs_energy_single(): with maxde= the
        # fluctuation below judges the state
        if not getattr(self,"_gs_refining",False):
            if maxde is None: check_gs_convergence(self)
            else:
                with seed_solve(self): check_gs_convergence(self)
    if maxde is not None: # gs_energy_single()'s refinement, see above
        edge = e0_is_lower_edge(self) # kept only if the state carried it
        from . import vev as _vev
        de = np.sqrt(abs(_vev.energy_variance(self,self.hamiltonian,
                wf=self.wf0)))/self.ns
        self._gs_fluctuation = (de,self.maxm)
        refining = getattr(self,"_gs_refining",False)
        if de>maxde and maxdepth>0:
            maxm,nsweeps,noise = self.maxm,self.nsweeps,self.noise
            ramp = self.bond_ramp
            print("Energy fluctuation per site = ",de,maxm)
            self.maxm = maxm*2
            self.nsweeps = 2 # just two sweeps
            self.noise = 0.0
            self.bond_ramp = False # a warm refinement, see gs_energy_single
            self._gs_refining = True
            try:
                _gs_energy_julia(self,reconverge=True,maxde=maxde,
                        maxdepth=maxdepth-1)
            finally:
                self._gs_refining = refining
                self.maxm = maxm
                self.nsweeps = nsweeps # restore
                self.noise = noise
                self.bond_ramp = ramp
            self.computed_gs = True
            self._gs_solver_key = solver_key(self) # ...under these parameters
            if edge: mark_lower_edge(self)
            out = self.e0 # the refined energy, the one left on the chain
        if not refining: # judged once, at the end
            de,reached = self._gs_fluctuation
            check_fluctuation(self,de,maxde,reached)
    return out


def _nh_solver_keywords(kwargs):
    """The keywords of gs_energy() that the non-Hermitian solvers read
    (krylovdim=, restarts=, tol=, ntries=; H=, which they refuse with the
    reason). reconverge= and maxdepth= are met by a solve, which takes no
    start state there. maxde= is refused, since the fluctuation of a right
    eigenvector is not the measure of convergence there, and so is any
    other keyword, as on the Hermitian route."""
    if kwargs.get("maxde") is not None:
        raise TypeError("gs_energy(maxde=...) refines a Hermitian ground "
                "state by its energy fluctuation; this Hamiltonian is not "
                "Hermitian, use tol=, the residual of the pair")
    read = ("krylovdim","restarts","tol","ntries","H")
    unknown = [k for k in kwargs if k not in read
               and k not in ("wf0","reconverge","maxde","maxdepth")]
    if unknown:
        raise TypeError("gs_energy() on a non-Hermitian Hamiltonian got "
                "unexpected keyword argument(s) %s; it reads tol=, ntries=, "
                "krylovdim= and restarts=" % ", ".join(sorted(unknown)))
    return {k:v for k,v in kwargs.items() if k in read}


@contextmanager
def _kept_on_error(self):
    """A solve that does not end (an error of the session, a KeyboardInterrupt)
    leaves the chain with the state it held, on the session too. A sweep runs
    in place there, so the session was left with a half swept state or with
    none, and the next correlator measured that one, or a new ground state,
    where vev() measured the state of the chain."""
    old = {k:self.__dict__[k] for k in ("wf0","e0","computed_gs",
            "gs_certificate","skip_dmrg_gs","gs_from_file","_gs_injected",
            "_gs_supplied","_gs_solver_key","_gs_sweeps_unconverged",
            "_gs_sector_wrong","_gs_block_open","_gs_no_edge","_gs_terms",
            "_gs_record_kept")
            if k in self.__dict__}
    current = gs_is_current(self)
    try: yield
    except BaseException:
        sent = getattr(self,"_gs_terms",None)
        self.__dict__.update(old)
        # a solve that sent another H to the session (Spinon_Chain) left the
        # H of the old state in the mark
        if sent is not None and _terms_of_state(self) is None:
            self._gs_terms = sent
        if _on_session(self):
            if current and self.wf0 is not None:
                self._session.set_wavefunction(
                        detached_copy(self.wf0).cpp_handle)
            else: self._session.clear_wavefunction()
        raise


def gs_energy(self,**kwargs):
    check_dmrg_method(self) # "CBE" exists on "python" only
    # a chain with no Hamiltonian is refused, naming set_hamiltonian(),
    # inside is_hermitian() (require_hamiltonian())
    if self.is_hermitian(self.hamiltonian): # put a check for Hermitian
        if self.itensor_version in (2,3,"python"): # C++ or pure-Python version
            with _kept_on_error(self): return gs_energy_single(self,**kwargs)
        elif self.itensor_version=="julia_live":
            return _gs_energy_julia(self,**kwargs)
        else: raise NotImplementedError("gs_energy is not implemented for "
                "itensor_version=%r" % (self.itensor_version,))
    else: # non-Hermitian excited states
        # the name is checked before the backend branch: on julia_live a
        # mistyped one ran Julia's NH-DMRG silently
        method = getattr(self,"nh_gs_method","imaginary_time")
        if method not in ("imaginary_time","filter","nhdmrg"):
            raise ValueError("nh_gs_method must be 'imaginary_time', "
                    "'filter' or 'nhdmrg' (got %r)" % (method,))
        if self.itensor_version in (2,3,"python","julia_live"):
            if kwargs.get("wf0") is not None:
                # NH-DMRG takes no start state, so an explicit wf0= can
                # only be taken as it is; gs_energy_nhdmrg() used to drop
                # it as an unknown keyword and re-solve, so the call
                # returned the NH-DMRG energy with |<x|wf0>|^2 = 0.02 to
                # 0.11 for a random x on a 4-site chain
                if kwargs.get("reconverge") is not False or len(kwargs)>2:
                    raise TypeError("gs_energy(wf0=...) on a non-Hermitian "
                            "Hamiltonian: NH-DMRG takes no start state, so "
                            "a state to sweep from cannot be honoured; pass "
                            "reconverge=False (and nothing else) to take it "
                            "unswept (normalized), as set_gs() does")
                return _take_injected_state(self,kwargs["wf0"].copy())
            resolve = kwargs.get("reconverge") is True # a solve, asked for
            kwargs = _nh_solver_keywords(kwargs)
            if (pending_injection(self)=="skip" and not kwargs
                    and not resolve):
                # set_gs()/set_initial_wf() on a non-Hermitian chain: the
                # state as given, as on the Hermitian route; NH-DMRG takes
                # no start state, so set_initial_wf_guess() still re-solves
                return _take_injected_state(self,self.wf0)
            warn_two_site(self,"The non-Hermitian ground state",
                    "nh_gs_method=%r runs" % (method,))
            if method=="imaginary_time":
                from .nhlevels import gs_energy_imaginary_time
                return gs_energy_imaginary_time(self,**kwargs)
            if method=="filter":
                # experimental while its row of the capability table says so
                from . import capabilities
                capabilities.warn_experimental("nh.filter",
                        what="nh_gs_method='filter'",stacklevel=3)
                if self.itensor_version=="julia_live": # no session here
                    from .mpsjulialive import twin
                    return twin.gs_energy_filter(self,**kwargs)
                from .nhfilter import gs_energy_filter
                return gs_energy_filter(self,**kwargs)
            from .nhdmrg import gs_energy_nhdmrg
            return gs_energy_nhdmrg(self,**kwargs)
        else: # any other backend falls back to Krylov
            es,ws = self.get_excited_states(n=1,**kwargs)
            self.computed_gs = True
            self.e0 = es[0]
            self.wf0 = ws[0].copy() # copy wavefunction
            return self.e0




# The certificate of a generalized solve (gs_energy_generalized): the
# lowest eigenvalue mu of H-lambda*A, zero for the smallest lambda, is
# judged against GENERALIZED_TOL times the coefficient scale of H-lambda*A
# (_generalized_tolerance).
# It is far below the distance between two charge sectors (about 1e-4 of the
# scale at 100 sites of the Heisenberg chain) and above the truncation error
# of a solve. At most GENERALIZED_SOLVES solves of H-lambda*A are made.
GENERALIZED_TOL = 1e-6
GENERALIZED_SOLVES = 5


def _generalized_tolerance(self,A,lam):
    """GENERALIZED_TOL times the coefficient scale of H-lam*A, of which the
    diagonal terms count at most MOVING_SHARE times those that move
    something, as in sweep_tolerance: under a penalty of 1e6 the full scale
    accepted a lambda that was 6 too high."""
    scale = energy_scale(self,lam)+abs(lam)*coefficient_scale(A)[0]
    moving = moving_scale(self)+abs(lam)*_moving_sum(A)
    if moving>0.0: scale = min(scale,MOVING_SHARE*moving)
    return GENERALIZED_TOL*scale


def _generalized_solve(self,A,lam0=None,start=None):
    """(lambda, state) of one self-consistent solve of H|psi>=lambda*A|psi>
    with the backend's solver, from the state start, or from a random one.
    julia_live always starts from a random state, so there lam0 alone
    carries what start knows."""
    if self.itensor_version=="julia_live":
        # no self._session: the whole Lagrange-multiplier iteration runs in
        # one Julia call, see mpsjulialive/generalized.jl
        from .mpsjulialive.generalized import gs_energy_generalized as gsg_jl
        lam,wf = gsg_jl(self,A,lam0=lam0)
        return lam,wf.copy()
    _session_parameters(self)
    # Through the send-cache, so the chain records that H is on the session
    # and the next correlator reads the generalized state instead of solving
    # a plain ground state over it. Before the start is set, since "python"
    # drops its state when the terms change.
    send_hamiltonian(self)
    if start is None: self._session.clear_wavefunction()
    else: self._session.set_wavefunction(detached_copy(start).cpp_handle)
    if self.itensor_version=="python": # pyitensor accepts lam0=None directly
        session_lam0 = lam0
    else: # the compiled v3 binding takes a plain float, NaN meaning "unset"
        session_lam0 = float('nan') if lam0 is None else lam0
    lam = self._session.gs_energy_generalized(A.to_terms(),lam0=session_lam0)
    return lam,mps.MPS(MBO=self,cpp_handle=self._session.gs_wavefunction()).copy()


def _shifted_ground_state(self,A,lam,tol):
    """(mu, phi): the lowest eigenvalue of H-lam*A and its state, from an
    ordinary ground-state solve that starts from a random state. On the
    chain's own session, with H put back on it afterwards, so that phi is
    on the chain's site indices and an H set as an MPO is covered. phi is
    None when H-lam*A vanishes to tol, as for H = c*A."""
    from .multioperatortk.staticoperator import StaticOperator
    H = self.hamiltonian
    if isinstance(H,StaticOperator): K = H + self.toMPO(A)*(-float(lam))
    else:
        K = H + A*(-float(lam))
        s,c = coefficient_scale(K.simplify())
        if s+abs(c)<=tol: return 0.0,None
    julia = self.itensor_version=="julia_live"
    stored = (self.wf0,self.e0,self.computed_gs)
    self.hamiltonian = K # what both solvers below read
    try:
        if julia:
            from .mpsjulialive.groundstate import get_gs_dmrg
            mu,phi = get_gs_dmrg(self)
        else:
            _session_parameters(self)
            send_hamiltonian(self)
            self._session.clear_wavefunction()
            mu = self._session.gs_energy(skip_dmrg=False)
            phi = mps.MPS(MBO=self,
                    cpp_handle=self._session.gs_wavefunction()).copy()
    finally:
        self.hamiltonian = H
        if julia: self.wf0,self.e0,self.computed_gs = stored
        else: send_hamiltonian(self)
    return float(np.real(mu)),phi


def _generalized_quotient(self,A,wf):
    """<wf|H|wf>/<wf|A|wf>, an upper bound of the smallest lambda when A is
    positive definite; raises RuntimeError when <wf|A|wf> is not positive."""
    if _on_session(self): a = self.aMb(wf,A,wf)/self.overlap(wf,wf)
    else: a = wf.aMb(A,wf)/wf.dot(wf) # julia_live
    a = float(np.real(a))
    if not a>1e-14: # also a NaN
        raise RuntimeError("gs_energy_generalized: <psi|A|psi> = %g is not "
                "positive, so A is not positive definite"%a)
    return float(np.real(_state_energy(self,wf)))/a


def _certified_generalized(self,A,lam0=None):
    """(lambda, state, certificate) of the smallest generalized eigenvalue.

    lambda is the smallest one exactly when the lowest eigenvalue mu of
    H-lambda*A is zero, and mu<0 comes with a state of lower quotient. The
    sweeps alone cannot tell: when H and A conserve a charge they stay in
    the sector their first sweep fell into, which is that of the plain
    ground state for a start near it, and lambda converges to the lowest of
    that sector. So mu is computed from an independent random start, and
    while it is negative the solve goes on from its state phi; the lower of
    the quotient of phi and of what the solve makes of it is kept, so each
    round lowers lambda, also where the solve cannot hold on to phi
    (julia_live, the noise of v3). mu>0 says that this start stopped above
    the state held, and another one is drawn, twice at most."""
    lam,wf = _generalized_solve(self,A,lam0=lam0)
    cert = dict(mu=None,tol=None,converged=False,solves=0,restarts=0)
    misses = 0
    while cert["solves"]<GENERALIZED_SOLVES and misses<=2:
        tol = _generalized_tolerance(self,A,float(lam))
        mu,phi = _shifted_ground_state(self,A,lam,tol)
        cert["solves"] += 1
        cert["mu"],cert["tol"] = mu,tol
        if abs(mu)<=tol:
            cert["converged"] = True
            break
        if not mu<0.0: # stopped above the state held (or a NaN)
            misses += 1
            continue
        q = _generalized_quotient(self,A,phi) # lam + mu/<phi|A|phi>
        if not q<lam: break # mu is within the error of the contractions
        new,wfnew = _generalized_solve(self,A,start=phi,lam0=q)
        if not new<q: new,wfnew = q,phi
        lam,wf = new,wfnew
        cert["restarts"] += 1
    return lam,wf,cert


def _generalized_message(cert):
    return ("the generalized eigenvalue is not certified as the smallest "
            "one: the lowest eigenvalue of H-lambda*A found from %d "
            "independent starts is %.3e, not zero to %.1e; lambda and the "
            "state are returned as they are. Raise nsweeps or maxm."
            %(cert["solves"],cert["mu"],cert["tol"]))


def _generalized_ed(self,A):
    """gs_energy_generalized() on ED: the lowest eigenpair of the dense
    matrices, in the conserved sector when there is one, for a non-Hermitian
    H the one of smallest real part (algebra.eigen_order). The eigenvector
    becomes the state of the ED object, as after set_gs()."""
    import scipy.linalg as sla
    from .algebra import algebra
    from .edtk.edchain import State,EDOperator,edoperator_matrix
    from .multioperator import obj2MO
    ed = self.get_ED_obj()
    if isinstance(A,EDOperator):
        aop = edoperator_matrix(ed,A)
        ascale = float(abs(aop).max())
    else:
        aop = ed.MO2matrix(obj2MO(A))
        ascale = coefficient_scale(obj2MO(A))[0]
    h = np.asarray(algebra.todense(ed.get_hamiltonian()))
    a = np.asarray(algebra.todense(aop))
    w = sla.eigvalsh(a)
    if not w[0]>1e-13*np.max(np.abs(w)):
        raise RuntimeError("gs_energy_generalized: the lowest eigenvalue of "
                "A is %g, so A is not positive definite"%w[0])
    if not algebra.is_hermitian(h):
        # A = L L^dag, and y = L^dag v solves the plain problem of
        # L^-1 H L^-dag
        L = sla.cholesky(a,lower=True)
        m = sla.solve_triangular(L,h,lower=True)
        m = sla.solve_triangular(L,m.conj().T,lower=True).conj().T
        lam,y = sla.eig(m)
        k = algebra.eigen_order(lam)[0]
        lam,v = complex(lam[k]),sla.solve_triangular(L.conj().T,y[:,k])
        v = v/np.linalg.norm(v)
        res = float(np.linalg.norm(h@v - lam*(a@v)))
        tol = GENERALIZED_TOL*(energy_scale(self,lam)
                +abs(lam)*ascale)
        set_gs(self,State(v.astype(np.complex128),ed))
        self.lam_generalized = lam
        self.generalized_certificate = dict(residual=res,tol=tol,
                converged=res<=tol,solves=1,restarts=0)
        return lam
    lam,v = sla.eigh(h,a,subset_by_index=[0,0])
    lam = float(lam[0])
    mu = float(sla.eigvalsh(h-lam*a,subset_by_index=[0,0])[0])
    tol = GENERALIZED_TOL*(energy_scale(self,lam)
            +abs(lam)*ascale)
    set_gs(self,State(v[:,0].astype(np.complex128),ed))
    self.lam_generalized = lam
    self.generalized_certificate = dict(mu=mu,tol=tol,
            converged=abs(mu)<=tol,solves=1,restarts=0)
    return lam


def gs_energy_generalized(self,A,lam0=None,mode="DMRG"):
    """Smallest generalized eigenvalue lambda solving H|psi>=lambda*A|psi>
    for this chain's own Hamiltonian (self.hamiltonian, already set via
    set_hamiltonian()) and a Hermitian positive-definite metric operator
    A (a MultiOperator, same calling convention as vev()). Stores the
    resulting wavefunction as this chain's ground state, mirroring
    gs_energy_single()'s own wf0 handling.

    Implemented for itensor_version="python" (pyitensor/dmrg.py's
    dmrg_generalized()), itensor_version=3 (mpscpp3/chain_session.h's
    Chain::gs_energy_generalized, a line-for-line port of the same
    self-consistent Lagrange-multiplier algorithm against ITensor v3's
    own dmrg()/Sweeps/sum()) and itensor_version="julia_live"
    (mpsjulialive/generalized.jl's get_gs_generalized, the same algorithm
    once more against ITensorMPS.jl's dmrg()/Sweeps/add()) -- see any of
    those docstrings for the derivation. mpscpp2 (itensor_version=2)
    doesn't have this session method yet.

    On ED (mode="ED", or the fallbacks of mode.py, such as v3 below three
    sites) H takes a dense generalized solve of the matrices
    (_generalized_ed), where lam0 is not needed. The eigenvector is then the
    state of the ED object, which every ED reader measures, while
    gs_energy(mode="ED") stays the lowest eigenvalue of H, as after
    set_gs().

    Non-Hermitian self.hamiltonian is dispatched to a separate solver,
    nhdmrg.py's nhdmrg_generalized() (the non-Hermitian, complex-lambda,
    biorthogonal-quotient generalization of NH-DMRG, mirroring how this
    function itself generalizes plain gs_energy()) -- implemented on the
    same "python"/3/"julia_live" set as the Hermitian path above (no
    mpscpp2 support either way).

    The solve starts from a random state, never from the one the chain
    holds, and lambda is certified: the lowest eigenvalue of H-lambda*A,
    from an ordinary ground-state solve with its own random start, must be
    zero. When it is negative the generalized solve goes on from that state,
    and when it does not reach zero lambda is returned with a RuntimeWarning
    (_certified_generalized). The certificate, kept as
    self.generalized_certificate, costs one ground-state solve at the
    chain's maxm and nsweeps, about as much as the generalized solve itself,
    and each continuation costs both again. The non-Hermitian route draws
    its own start and has the residual of its pair as certificate instead.

    Returns lambda, which is also kept as self.lam_generalized. The chain's
    state afterwards is the generalized eigenvector wg, and its energy
    self.e0 is wg's own, <wg|H|wg>/<wg|wg> (the biorthogonal
    <psil|H|psir>/<psil|psir> on the non-Hermitian route), the energy a
    state set with set_gs(wg) gets. lambda is not an energy of wg, nor in
    general an energy at all (A = c*1 gives lambda = E0/c), and e0 used to
    be lambda: KPM, CVM, ROOTN and TDZ, which measure from e0, put wg's
    lines lambda - <wg|H|wg> away from where TD and EX, which measure from
    <wg|H|wg>, put them, so for A = 2*Id, where wg is the plain ground
    state, the default KPM had a line at negative frequency (2026-09-25b
    hole hunt, finding 8). A bare gs_energy() afterwards returns that
    <wg|H|wg> (it returned lambda before that fix).

    CAVEAT: self.wf0 afterwards is an eigenvector of the *shifted* problem
    H-lambda*A (or its biorthogonal NH counterpart), not a plain eigenstate
    of self.hamiltonian alone, and every method that reads the chain's
    state -- any dynamical/KPM correlator, NH-KPM (nonhermitian/kpm.py) --
    measures wg, exactly as after set_gs(wg). get_excited_states() does not: it
    solves the levels from the ground state of H (excited._levels_of_a_copy).
    That is what happens on every chain: the
    solve records H as sent, on both the Hermitian and the non-Hermitian
    route, so a correlator reads the generalized state whether or not the
    chain was solved before. submode="SECTOR", which measures the ground
    state of one sector, refuses unless wg is that state. For the plain
    ground state instead, restart() and then gs_energy() before using any
    other method that reads self.wf0. A plain solve the stored state does
    not answer (maxm raised, maxde=) starts fresh and not from wg."""
    from .mode import _check_mode
    _check_mode(mode,"mode")
    ed = "ED" in (mode,self.mode) # asked for, not a fallback
    if not ed and self.itensor_version not in (3,"python","julia_live"):
        raise NotImplementedError(
            "gs_energy_generalized is only implemented for "
            "itensor_version=3, 'python' or 'julia_live' so far -- call "
            "chain.setup_cpp(version=3), chain.setup_python() or "
            "chain.setup_julia() first")
    if not ed: warn_two_site(self,"gs_energy_generalized()")
    if self.hamiltonian is None:
        raise RuntimeError("gs_energy_generalized called before set_hamiltonian")
    from .multioperator import isnumber,obj2MO
    from .multioperatortk.staticoperator import symbolic
    A = symbolic(A) # the terms of an MPO of toMPO()
    if isnumber(A): A = obj2MO(A)
    if not self.is_hermitian(A):
        # the solvers assume a Hermitian metric and returned a number that
        # is no generalized eigenvalue for A=1+1j*Sz_0 (-1.86 on v3, -1.37
        # on "python", for an exact -1.709-0.730j)
        raise ValueError("gs_energy_generalized needs a Hermitian positive "
                "definite metric A, and this A is not Hermitian")
    hermitian = self.is_hermitian(self.hamiltonian)
    # where get_mode() falls back to ED, such as 2 sites on v3, so do the
    # readers of the state, which would not see one left as an MPS. NH-DMRG
    # is two-site: on one site nothing moves the state off its random start,
    # and lambda was the Rayleigh quotient of that state, -0.3049 for an
    # exact -0.5.
    to_ed = (self.get_mode(mode=mode)=="ED" or (not hermitian
             and (self.ns<2 or (self._session is None
                                and self.itensor_version!="julia_live"))))
    if to_ed: return _generalized_ed(self,A)
    from .edtk.edchain import EDOperator
    if isinstance(A,EDOperator):
        raise TypeError("gs_energy_generalized: A was built with "
                "toMPO(mode=\"ED\"), which only mode=\"ED\" takes")
    if not hermitian:
        # Non-Hermitian H: dispatch to the NH-DMRG generalized solver
        # (nhdmrg.py's nhdmrg_generalized()/gs_energy_generalized_nhdmrg())
        # -- mirrors gs_energy()'s own non-Hermitian dispatch to NH-DMRG.
        # Without this branch, the local two-site solver in both backends
        # would silently Hermitize its effective-Hamiltonian matrix before
        # diagonalizing, producing a well-defined but physically
        # meaningless "eigenvalue" with no warning at all.
        from .nhdmrg import gs_energy_generalized_nhdmrg
        self.generalized_certificate = None # the Hermitian route's
        return gs_energy_generalized_nhdmrg(self,A,lam0=lam0)
    from . import multioperator
    A = multioperator.obj2MO(A)
    session = _on_session(self)
    current = gs_is_current(self) # the stored state, if the solve fails
    try: lam,wf0,cert = _certified_generalized(self,A,lam0=lam0)
    except Exception:
        # the session gets the chain's own state back, or none
        if session and current and self.wf0 is not None:
            self._session.set_wavefunction(detached_copy(self.wf0).cpp_handle)
        elif session: self._session.clear_wavefunction()
        raise
    # the session holds H (sent last) and gets the state that is returned,
    # which the certificate's solve replaced there
    if session: self._session.set_wavefunction(detached_copy(wf0).cpp_handle)
    # The solve's own result: assigned rather than injected (mark_injected()
    # is for the public setters only).
    self.wf0 = wf0
    self.e0 = _state_energy(self,self.wf0) # not lam, see above
    self.lam_generalized = lam
    self.generalized_certificate = cert
    self.gs_certificate = None # that of a plain solve
    self._gs_injected = None
    self._gs_supplied = False
    self._gs_generalized = wf0 # see generalized_state()
    self._gs_block_open = True # A chose its block, see check_sector_blocks()
    self.computed_gs = True
    self._gs_solver_key = solver_key(self) # see gs_is_current
    # no mark_lower_edge(): e0 is the state's energy, not H's lower edge, so
    # the julia_live KPM window solves for that edge itself
    if not cert["converged"]:
        msg = _generalized_message(cert)
        self._gs_sector_wrong = (self.wf0,msg) # repeated on every reuse
        # stacklevel 3: the caller of Many_Body_Chain's method
        warnings.warn(msg,RuntimeWarning,stacklevel=3)
    return lam




def get_gs_manifold(MBO,n=2,tol=None,nmax=None,**kwargs):
    """Return the ground-state manifold: the eigenstates whose energy is
    within the window w of the lowest one, |E_i - E_0| <= w.

    The window is the one of get_gs_degeneracy (degeneracy.py),
    w = max(tol*s, a): s is the energy scale per site of H
    (degeneracy.level_scale), so the manifold does not change when H is
    multiplied by a number or shifted by a constant, and a is the
    accuracy of the levels (0 on ED, the largest sqrt of the energy
    variance of the DMRG states). tol defaults to DEGENERACY_TOL (1e-3),
    a relative number; it was an absolute energy before 2026-12-06. A
    level between w/2 and 2w sits at the edge of the window and warns
    naming tol.

    The search starts with n states and doubles the request while every
    state found is inside the window, up to nmax states (default
    DEGENERACY_NMAX) and the dimension of the space; a manifold with at
    least nmax members warns naming nmax."""
    from .excited import space_dimension
    from .degeneracy import (DEGENERACY_TOL,DEGENERACY_NMAX,level_scale,
            _level_accuracy)
    if tol is None: tol = DEGENERACY_TOL
    if nmax is None: nmax = DEGENERACY_NMAX
    if not (tol>0.0):
        raise ValueError("get_gs_manifold: tol must be positive, got %r"
                         % (tol,))
    mode = kwargs.get("mode","DMRG")
    dim = space_dimension(MBO,mode=mode)
    cap = max(int(nmax),int(n)) if dim is None else min(max(int(nmax),
            int(n)),dim)
    window = tol*level_scale(MBO)
    nreq = min(int(n),cap)
    while True:
        MBO.excited_variances = None # the n==1 route does not set them
        (es,wfs) = MBO.get_excited_states(n=nreq,**kwargs)
        es = np.array(es) # the masks below need an ndarray
        des = np.abs(es-es[0]) # es[0] is the ground state
        acc = _level_accuracy(MBO,mode,len(es))
        w = window if acc is None else max(window,acc)
        inside = des<=w
        if not np.all(inside): break # a level outside closes the manifold
        if len(es)>=cap:
            if dim is None or cap<dim:
                warnings.warn("get_gs_manifold: all %d states found lie "
                    "within the window %.3g of E0, so the manifold has at "
                    "least %d members; raise nmax (now %d) to search "
                    "further" % (len(es),w,len(es),int(nmax)),
                    RuntimeWarning,stacklevel=3)
            break
        nreq = min(2*nreq,cap)
    edge = (des>0.5*w) & (des<2.0*w)
    if np.any(edge):
        warnings.warn("get_gs_manifold: a level lies %.3g from E0, at the "
            "edge of the window %.3g (tol=%g of the energy scale per site "
            "%.3g); change tol to place it" % (float(np.min(des[edge])),w,
            tol,level_scale(MBO)),RuntimeWarning,stacklevel=3)
    return [wf for (wf,ok) in zip(wfs,inside) if ok]




def set_gs(MBO,wf):
    """Set `wf` as the ground state of the chain.

    On a DMRG backend with a session the state is marked as injected
    (mark_injected()): the next ground-state read hands a copy of it to
    the session and gives it its own energy <wf|H|wf>, unswept, so that
    every consumer -- vev(), the dynamical correlators, whichever of the
    Python-side wf0 or the session's own state they read -- measures the
    state that was set. It used to reach the Python-side wf0 only, and the
    next correlator call put the session's solved state back over it
    (2026-09-24b hole hunt, finding 11). julia_live is marked the same
    way, and read by _gs_energy_julia().

    The state is set as the ray it names, x/||x||, on every backend, ED
    included, so get_gs() hands back the unit vector (see unit_copy() for
    why, and for the zero state, which raises ValueError).

    On a chain that answers by ED (pinned to it, or by a fallback of
    mode.py) an MPS raises TypeError: every reader of that chain takes the
    state of the ED object, and the MPS was dropped without a word. An ED
    state on a DMRG chain is kept on the ED object, and it is the state of
    the calls with mode="ED" alone."""
    mode = wf.mode # get the mode
    if mode=="DMRG": # DMRG mode
        from .mode import resolve_mode
        if resolve_mode(MBO)=="ED": _require_ed_state(wf)
        mark_injected(MBO,wf,reconverge=False)
    elif mode=="ED": # ED mode
        # the ray; every ED reader used to read x as given. A state outside
        # this chain's sector is refused, not stored as this sector's
        # (2026-12-06 hole hunt, edstate-3)
        v = MBO.get_ED_obj().state_vector(unit_copy(wf),"set_gs")
        MBO.ED_obj.computed_gs = True # comptued GS
        MBO.ED_obj.wf0 = v
        # every ED submode measures this state from its own energy, and
        # submode="ED" reads it rather than the dex manifold (2026-09-24c
        # audit, findings 1 and 2); the next ED solve retires the mark
        MBO.ED_obj._injected_state = True

