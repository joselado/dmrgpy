"""submode="TASK": the tangent-space Krylov dynamical correlator
(Kovalska, von Delft and Gleis, arXiv:2510.07279).

The Lanczos recursion runs in the one-site tangent space of the ground-state
MPS rather than on compressed MPS, so the Krylov basis stays orthogonal and
the result is a set of discrete poles w_alpha with weights M_alpha, broadened
here with the house Lorentzian (dynamics.py's module docstring). The method
itself is in pyitensor/task.py, together with its one approximation, the
projection of H onto the tangent space, and the two-site variance that
measures it pole by pole. On itensor_version="python", 3 and
"julia_live"; v3 and julia_live hand their ground-state MPS and MPO site
tensors over as numpy arrays (julia_live through mpsjulialive/arrays.jl)
and the same Python code runs on them.
"""
import numpy as np
from . import operatornames


BACKENDS = ("python",3,"julia_live")

def _check_backend(self,what="get_dynamical_correlator"):
    if self.itensor_version not in BACKENDS:
        raise NotImplementedError(
            "%s: submode=\"TASK\" is implemented on itensor_version="
            "\"python\", 3 and \"julia_live\" only (got itensor_version=%r)"
            %(what,self.itensor_version))


def ground_state(self):
    """Make sure the chain's current ground state is the one the arrays
    are exported from: groundstate.ground_state_on_session on the session
    backends, get_gs() on julia_live, which has no session."""
    if self.itensor_version=="julia_live":
        self.get_gs()
        return
    from .groundstate import ground_state_on_session
    ground_state_on_session(self)


def _julia_mpo(self,op):
    """The Julia MPO of a MultiOperator (mpsjulialive/mpo.py's get_MPO, the
    route of every julia_live operator), or of a term list from
    to_terms(), whose names are already Jordan-Wigner transformed and are
    passed to the same AutoMPO reader as they are."""
    from .multioperator import MultiOperator
    from .mpsjulialive.juliasession import Main, to_julia_strvec
    if isinstance(op,MultiOperator):
        from .mpsjulialive.mpo import get_MPO
        return get_MPO(op,self)
    if len(op)==0: raise ValueError("submode=\"TASK\": an operator with "
            "no terms")
    ls = [str(len(op))]
    for c,factors in op:
        c = complex(c)
        ls.append(str(len(factors)))
        ls.append("  ".join([repr(c.real),repr(c.imag)]
                  +["%s  %d"%(name,int(i)) for name,i in factors])+"  ")
    return Main.toMPO(to_julia_strvec(ls),self.jlsites)


def _julia_arrays(jlarrays):
    return [np.ascontiguousarray(np.asarray(a),dtype=complex)
            for a in jlarrays]


def _julia_state(self):
    """The julia_live ground state, and its site arrays
    (mpsjulialive/arrays.jl), exported as they are, as on v3."""
    from .mpsjulialive.juliasession import Main
    wf = self.wf0
    if wf is None or getattr(wf,"jlmps",None) is None:
        raise RuntimeError("submode=\"TASK\" called before gs_energy")
    return _julia_arrays(Main.mps_site_arrays(wf.jlmps)),wf


def _julia_vev(self,op,wf):
    """<wf|O|wf>/<wf|wf> on julia_live."""
    from .mpsjulialive.juliasession import Main
    num = complex(Main.mps_mpo_mps(wf.jlmps,_julia_mpo(self,op),wf.jlmps))
    return num/complex(Main.inner(wf.jlmps,wf.jlmps)).real


def _julia_mpo_arrays(self,op):
    from .mpsjulialive.juliasession import Main
    return _julia_arrays(Main.mpo_site_arrays(_julia_mpo(self,op)))


def _v3_arrays(session,terms):
    return session.mpo_site_arrays(session.build_operator(terms))


def _python_state(s):
    """The ground state of a "python" session as site arrays, and the
    state itself (the arrays of the chain's state, chain._mps_arrays_lpr)."""
    from .pyitensor.chain import _mps_arrays_lpr
    if s.wf0 is None:
        raise RuntimeError("submode=\"TASK\" called before gs_energy")
    return _mps_arrays_lpr(s.wf0),s.wf0


def session_poles(self,terms_i,terms_j,terms_idag,nkry,variance=False,
        terms_ij=None,pad_bonds=None,expand_bonds=None,expand_rounds=1,
        es=None,delta=None,rounds_info=None,terms_d=None,slope_info=None,
        state_info=None,remedy=None,krylov_info=None):
    """(w, weights, elastic, variances, dim) on the chain's session, which
    must hold the ground state (groundstate.ground_state_on_session).
    With terms_ij, the terms of the product A*B, a sixth entry is
    <GS|A B|GS> on the same state, the sum rule of the weights.
    pad_bonds (None, an int or "full") pads the bonds of the state before
    the recursion, expand_bonds (None or an int) expands them with
    directions from the two-site discarded space of B|GS> and of the first
    Krylov step (pyitensor/task.py's module docstring); not both.
    expand_rounds="auto" runs the rounds with Ritz feeds of
    task.expansion_rounds, which stop on the curve on es at the broadening
    delta, and puts their certificate into the dict rounds_info.

    Both backends call task.correlator_poles here with their exported
    arrays: on "python" the arrays of the chain's state
    (chain._mps_arrays_lpr), on 3 those of the session's own export, on
    julia_live those of mpsjulialive/arrays.jl. On julia_live the operator
    arguments may be MultiOperators instead of terms (_julia_mpo).
    A real H and its state are first taken to a real gauge
    (real_gauge_state with cut=False), so that the Lanczos of a "python" or
    julia_live chain, whose S_y S_y has imaginary site tensors, runs in
    real arithmetic; arrays that are real as exported are used as they are.
    terms_d (None by default), the terms of dH/dx, puts the slope and the
    residual of every pole into the dict slope_info
    (task.correlator_poles, Wd).
    With delta, a state the caller set that is not an eigenstate of H
    (_is_eigenstate) has no elastic line: the poles then hold all of
    <A B> and the elastic entry is 0. Without delta it is taken as an
    eigenstate, with a warning when it is far from one
    (_warn_mixed_state). The dict state_info, when given, gets
    "eigenstate", whether it was taken as one.
    remedy, a function of the poles, their weights, the selected variances
    and the inelastic weight <A B> - elastic, says whether the curve is in
    doubt; the rounds with Ritz feeds then run by themselves
    (task.correlator_poles). It needs terms_ij.
    nkry=None and the dict krylov_info are those of task.correlator_poles."""
    s = self._session
    from .pyitensor import task
    task.check_expansion_keywords(pad_bonds,expand_bonds,expand_rounds)
    if self.itensor_version=="julia_live":
        Ms,wf = _julia_state(self)
        Ws = _julia_mpo_arrays(self,self.hamiltonian)
        Wb = _julia_mpo_arrays(self,terms_j)
        Wadag = (None if terms_idag is None
                 else _julia_mpo_arrays(self,terms_idag))
        Wd = None if terms_d is None else _julia_mpo_arrays(self,terms_d)
        Ms,Ws,_ = real_gauge_state(Ms,Ws,cut=False)
        eigen = _is_eigenstate(self,Ms,Ws,delta)
        if state_info is not None: state_info["eigenstate"] = eigen
        elastic = (_julia_vev(self,terms_i,wf)*_julia_vev(self,terms_j,wf)
                   if eigen else 0.0)
        ab = (None if terms_ij is None
              else complex(_julia_vev(self,terms_ij,wf)))
        ws,wt,var,dim = task.correlator_poles(Ms,Ws,Wb,Wadag,nkry,variance,
                pad_bonds=pad_bonds,expand_bonds=expand_bonds,
                expand_rounds=expand_rounds,es=es,delta=delta,
                rounds_info=rounds_info,Wd=Wd,slope_info=slope_info,
                eigenstate=eigen,remedy=_with_total(remedy,ab,elastic),
                krylov_info=krylov_info)
        if delta is None:
            _warn_mixed_state(self,Ms,Ws,ws,np.abs(wt),POLES_CURE)
        if ab is None: return ws,wt,complex(elastic),var,dim
        return ws,wt,complex(elastic),var,dim,ab
    if self.itensor_version=="python":
        Ms,wf = _python_state(s)
        Ws = task.mpo_arrays(s.H)
        Wb = task.mpo_arrays(s._mpo(terms_j))
        Wadag = (None if terms_idag is None
                 else task.mpo_arrays(s._mpo(terms_idag)))
        Wd = None if terms_d is None else task.mpo_arrays(s._mpo(terms_d))
    else:
        wf = s.gs_wavefunction()
        Ms = s.mps_site_arrays(wf)
        Ws = s.mpo_site_arrays(s.hamiltonian_mpo())
        Wb = _v3_arrays(s,terms_j)
        Wadag = None if terms_idag is None else _v3_arrays(s,terms_idag)
        Wd = None if terms_d is None else _v3_arrays(s,terms_d)
    Ms,Ws,_ = real_gauge_state(Ms,Ws,cut=False)
    eigen = _is_eigenstate(self,Ms,Ws,delta)
    if state_info is not None: state_info["eigenstate"] = eigen
    elastic = s.vev(terms_i,wf)*s.vev(terms_j,wf) if eigen else 0.0
    ab = None if terms_ij is None else complex(s.vev(terms_ij,wf))
    ws,wt,var,dim = task.correlator_poles(Ms,Ws,Wb,Wadag,nkry,variance,
            pad_bonds=pad_bonds,expand_bonds=expand_bonds,
            expand_rounds=expand_rounds,es=es,delta=delta,
            rounds_info=rounds_info,Wd=Wd,slope_info=slope_info,
            eigenstate=eigen,remedy=_with_total(remedy,ab,elastic),
            krylov_info=krylov_info)
    if delta is None: _warn_mixed_state(self,Ms,Ws,ws,np.abs(wt),POLES_CURE)
    if ab is None: return ws,wt,complex(elastic),var,dim
    return ws,wt,complex(elastic),var,dim,ab


def _with_total(remedy,ab,elastic):
    """remedy of session_poles with its last argument, the inelastic weight
    of the sum rule, filled in; None without one."""
    if remedy is None: return None
    return lambda w,x,v: remedy(w,x,v,ab-complex(elastic))


# A state the caller set counts as an eigenstate of H when its energy spread
# sqrt(<H^2>-<H>^2) is below EIGENSTATE_TOL times delta. This is far below
# what a curve shows, and the route for any state gives the same curve on an
# eigenstate, so the value only fixes which of the two runs.
EIGENSTATE_TOL = 1e-3


def _is_eigenstate(self,Ms,Ws,delta):
    """False when the state of the chain was set by the caller (set_gs(),
    set_initial_wf(), gs_energy_generalized()) and is not an eigenstate of
    H. A solve of H is always taken as one, whatever its truncation left,
    and its variance is not computed. Without delta nothing says how close
    to one it has to be, and the answer is True: the elastic weight of
    get_poles is also how the ysr routes find a mixture of two parities."""
    from . import groundstate
    if delta is None or not groundstate.state_supplied(self): return True
    from .pyitensor import task
    sigma2,e = task.state_variance(Ms,Ws)
    # <H^2>-<H>^2 is known to the rounding of <H>^2, which a constant in H
    # makes large; where that hides the answer the state is not taken as an
    # eigenstate, since the route for any state is right for one too
    return bool(sigma2+1e-14*e**2<=(EIGENSTATE_TOL*float(delta))**2)


# A "python" ground state of a real H comes in a complex gauge (its random
# start and its tensors are complex), so its TASK spectrum ran in complex
# arithmetic all the way: task.real_starts gave up at its first line.
# session_spectrum and session_poles rotate the export copy to a real gauge
# before the tangent space is built (real_gauge_state), and the basis is
# then real.
# REAL_GAUGE = False keeps the complex gauge, to compare the two on one
# state.
REAL_GAUGE = True
# The largest part of the state, relative to its norm, that the rotation
# may drop; above it the complex gauge is kept.
REAL_GAUGE_DROP = 1e-6
# With cut=False a channel of H is refused rather than cut at this fraction
# of its bond, the tolerance of the real solve (chain._REAL_MPO_TOL).
REAL_MPO_TOL = 1e-13


def _mps_overlap(As,Bs):
    """<A|B> of two MPS given by their (left, d, right) site arrays."""
    E = np.ones((1,1),dtype=complex)
    for A,B in zip(As,Bs):
        E = np.tensordot(np.tensordot(E,np.conj(A),axes=(0,0)),B,
                         axes=([0,1],[0,1]))
    return complex(E[0,0])


def real_gauge_state(Ms,Ws,cut=True):
    """(arrays, H arrays, dropped): the site arrays Ms of a state rotated
    to a real gauge (nrgmps.real_gauge, weighted by the bond matrices) and
    the MPO arrays Ws of H in a real gauge (task.real_mpo, the same
    operator to rounding), and the norm of the part of the state the
    rotation dropped, relative to its norm, sqrt(1 - |<real|psi>|^2) for
    the normalized states. That part is the imaginary part the solve
    left, since a solved state is real only to the accuracy of the solve;
    it is resolved down to about 1e-8, the square root of the rounding of
    the overlap. Arrays that are real already (the real-arithmetic solve
    of a real H) give them in real storage, the real H and 0.0.
    (Ms, Ws, None), the arrays as given, keeps the complex gauge: with
    REAL_GAUGE off, for a complex H, for a state that is not real up to a
    phase (a member of a degenerate manifold is in general a complex
    mixture of two real states, and real_gauge refuses it), and for a
    dropped part above REAL_GAUGE_DROP. With cut=False also for an H with
    a bond channel below REAL_MPO_TOL of its bond, which task.real_mpo
    would otherwise cut: the poles of a Wilson chain reach down to the
    energy of its weakest hopping."""
    from .pyitensor import backend
    if not REAL_GAUGE: return Ms,Ws,None
    from .pyitensor import task
    from .nrgmps import real_gauge
    host = [np.asarray(backend.to_host(M)) for M in Ms]
    Wr = task.real_mpo(Ws) if cut else task.real_mpo(Ws,tol=REAL_MPO_TOL,
                                                     cut=False)
    if Wr is None: return Ms,Ws,None # a complex H
    if all(not np.iscomplexobj(M) or not np.any(M.imag) for M in host):
        # a real state, as the real-arithmetic solve of a real H leaves it
        # (in complex storage): it takes real storage and the real H, or
        # the tangent space is complex through H alone
        xp = backend.xp()
        return ([xp.asarray(np.ascontiguousarray(np.real(M))) for M in host],
                Wr,0.0)
    As,_,Cs = task.mixed_gauge(host)
    As = [np.asarray(backend.to_host(A)) for A in As]
    Cs = [np.asarray(backend.to_host(C)) for C in Cs]
    try:
        Mr,_ = real_gauge(As,Cs)
    except RuntimeError: # not real up to a phase
        return Ms,Ws,None
    kept = abs(_mps_overlap(Mr,host))**2/(_mps_overlap(Mr,Mr).real
                                         *_mps_overlap(host,host).real)
    dropped = float(np.sqrt(max(0.,1.-kept)))
    if dropped>REAL_GAUGE_DROP: return Ms,Ws,None
    return Mr,Wr,dropped


def _exported_real(Ms):
    """0.0 when the exported arrays are real, None otherwise: v3 and
    julia_live hand their state over as it is."""
    return 0.0 if all(not np.iscomplexobj(M) or not np.any(np.asarray(M).imag)
                      for M in Ms) else None


# How many spectra a chain keeps (SPECTRUM_CACHE_SIZE of them, the most
# recent ones): enough for the members of a small n_gs manifold on a few
# sites. Each holds three (n+1) x (n+1) matrices, n up to 3(nkry+1), kept
# in real storage where they are real or imaginary (_stored): about 35 MB
# at nkry=400. The bound is a count, not bytes.
SPECTRUM_CACHE_SIZE = 8


def _stored(M):
    """A matrix of a spectrum as the cache keeps it: its real part when it
    is real and its imaginary part when it is imaginary (S_y on a real
    basis), by exact zeros, as it is otherwise. The first two take half
    the memory of the complex matrix."""
    if np.iscomplexobj(M):
        if not np.any(M.imag): return ("real",np.ascontiguousarray(M.real))
        if not np.any(M.real): return ("imag",np.ascontiguousarray(M.imag))
    return ("as is",M)


def _handed_out(entry):
    """A new complex array with the values of a matrix kept by _stored."""
    kind,A = entry
    if kind=="as is": return A.copy()
    out = np.zeros(A.shape,dtype=complex)
    if kind=="real": out.real = A
    else: out.imag = A
    return out


def _spectrum_key(Ms,Ws,ops,settings):
    """A digest of everything task.spectrum_from_arrays reads: the site
    arrays of the state, of H and of every operator, and the settings. The
    key is the content and not a flag of the chain, so a state set with
    set_gs, a new Hamiltonian or a re-solve that moved the state each give
    a new key, and nothing has to be invalidated by hand."""
    import hashlib
    from .pyitensor import backend
    h = hashlib.blake2b(digest_size=20)
    h.update(repr((settings,backend.backend_name())).encode())
    def feed(arrays):
        h.update(b"|%d" % len(arrays))
        for a in arrays:
            a = np.ascontiguousarray(backend.to_host(a))
            h.update(repr((a.shape,a.dtype.str)).encode())
            h.update(a.data)
    feed(Ms)
    feed(Ws)
    for W,Wd in ops:
        feed(W)
        feed(Wd)
    return h.hexdigest()


# The check of session_spectrum(emax=) (2026-12-24). The spectrum is exact in
# the one-site tangent space, which on a state of small bond dimension can
# miss a transition or its dispersion: on a field-polarized Hubbard chain,
# whose state is a product state, S^-|GS> of the interleaved chain lies
# outside of it, and on one site per orbital the exchange of the flipped
# spin does. Two numbers see it. "missing" is the part of sum_a ||S_a|GS>||^2
# that is outside. "loose" is the largest share * variance / E^2 of the lines
# that can reach below emax, share the weight of the line over the whole
# weight, variance its two-site variance and E its energy: the line moves by
# about variance over the energy of the discarded states, so this is about
# the part of its own energy by which the step is on the wrong side. The
# scale is E and not emax, since one far bias of a call must not loosen the
# check of the lines at low bias: a spin with an exchange of 0.2 meV to a
# Hubbard dimer had dI/dV 0.28 of the peak off below 1 meV when the grid had a
# point at 100 meV (2026-12-25). E is at least LINE_FLOOR of the mean energy of
# the weight. The poles are those of one Lanczos of PROBE_STEPS steps from one
# combination of the starts, PROBE_MIX (S_y with a factor i, which keeps it
# real), a small part of the block Krylov space of the spectrum.
PROBE_STEPS = 30
PROBE_MIX = (1.0,0.3j,0.6)
MISSING_TOL = 1e-6
# The limits of "loose". A state that the solve did not cut at maxm is exact
# to the cutoff, so the space is the only error left, and the limit is
# LOOSE_TOL (LOOSE_STOP of it where the full space is cheap). Against ED on 4
# to 10 sites the plain space had dI/dV about 1 to 5 times "loose" of the peak
# off below 1e-2: 1e-4 to 2e-4 at 2e-4, 3e-3 at 6e-4, 2.6e-2 at 5e-3, and above
# it 0.2 to 0.8, on the polarized Hubbard chains. In a state cut at maxm the
# poles have a variance from the truncation itself, 1e-4 to 2e-3 on 12 to 30
# spins at maxm 30 to 60, and the limit there is LOOSE_TOL_TRUNCATED. Above it
# are 9 and 10 spins at maxm 4 to 6, at 2e-3 to 7e-2, with 2e-2 to 0.14 of the
# peak off in the plain space, and 1e-3 to 3e-3 in the full one at maxm 4 to 6
# on 10 spins.
LOOSE_TOL = 1e-3
LOOSE_TOL_TRUNCATED = 2e-3
LINE_FLOOR = 0.1
# The rounds stop at this fraction of the limit, or below the limit in two
# rounds in a row. One round is not enough: where a site is two MPS sites a
# hop takes two rounds, and "loose" goes 2e-4, 0.4, 6e-4, 0.1. The error of
# dI/dV against ED was then of the order of what is left: 2e-7 and 7e-7 of
# the peak on 4 and 6 sites of the Hubbard chain, at 3e-7. Rounds that run
# out of work before that are "spent", and the call warns whatever "loose" is:
# the excitation has not reached the ends of the chain, and the poles are
# those of a shorter chain. On 16 sites of the polarized Hubbard chain the last
# round had 1e-4 to 5e-4, with 6e-2 of the peak off, and where the rounds ended
# by the limit, on 10 to 14 sites, 2e-4 at most. On 10 sites the space is
# enough and "loose" still goes up and down between 1e-4 and 6e-2, so there
# the warning can come with a curve that is right.
LOOSE_STOP = 1e-2
# A round adds the directions of one more bond to an excitation that spreads
# from the site of the operator, so the rounds go with the length: at most
# ENLARGE_ROUNDS per site of the MPS.
ENLARGE_ROUNDS = 3


def _probe(ts,ops,norms,emax):
    """The check of the space ts for the operators ops (MPO arrays),
    norms their ||O|GS>||^2 without the elastic part: a dict with
    "missing", "loose" and "feeds", the Ritz vectors of the heaviest lines
    that can reach below emax."""
    from .pyitensor import task
    bs = [ts.project_operator(W) for W in ops]
    total = float(sum(norms))
    out = dict(missing=0.,loose=0.,feeds=[])
    # rounding, on an orbital that is empty or doubly occupied: no spin
    if not total>WEIGHT_FLOOR: return out
    held = float(sum(ts.norm(b)**2 for b in bs))
    out["missing"] = max(0.,1.-held/total)
    mix = [PROBE_MIX[k%3] for k in range(len(bs))]
    b = [sum(c*x for c,x in zip(mix,xs)) for xs in zip(*bs)]
    b = task.real_if_exact(b)
    if not emax>0. or ts.norm(b)**2<=WEIGHT_FLOOR*total: return out
    ws,wt,U,(store,m) = task.poles(ts,b,PROBE_STEPS)
    share = np.abs(wt)/np.sum(np.abs(wt))
    # the mean energy of the weight does not depend on the steps
    floor = LINE_FLOOR*float(np.sum(share*np.abs(ws)))
    sel = np.flatnonzero(share>POLE_SHARE**2)
    var = np.abs(task.ritz_variances((ts,store,m),U[:,sel]))
    # a Ritz energy is an upper bound, and the line may belong lower
    near = ws[sel]-3.*np.sqrt(var)<emax
    # a line within the energy spread of the ground state is a state
    # degenerate with it, as for a spin that is free
    sigma2 = sum(ts.norm([y])**2 for y in
                 ts._state_reduced((ts.Ws,ts.LH,ts.RH)))
    near &= np.abs(ws[sel])>np.sqrt(sigma2)+1e-12*abs(ts.e0)
    sel,var = sel[near],var[near]
    if len(sel)==0: return out
    err = share[sel]*var/np.maximum(np.abs(ws[sel]),floor)**2
    out["loose"] = float(np.max(err))
    out["feeds"] = [task.ritz_vector((ts,store,m),U[:,k])
                    for k in sel[np.argsort(-err)][:task.RITZ_FEEDS]]
    return out


def in_doubt(check):
    """Whether a check of _probe says that the space is not enough, or the
    rounds of _enlarge ended before it could say that it is."""
    return (check["missing"]>MISSING_TOL or check["loose"]>check["tol"]
            or check.get("spent",False))


def _full_space_fits(ts,nkry,nops):
    """Whether the block Krylov space of nops operators in the tangent space
    of full bonds stays inside the work the rounds of the correlator are
    given (task.AUTO_WORK, task.AUTO_FACTOR)."""
    from .pyitensor import task
    bounds = task.structural_bounds([a.shape[1] for a in ts.As])
    room = [max(0,b-a.shape[2]) for a,b in zip(ts.As,bounds)]
    limit = max(task.AUTO_WORK,
                task.AUTO_FACTOR*nops*task.lanczos_work(ts.As,ts.Ws,nkry))
    return (nops*task.lanczos_work(ts.As,ts.Ws,nkry,room)<=limit and
        task.expanded_dimension([a.shape for a in ts.As],room)
        <=task.MAX_PADDED_DIMENSION)


def _enlarge(ts,ops,norms,emax,nkry,check,tol):
    """The rounds of the correlator (task.expansion_rounds) for a spectrum:
    ts is expanded in place by task.AUTO_BONDS directions per bond, fed by
    the operators and by the Ritz vectors of the lines in doubt, until the
    check is below LOOSE_STOP*tol, or below tol twice in a row, nothing is
    added, or the work is spent. Returns the last check, with "spent" True in
    the last case."""
    from .pyitensor import task
    limit = max(task.AUTO_WORK,
                task.AUTO_FACTOR*task.lanczos_work(ts.As,ts.Ws,nkry))
    passed,spent = False,True
    for _ in range(ENLARGE_ROUNDS*len(ts.As)):
        shapes = [tuple(a.shape) for a in ts.As]
        room = task.expansion_bounds(shapes,task.AUTO_BONDS)
        if not any(room):
            spent = False
            break
        if (task.lanczos_work(ts.As,ts.Ws,nkry,room)>limit
                or task.expanded_dimension(shapes,room)
                >task.MAX_PADDED_DIMENSION): break
        add = ts.expand(task.AUTO_BONDS,ops,extra=check["feeds"])
        ts.repad()
        if sum(add)==0:
            spent = False
            break
        ts.added = [p+q for p,q in zip(ts.added,add)]
        check = _probe(ts,ops,norms,emax)
        if check["missing"]<=MISSING_TOL and check["loose"]<=(
                tol if passed else LOOSE_STOP*tol):
            spent = False
            break
        passed = check["missing"]<=MISSING_TOL and check["loose"]<=tol
    return dict(check,spent=spent)


def _checked_space(Ms,Ws,ops,nkry,emax,maxm):
    """(space, check): the space the spectrum of the operators ops, pairs
    of MPO arrays, has to be built in for the energies below emax: "plain",
    the one-site tangent space, when its check passes, "full" when it does
    not and the full bonds are cheap, and a TangentSpace enlarged by rounds
    otherwise. maxm is the cap of the solve, which says whether the state
    was cut at it. check is that of the space returned, None for "full"."""
    from .pyitensor import task
    ts = task.TangentSpace(Ms,Ws)
    bounds = task.structural_bounds([a.shape[1] for a in ts.As])
    if all(a.shape[2]>=b for a,b in zip(ts.As,bounds)): # complete
        return "plain",None
    Wo = [W for W,_ in ops]
    norms = []
    for W in Wo:
        norms.append(task.state_variance(Ms,W)[0]) # of the operator
    cut = max(M.shape[2] for M in Ms)>=maxm
    tol = LOOSE_TOL_TRUNCATED if cut else LOOSE_TOL
    fits = _full_space_fits(ts,nkry,len(Wo))
    # the exact space is cheap: ask of the plain one what the rounds aim at
    if fits and not cut: tol = LOOSE_STOP*tol
    check = dict(_probe(ts,Wo,norms,emax),tol=tol)
    if not in_doubt(check): return "plain",check
    if fits: return "full",None
    return ts,dict(_enlarge(ts,Wo,norms,emax,nkry,check,tol),tol=tol)


def session_spectrum(self,ops_terms,nkry,pad_bonds=None,expand_bonds=None,
        expand_rounds=1,residual=False,column=False,gauge=False,emax=None,
        check_info=None):
    """(e, mats, dim) of task.projected_spectrum on the chain's session,
    ops_terms a list of (terms of O, terms of O^dagger). pad_bonds and
    expand_bonds as in session_poles. With residual=True a fourth entry
    is the residual norm of every state (task.projected_spectrum), zero
    for the ones the Krylov space has converged. column=True builds row
    and column 0 of every matrix only, the tangent-tangent block being
    zero (task.projected_spectrum); it is kept under its own key, so a
    full build is never served one of these.

    On "python" the state is first rotated to a real gauge when H is real
    (real_gauge_state), so that the spectrum runs in real arithmetic; the
    part of the state this drops is at most REAL_GAUGE_DROP of its norm.
    With gauge=True a last entry gives it: a float (0.0 for a state that
    is real as exported, on every backend), or None when the complex gauge
    was kept.
    With emax, the largest excitation energy the caller reads, and neither
    pad_bonds nor expand_bonds, the space is checked first (_checked_space)
    and enlarged when it does not hold the transitions below emax; a space
    that passes gives the spectrum of a call without emax, to the bit. The
    dict check_info gets "space" ("plain", "full" or "expanded") and
    "check", its last "missing" and "loose" (None for a complete space).

    The result is kept on the chain under a digest of the arrays it was
    computed from (_spectrum_key), so a second call on the same state, the
    same Hamiltonian and the same operators costs the export and the digest
    only. This is what makes a scan of get_kondo_spectrum over its coupling
    constants or its bias grid cost one Krylov space: the spectrum does not
    depend on them. Copies are returned, the stored arrays are never handed
    out."""
    s = self._session
    from .pyitensor import task
    task.check_expansion_keywords(pad_bonds,expand_bonds,expand_rounds)
    task.check_rounds_without_curve(expand_rounds,"session_spectrum")
    if self.itensor_version=="julia_live":
        Ms,_ = _julia_state(self)
        Ws = _julia_mpo_arrays(self,self.hamiltonian)
        ops = [(_julia_mpo_arrays(self,t),_julia_mpo_arrays(self,td))
               for t,td in ops_terms]
        dropped = _exported_real(Ms)
    elif self.itensor_version=="python":
        Ms,_ = _python_state(s)
        Ws = task.mpo_arrays(s.H)
        ops = [(task.mpo_arrays(s._mpo(t)),task.mpo_arrays(s._mpo(td)))
               for t,td in ops_terms]
        Ms,Ws,dropped = real_gauge_state(Ms,Ws) # the digest is of these
    else:
        Ms = s.mps_site_arrays(s.gs_wavefunction())
        Ws = s.mpo_site_arrays(s.hamiltonian_mpo())
        ops = [(_v3_arrays(s,t),_v3_arrays(s,td)) for t,td in ops_terms]
        dropped = _exported_real(Ms)
    def key_of(pad):
        return _spectrum_key(Ms,Ws,ops,(int(nkry),pad,expand_bonds,
            int(expand_rounds),bool(column)))
    key,ts = key_of(pad_bonds),None
    cache = self.__dict__.setdefault("_task_spectrum_cache",{})
    if emax is not None and pad_bonds is None and expand_bonds is None:
        spaces = self.__dict__.setdefault("_task_space_cache",{})
        kc = (key,float(emax))
        if kc not in spaces or (spaces[kc][0]=="expanded" and
                                "%s|%r"%kc not in cache):
            ts,check = _checked_space(Ms,Ws,ops,nkry,float(emax),
                                      self.maxm)
            if check is not None: check.pop("feeds",None)
            spaces[kc] = (ts if isinstance(ts,str) else "expanded",check)
            while len(spaces)>SPECTRUM_CACHE_SIZE:
                spaces.pop(next(iter(spaces)))
        space,check = spaces[kc]
        if check_info is not None: check_info.update(space=space,check=check)
        if space=="full": pad_bonds,key = "full",key_of("full")
        elif space=="expanded": key = "%s|%r"%kc
    if key in cache:
        cache[key] = cache.pop(key) # most recent last
    else:
        if isinstance(ts,task.TangentSpace):
            e,mats,res = task.projected_spectrum(ts,ops,nkry,residual=True,
                    column=bool(column))
            dim = ts.dimension()
        else:
            e,mats,dim,res = task.spectrum_from_arrays(Ms,Ws,ops,nkry,
                    pad_bonds=pad_bonds,expand_bonds=expand_bonds,
                    expand_rounds=expand_rounds,residual=True,
                    column=bool(column))
        cache[key] = (e,[_stored(m) for m in mats],dim,res)
        while len(cache)>SPECTRUM_CACHE_SIZE:
            cache.pop(next(iter(cache)))
    e,mats,dim,res = cache[key]
    _warn_mixed_state(self,Ms,Ws,e[1:],
            sum(np.abs(_handed_out(m)[1:,0])**2 for m in mats),
            "Set an eigenstate, or let the chain solve its ground state",
            key=key)
    out = (e.copy(),[_handed_out(m) for m in mats],dim)
    if residual: out = out+(res.copy(),)
    if gauge: out = out+(dropped,)
    return out


def tangent_levels(self,nkry):
    """The lowest energies, from that of the state of the chain, of nkry
    Lanczos steps of P(H-E0)P from a random tangent vector. Each one is the
    energy of a state of the chain orthogonal to it, so an excitation of the
    chain lies there or lower, also one that no operator of the caller
    reaches. A random vector has every quantum number, so this is for a
    chain without a sector. The vector is the same in every call, and the
    result is kept as in session_spectrum."""
    from .pyitensor import task,backend
    s = self._session
    if self.itensor_version=="julia_live":
        Ms,_ = _julia_state(self)
        Ws = _julia_mpo_arrays(self,self.hamiltonian)
    elif self.itensor_version=="python":
        Ms,_ = _python_state(s)
        Ms,Ws,_ = real_gauge_state(Ms,task.mpo_arrays(s.H))
    else:
        Ms = s.mps_site_arrays(s.gs_wavefunction())
        Ws = s.mpo_site_arrays(s.hamiltonian_mpo())
    cache = self.__dict__.setdefault("_task_levels_cache",{})
    key = _spectrum_key(Ms,Ws,[],int(nkry))
    if key not in cache:
        ts = task.TangentSpace(Ms,Ws)
        rng = np.random.default_rng(1)
        xp = backend.xp()
        b = ts.gauge([xp.asarray(rng.standard_normal(a.shape)) for a in ts.As])
        cache[key] = task.poles(ts,b,int(nkry))[0]
        while len(cache)>SPECTRUM_CACHE_SIZE:
            cache.pop(next(iter(cache)))
    return cache[key].copy()


# A route that takes the state as an eigenstate warns when the weight of a
# set state outside one eigenstate, estimated as sigma^2/Delta^2 with
# sigma^2 its energy variance and Delta the energy of its excitations, is
# above MIXED_STATE_TOL. A spread below EIGENSTATE_SCALE of the scale of H
# is rounding.
MIXED_STATE_TOL = 1e-2
EIGENSTATE_SCALE = 1e-6
POLES_CURE = ("Pass delta=, the width the poles are read at, and the state "
    "enters the Krylov space (the poles then hold the whole weight), or "
    "set an eigenstate")


def _warn_mixed_state(self,Ms,Ws,e,w,cure,key=None):
    """session_spectrum, and session_poles without delta, take the state as
    an eigenstate at zero energy, with no coupling to the others. Warn for a
    state the caller set that is far from one (MIXED_STATE_TOL). Delta^2 is
    the mean of e^2 over the transitions out of the state, at the energies e
    with the weights w, the partner of a degenerate state left out, whose
    energy is the error of the solve; a solve of H is not checked. With the
    key of a kept spectrum the variance is kept too, since on a long chain
    it costs more than the rest of a repeated call."""
    from . import groundstate
    if not groundstate.state_supplied(self): return
    from .pyitensor import task
    kept = self.__dict__.setdefault("_task_variance_cache",{})
    if key is None or key not in kept:
        out = task.state_variance(Ms,Ws)
        if key is not None:
            kept[key] = out
            while len(kept)>SPECTRUM_CACHE_SIZE: kept.pop(next(iter(kept)))
    else: out = kept[key]
    sigma2,e0 = out
    scale = groundstate.energy_scale(self,e0=e0)
    # below the rounding of <H>^2 and of the scale of H it is an eigenstate
    if sigma2<=max(1e-14*e0**2,(EIGENSTATE_SCALE*scale)**2): return
    e,w = np.asarray(e,dtype=float),np.asarray(w)
    total = float(np.sum(w))
    if not total>0.0: return
    far = e**2>1e-2*sigma2
    top = float(np.sum(w[far]))
    # nothing but partners, up to rounding: the only energy left is the
    # scale of H
    gap2 = (float(np.sum((w*e**2)[far]))/top if top>1e-12*total
            else scale**2)
    if sigma2<=MIXED_STATE_TOL*gap2: return
    import warnings
    warnings.warn("TASK: the state set on this chain is not an eigenstate of "
        "its Hamiltonian (energy spread %.3g, against excitations of about "
        "%.3g), and this call takes it as one, so its poles are not those "
        "of the state. %s."%(np.sqrt(sigma2),np.sqrt(gap2),cure),
        RuntimeWarning,
        stacklevel=_caller_stacklevel())


# The check of the poles against the width they are read at (2026-12-02).
# The two-site variance of a pole is a lower bound of the energy variance
# <(H-w)^2> of its Ritz state, so its square root is the energy spread of
# the eigenstates the pole stands for. A pole that carries part of the
# curve and whose spread is above the broadening is not one line at that
# resolution: the one-site tangent space misses part of the excitation,
# and the pole comes out displaced and split (spin_chain_on_metal, two
# spins, 8 to 14 sites, delta 0.02: sqrt(variance) 1.13 to 1.35 delta on
# the displaced poles, 0 to 0.71 delta on the same poles once a larger
# tangent space puts them within 1.4e-4 of ED, and at most 0.97 delta on
# the TASK tests; docs/development.md, section of TASK).
POLE_SHARE = 1e-2 # a line counts above this share of the largest line
POLE_SPREAD = 1.0 # and warns when sqrt(variance) > POLE_SPREAD * width
CLUSTER = 0.1 # poles closer than CLUSTER * width are one line
# share * variance / width^2 of a line, relative to the peak, bounds the error
# that the tangent space leaves on the curve at that line (the residual of the
# resolvent, task.AUTO_ERROR). On one or a few magnons on a polarized
# background it was 0.1 to 1 with curves up to 30 percent off, which the test
# of the spread alone let pass.
POLE_ERROR = 0.1
# The bound at which a call at the default keywords starts its rounds. It is
# below POLE_ERROR, the bound that warns, since the error can be half of the
# bound on a state of small bond dimension, and equal to task.EXPAND_TOL, the
# change that ends the rounds. On 278 random chains of 5 to 7 sites with one
# or two magnons the largest silent error is 1.8e-3 of the peak, with rounds
# in 85 calls, against 1.4e-2 and 75 calls at 0.03; of 18 calls on chains of
# 6 to 20 sites in their ground state one more runs a round.
ROUNDS_ERROR = 0.01
# The bound that warns when these rounds were asked for and none fitted into
# the work: nothing has settled the curve, and the error can be half of it
UNSETTLED_ERROR = 0.03
# the frequencies, at most, where the residual is computed when the sum of
# the lines could pass ROUNDS_ERROR and no single line does
CEILING_POINTS = 4
# A line whose weight is at most WEIGHT_FLOOR times the operator scale
# (operator_scale) is rounding: on a 7-site Kondo chain at maxm=4, in
# one solve where X|GS> vanished, rounding lines were flagged (seen once).
WEIGHT_FLOOR = 1e-12
# A curve of expand_rounds="auto" that a conserved charge of H forbids
# (forbidden_by_symmetry), as Cdag_up with Cdag_dn or S^z with S^x, comes
# out at 3e-7 to 5e-6 of the largest curve of the operator scale,
# scale/(pi delta), with weights of single poles up to 5e-2 that cancel,
# and the checks of the rounds, read against its peak, would flag the
# noise. Such a curve, at most VANISHING_CURVE of that largest one, is
# marked rounds["vanishing"] and not warned; its certificate is left as
# it is, and a weak pair that no charge forbids keeps every warning.
VANISHING_CURVE = 1e-4


def operator_scale(A, B):
    """The scale of the weights of <A delta(w-H) B>: the largest
    coefficient of A times that of B (MultiOperators)."""
    c = lambda m: max([abs(t[0]) for t in m.op]+[0.])
    return c(A)*c(B)


class TaskPoleWarning(RuntimeWarning):
    """A TASK pole that carries part of the curve has an energy spread,
    the square root of its two-site variance, above the width it is read
    at. The attribute poles is the list of the flagged lines, each a dict
    with omega, share, spread and width."""
    def __init__(self, message, poles=()):
        super().__init__(message)
        self.poles = list(poles)


def _lines(ws, width):
    """A label per pole: poles closer than CLUSTER*width are one line (a
    displaced pole comes split into copies whose weights split at random)."""
    ws = np.asarray(ws, dtype=float)
    lab = np.zeros(len(ws), dtype=int)
    if len(ws)<2: return lab
    w = np.broadcast_to(np.asarray(width, dtype=float), ws.shape)
    o = np.argsort(ws)
    new = np.diff(ws[o])>CLUSTER*np.minimum(w[o][1:],w[o][:-1])
    lab[o] = np.concatenate([[0],np.cumsum(new)])
    return lab


def line_shares(ws, wt, es, delta, height=False):
    """For every pole, the share of its line in the curve on es: the
    largest value on es of the line's Lorentzians (absolute weights),
    over the largest value on es of all the poles together, ref. The
    elastic term is not counted. With height=True returns (shares, ref)."""
    ws = np.asarray(ws, dtype=float)
    if len(ws)==0: return (np.zeros(0),0.) if height else np.zeros(0)
    es = np.asarray(es, dtype=float)
    lab = _lines(ws, delta)
    L = np.abs(np.asarray(wt))[None,:]*delta/(np.pi*((es[:,None]
            -ws[None,:])**2+delta**2))
    ref = float(L.sum(axis=1).max())
    if ref<=0.:
        return (np.zeros(len(ws)),0.) if height else np.zeros(len(ws))
    G = np.zeros((len(es),lab.max()+1))
    np.add.at(G.T, lab, L.T)
    out = (G.max(axis=0)/ref)[lab]
    return (out,ref) if height else out


def weight_shares(ws, wt, width):
    """For every pole, the weight of its line over the largest line
    weight, for poles read one by one rather than on a grid."""
    ws = np.asarray(ws, dtype=float)
    if len(ws)==0: return np.zeros(0)
    lab = _lines(ws, width)
    g = np.bincount(lab, weights=np.abs(np.asarray(wt)))
    return (g/g.max())[lab] if g.max()>0. else np.zeros(len(ws))


def residual_ceiling(ws, wt, var, es, delta):
    """An upper bound, at no cost, of the two-site part of
    task.residual_bounds on es, from the variances of the checked poles:
    (sum_lines sqrt(W var)/|w - w_line + i delta|)^2/(pi delta), W the
    weight of a line and var the variance of its checked pole."""
    if var is None or len(ws)==0: return np.zeros(len(es))
    lab,a = _lines(ws,delta),np.abs(np.asarray(wt))
    W = np.bincount(lab,weights=a)[lab]
    var = np.abs(np.asarray(var,dtype=float))
    k = np.isfinite(var)
    # one pole per line: with the variance of every pole, its own weight
    if np.all(k): W = a
    amp = np.sqrt(W[k]*var[k])/np.hypot(
        np.asarray(es)[:,None]-np.asarray(ws)[None,k],delta)
    return amp.sum(axis=1)**2/(np.pi*delta)


def checked_poles(ws, wt, share, width):
    """The mask of the poles whose variance the check reads: in every
    line with share above POLE_SHARE, the pole of largest weight (the
    copies of a split pole have nearly the same variance, 1.3% apart on
    the 8-site chain of the comment above POLE_SHARE, so one per line is
    enough)."""
    ws = np.asarray(ws, dtype=float)
    mask = np.zeros(len(ws), dtype=bool)
    if len(ws)==0: return mask
    lab = _lines(ws, width)
    a = np.abs(np.asarray(wt))
    for g in np.unique(lab[np.asarray(share)>POLE_SHARE]):
        k = np.where(lab==g)[0]
        mask[k[np.argmax(a[k])]] = True
    return mask


def loose_poles(ws, wt, var, share, width, floor=0., ref=None, error=None):
    """The lines with share above POLE_SHARE whose largest sqrt(variance)
    is above POLE_SPREAD * width (a number or one per pole), or whose
    share * variance / width^2 is above error (POLE_ERROR), as a list of dicts
    (omega, share, spread, width), the largest share first.
    Poles with a NaN variance are not read, nor lines whose total weight
    is at most floor (a correlator that vanishes, whose poles are
    rounding). With ref, the reference of the shares, every dict also
    holds the height share*ref, so that a caller can compare lines of
    several correlators."""
    ws = np.asarray(ws, dtype=float)
    if error is None: error = POLE_ERROR
    if var is None or len(ws)==0: return []
    var = np.real(np.asarray(var, dtype=complex))
    width = np.broadcast_to(np.asarray(width, dtype=float), ws.shape)
    spread = np.sqrt(np.abs(var))
    lab = _lines(ws, width)
    a = np.abs(np.asarray(wt))
    out = []
    for g in np.unique(lab[share>POLE_SHARE]):
        if np.sum(a[lab==g])<=floor: continue
        k = np.where((lab==g)&np.isfinite(spread))[0]
        if len(k)==0: continue
        rel = np.max(spread[k]/width[k])
        if rel<=POLE_SPREAD and np.max(share[k])*rel**2<=error: continue
        kk = k[np.argmax(spread[k]/width[k])]
        om = float(np.sum(a[k]*ws[k])/np.sum(a[k])) if np.sum(a[k])>0 \
            else float(ws[kk])
        out.append(dict(omega=om, share=float(np.max(share[k])),
                        spread=float(spread[kk]), width=float(width[kk])))
        if ref is not None: out[-1]["height"] = out[-1]["share"]*ref
    out.sort(key=lambda d: -d["share"])
    return out


# The lists of the open collect_loose_poles blocks, innermost last: a
# warning found inside such a block goes to its list, and the block
# warns once at its end (get_stm_spectrum over its channels,
# zaverage_stm_spectrum over its twists). _ROUNDS_COLLECTORS is the same
# for the certificates of unconverged rounds of expand_rounds="auto".
_COLLECTORS = []
_ROUNDS_COLLECTORS = []


class collect_loose_poles:
    """with collect_loose_poles() as found: ... collects the flagged lines
    of every TASK call inside the block into found, instead of a warning
    per call; warn_loose_poles(found, where) then warns once. The
    certificates of rounds of expand_rounds="auto" that did not converge
    go to the attribute rounds of the block, for one
    warn_unconverged_rounds(worst_rounds(block.rounds), where)."""
    def __enter__(self):
        self.found, self.rounds = [], []
        _COLLECTORS.append(self.found)
        _ROUNDS_COLLECTORS.append(self.rounds)
        return self.found
    def __exit__(self, *exc):
        for stack, item in ((_COLLECTORS, self.found),
                            (_ROUNDS_COLLECTORS, self.rounds)):
            for k in range(len(stack)-1,-1,-1):
                if stack[k] is item:
                    del stack[k]
                    break
        return False


def forbidden_by_symmetry(self, A, B):
    """True when a charge that H conserves makes <A delta(w-H) B> vanish on
    a ground state of definite charge: no part of B of charge q meets a
    part of A of charge -q (multioperatortk/charge.py). False whenever
    that cannot be decided."""
    try:
        from .multioperatortk import charge
        names = charge.conserved_qn_names(self,self.hamiltonian)
        if not names: return False
        ca = charge.charge_components(self,A,names)
        cb = charge.charge_components(self,B,names)
    except Exception:
        return False
    if not ca or not cb: return False
    for qa,pa in ca.items():
        for qb,pb in cb.items():
            if all(x+y==0 for x,y in zip(qa,qb)) and not pa.is_zero() \
                    and not pb.is_zero():
                return False
    return True


def _vanishing(self,A,B,ws,wt,es,delta,scale):
    """True for a curve at most VANISHING_CURVE of the largest one of the
    operator scale that a conserved charge of H forbids."""
    curve = (delta/(np.pi*((es[:,None]-np.asarray(ws)[None,:])**2
                            +delta**2)))@np.asarray(wt)
    top = float(np.max(np.abs(curve))) if len(ws) else 0.0
    return (top <= VANISHING_CURVE*scale/(np.pi*delta)
            and forbidden_by_symmetry(self,A,B))


def _rounds_warn(rounds):
    """True when the certificate of the rounds asks for a warning: the
    rounds did not converge, the Lanczos of the last round did not
    converge the curve, or the guard on the state failed, on a curve that
    no conserved charge forbids (rounds["vanishing"])."""
    if rounds and rounds.get("vanishing"):
        return False
    return bool(rounds) and (not rounds.get("converged")
                             or rounds.get("krylov_ok") is False
                             or rounds.get("state_ok") is False)


def worst_rounds(found):
    """One certificate for the rounds collected that ask for a warning,
    or None: that of the unconverged rounds with the largest last change,
    with the Krylov check of the one with the largest krylov_change among
    those that failed it, and the guard on the state of the one with the
    largest state_error among those that failed it."""
    found = [r for r in found if _rounds_warn(r)]
    if not found: return None
    moving = [r for r in found if not r.get("converged")]
    out = dict(max(moving, key=lambda r: -1.0 if r.get("change") is None
                   else r["change"]) if moving else found[0])
    out["converged"] = not moving
    for flag, key, keys in (
            ("krylov_ok", "krylov_change", ("nkry", "krylov_change")),
            ("state_ok", "state_error", ("state_variance", "pole_spread",
                                         "state_error", "state_tol"))):
        bad = [r for r in found if r.get(flag) is False]
        out[flag] = not bad
        if bad:
            worst = max(bad, key=lambda r: r[key])
            out.update((k, worst[k]) for k in keys)
    return out


def _caller_stacklevel():
    """The stacklevel, for a warnings.warn called by the caller of this
    function, of the first frame outside the dmrgpy package."""
    import os, sys
    pkg = os.path.dirname(os.path.abspath(__file__))+os.sep
    f, level = sys._getframe(2), 2
    while f is not None and os.path.abspath(
            f.f_code.co_filename).startswith(pkg):
        f, level = f.f_back, level+1
    return level


# Measured on the chains of the comment above POLE_SHARE: a smaller
# cutoff of the ground state (1e-14) together with a maxm that holds its
# bonds moved the pole back at 12 and 14 sites, expand_bonds with
# expand_rounds=2 at 8 and 12 sites; maxm alone at cutoff 1e-10 and nkry
# (100 against 300) did not move it. On a 24-site J1-J2 chain
# (docs/task_sketched_expansion_plan.md) the default cutoff stops the bonds
# at 63 whatever maxm, plain TASK stays 4.6e-2 of the peak off, and
# cutoff=0 brings it to 1.4e-2 at maxm=128; expand_rounds="auto" with
# expand_bonds=16 reaches 7.7e-3 from maxm=16, where integer rounds stall
# at 8.6e-2 (d22, 2026-12-19).
LOOSE_POLE_CURE = ("Enlarge the tangent space. First pass cutoff=0 with a "
    "larger maxm, so that the bonds of the ground state, and the tangent "
    "space with them, follow maxm (at the default cutoff they stop growing "
    "once the Schmidt values fall below it); this also improves the ground "
    "state. Or pass expand_bonds=16 with expand_rounds=\"auto\", which "
    "adds directions round by round, fed by the poles that carry the "
    "curve, until the curve stops moving (pad_bonds=\"full\" on a short "
    "chain); the rounds do not remove an error of the ground state itself, "
    "and they warn when its energy variance can move the curve by more "
    "than 1e-2 of its peak. nkry does not move such a pole. If the warning "
    "stays, use submode=\"CVM_explicit\".")
# The same for a call that ran the rounds of expand_rounds="auto": there
# the spread of a heavy pole stayed at 0.13 to 0.35 while the error fell
# by 10 to 100 (16 sites, the plan above), so the warning can stay on a
# curve the rounds converged.
LOOSE_POLE_CURE_ROUNDS = ("This call ran the rounds of "
    "expand_rounds=\"auto\": in an expanded tangent space the spread of a "
    "pole can stay above the width where the curve has stopped moving, "
    "and the certificate of the rounds is the change of the curve between "
    "the last two (info[\"rounds\"] with return_poles=True), read against "
    "a tolerance that shrinks with expand_bonds below 16; with a smaller "
    "expand_bonds, trust the warning before the rounds. Neither "
    "number sees the error of the ground state itself; the guard on the "
    "state does (\"state_ok\" there, a TaskRoundsWarning when it fails), "
    "and its cure is cutoff=0 with a larger maxm. Or use "
    "submode=\"CVM_explicit\".")


# The same for a state set by the caller that is not an eigenstate of H
# (_is_eigenstate): the state is given, so a better solve is no cure.
LOOSE_POLE_CURE_SET_STATE = ("The state was set on this chain and is not an "
    "eigenstate of H, and its tangent space holds only part of what H makes "
    "of it. Pass pad_bonds=\"full\" on a short chain, or expand_bonds=16 "
    "with expand_rounds=\"auto\", or use submode=\"KPM\" or "
    "\"TD\", which do not work in a tangent space.")


def _warn_krylov(self, p, es, delta, where):
    """warn_unconverged_rounds for the Lanczos of a call that ran no round,
    from the dict p of get_poles: the same check and the same text."""
    from .pyitensor import task
    k = p["krylov"]
    if k is None or k["change"]<=task.EXPAND_TOL: return
    if max(np.sum(np.abs(p["weight"])),abs(p["elastic"]))<=(
            WEIGHT_FLOOR*p["scale"]): return
    curve = (delta/(np.pi*((es[:,None]-p["omega"][None,:])**2+delta**2)
             ))@p["weight"]
    if np.max(np.abs(curve))<=VANISHING_CURVE*p["scale"]/(np.pi*delta):
        return
    warn_unconverged_rounds(dict(rounds=0,converged=True,krylov_ok=False,
        krylov_change=k["change"],nkry=k["steps"],tol=task.EXPAND_TOL),where)


def _warn_state(rounds, where, maxm=None):
    """warn_unconverged_rounds for the rounds a call ran by itself: only the
    Krylov check and the guard on the state, since warn_loose_poles speaks
    for rounds that did not converge."""
    if rounds["rounds"]:
        r = dict(rounds,converged=True)
        warn_unconverged_rounds(r,where,maxm=maxm)
        rounds["warning"] = r.get("warning")


class TaskRoundsWarning(RuntimeWarning):
    """The rounds of expand_rounds="auto" (task.expansion_rounds) ended
    with the curve still moving between the last two by more than their
    tolerance, or on a ground state whose energy variance can move the
    curve by more than 1e-2 of its peak (task.state_guard). The attribute
    rounds is their certificate dict."""
    def __init__(self, message, rounds=None):
        super().__init__(message)
        self.rounds = dict(rounds or {})


def warn_unconverged_rounds(rounds, where, maxm=None):
    """A TaskRoundsWarning when the rounds of expand_rounds="auto" did not
    converge, when the Lanczos of the last round did not converge the
    curve (task.krylov_change), or when the guard on the state failed
    (task.state_guard), nothing otherwise (rounds is their certificate dict, or None for a call
    without them). maxm, the bond dimension of the ground state, is named
    in the cure of the state. The text also goes into rounds["warning"]."""
    if not _rounds_warn(rounds):
        return
    if _ROUNDS_COLLECTORS:
        _ROUNDS_COLLECTORS[-1].append(rounds)
        return
    import warnings
    from .pyitensor import task
    parts = []
    if not rounds.get("converged"):
        if rounds.get("stop") == "dimension":
            why = ("before the tangent space could pass its cap of %d "
                   "states"%task.MAX_PADDED_DIMENSION)
            cure = ("Use submode=\"CVM_explicit\" or \"TD\", whose cost "
                    "does not follow the size of a tangent space")
        else:
            why = "at the cap of %d rounds"%task.EXPAND_MAX_ROUNDS
            cure = ("Pass a larger expand_bonds, which adds more directions "
                    "per round, or cutoff=0 with a larger maxm")
        change = rounds.get("change")
        moved = ("with no second round to compare" if change is None else
                 "with the curve still moving by %.3g of its peak between "
                 "the last two, above %.3g"%(change,rounds.get("tol",np.nan)))
        parts.append("the rounds of expand_rounds=\"auto\" stopped %s, "
                     "after %d round(s), %s. %s."
                     %(why,rounds.get("rounds",0),moved,cure))
    if rounds.get("krylov_ok") is False:
        parts.append("the Lanczos of nkry=%d steps has not converged the "
            "curve: the curve of its first %d%% of steps is %.3g of the peak "
            "away from it, above %.3g, and the variance of a pole does not "
            "see this error. Pass a larger nkry."
            %(rounds.get("nkry",0),int(100*task.KRYLOV_FRACTION),
              rounds["krylov_change"],rounds.get("tol",np.nan)))
    if rounds.get("state_ok") is False:
        now = "" if maxm is None else " (now %d)"%int(maxm)
        parts.append("the ground state is not accurate enough for this "
            "broadening, and the rounds cannot remove its error: its "
            "energy variance <H^2>-<H>^2 = %.3g over delta times the "
            "spread of the poles (%.3g) is %.3g, above %.3g, and the curve "
            "can be off by more than 1e-2 of its peak. Solve the ground "
            "state again with cutoff=0 and a larger maxm%s, and compare."
            %(rounds["state_variance"],rounds["pole_spread"],
              rounds["state_error"],rounds["state_tol"],now))
    text = "%s: %s The curve is returned all the same."%(where," ".join(
        p[0].upper()+p[1:] if k else p for k,p in enumerate(parts)))
    rounds["warning"] = text
    warnings.warn(TaskRoundsWarning(text,rounds),
                  stacklevel=_caller_stacklevel())


def warn_loose_poles(found, where, width_name="the broadening delta",
        cure=None, error=None, rounds=None):
    """One TaskPoleWarning for the flagged lines found (loose_poles), or
    nothing when there are none. Inside a collect_loose_poles block they
    go to its list instead. width_name says what the width is, and cure
    the text of the cure (LOOSE_POLE_CURE by default). error is
    residual_ceiling over the peak of the curve, and rounds the certificate of the rounds the call ran by
    itself; both are named in the text."""
    if not found: return
    if _COLLECTORS:
        _COLLECTORS[-1].extend(found)
        return
    import warnings
    found = sorted(found, key=lambda d: -d["share"])
    p = max(found, key=lambda d: d["share"]*(d["spread"]/d["width"])**2)
    size = "" if error is None else (" The variances bound the error of the "
        "curve by %.2g of its peak, and it is usually about ten times "
        "smaller."%error)
    if rounds is not None:
        size += (" The call enlarged the tangent space by itself, in %d "
            "round(s), and stopped at its limit of cost%s."%(rounds["rounds"],
            "" if rounds["change"] is None else " with the curve still moving "
            "by %.2g of its peak"%rounds["change"]))
    warnings.warn(TaskPoleWarning(
        "%s: %d line(s) of TASK poles that carry part of the result have "
        "an energy spread sqrt(variance) that is not small against the "
        "width they are read at (%s). The largest, at omega=%.6g with %.2g "
        "of the largest line, has sqrt(variance)=%.3g against a width of "
        "%.3g. Such a pole is not one line at that resolution: the "
        "one-site tangent space of the ground state misses part of the "
        "excitation, and the pole is displaced or split.%s %s"
        %(where,len(found),width_name,p["omega"],p["share"],p["spread"],p["width"],
          size,LOOSE_POLE_CURE if cure is None else cure),found),
        stacklevel=_caller_stacklevel())


def _int_pad(pad_bonds):
    return pad_bonds is not None and pad_bonds!="full"


def get_poles(self,name=None,i=0,j=0,nkry=None,variance=False,pad_bonds=None,
        expand_bonds=None,expand_rounds=1,es=None,delta=None,derivative=None,
        _remedy=False):
    """The discrete poles of <GS|A delta(w-H+E0) B|GS> in the tangent space.

    Returns a dict with "omega" (poles relative to E0), "weight" (complex,
    <GS|A|alpha><alpha|B|GS>), "elastic" (the n=GS weight <A><B>, at w=0),
    "eigenstate" (False for a state set with set_gs() that is not an
    eigenstate of H at the width delta, _is_eigenstate: the poles then
    hold the whole weight, "elastic" is 0 and omega is relative to its
    energy <H>; without delta every state is taken as an eigenstate, and
    one that is far from it warns),
    "variance" (the two-site variance of each pole, or None),
    "dimension" (of the tangent space), "missing_weight", the sum rule
    <GS|A B|GS> minus the elastic weight minus the pole weights,
    "scale", operator_scale(A, B), the scale of the weights, "rounds",
    the certificate of expand_rounds="auto" (None otherwise), and "krylov",
    the report on the Krylov space.

    nkry is the number of Lanczos steps. None (the default) takes
    task.KRYLOV_START = 100 of them, and with es and delta, the curve the
    poles are read on, as many more as it needs: until the last tenth of the
    steps moves the curve by less than task.KRYLOV_TOL of its peak, or
    task.krylov_cap of them. The number goes as the band width over delta,
    so it grows with the length of the chain. "krylov" then holds "steps",
    that "change", and "error", a bound of what the rest of the tangent
    space can add (task.KrylovCheck), often 100 times too large; it is None
    without es and delta.

    variance is False, True (every pole) or a function
    select(omega, weight) -> boolean mask, which computes it for the
    selected poles only and leaves NaN for the others (each costs about
    two Krylov steps). get_poles itself does not check the variances,
    since it does not know the width the poles are read at;
    dynamical_correlator and zaverage.stm_poles do (loose_poles).

    The variance measures how well each pole is an eigenstate; it does
    not see the part of B|GS> outside the tangent space, which is dropped
    from the start. That part is zero for a sum of one-site operators,
    and for a fermion operator on a state of definite parity, but not for
    a bond operator or for C/Cdag on a parity mixture (a degenerate
    Majorana pair), where a truncated maxm lost up to all of the weight.
    missing_weight measures it, and a RuntimeWarning is raised when it is
    above 1e-6 of the weight and above WEIGHT_FLOOR of "scale" (below it
    the correlator vanishes and the sum rule is rounding).

    pad_bonds enlarges the tangent space by padding every bond of the
    state with zero-weight directions before the recursion, up to
    min(pad_bonds, structural bound), or to the structural bound for
    "full" (the exact Lanczos of ED on a short chain); None (the default)
    leaves the state as it is. It is the cure for a state of small
    Schmidt rank, a product state or a state solved in one sector of a
    degenerate pair, whose tangent space misses part of B|GS>; the
    padded directions below the bound are arbitrary, see
    pyitensor/task.py's module docstring. With "full" the variances are
    zero; with an int below the bound they are inflated by the padded
    directions and are no longer a sharp error bar of the poles. A padded
    tangent space above task.MAX_PADDED_DIMENSION raises a ValueError.
    The keyword is unrelated to pyitensor's backend.set_pad_bonds, which
    freezes bond shapes for JAX.

    expand_bonds (None, the default, or a positive int k) is the
    controlled version: every bond grows by at most k directions taken
    from the two-site discarded space of B|GS> and A^dagger|GS> and of
    the first Lanczos step H P B|GS>, the largest singular directions of
    what the recursion would otherwise drop. The state does not change.
    Fewer than k are added where that discarded weight is below 1e-8 of
    its largest value over the chain. expand_rounds (default 1) repeats
    the expansion from the expanded state, so that b and H b see the
    directions of the round before; it stops early when a round adds
    nothing. It is what a product state needs: at J = 0 the first round
    brings back the whole weight of the composite vertex, and with k of 4
    or more the second one the poles of ED. pad_bonds and expand_bonds cannot be combined, and an expanded tangent space above
    task.MAX_PADDED_DIMENSION raises a ValueError.

    expand_rounds="auto" runs the rounds of task.expansion_rounds instead:
    from the second round on, the expansion is also fed by the residuals
    of the Ritz vectors whose lines reach highest on es at the broadening
    delta, which are needed for it, and the rounds stop when that curve
    moves by less than task.EXPAND_TOL of its peak between two rounds, at
    task.EXPAND_MAX_ROUNDS, or before the tangent space passes
    task.MAX_PADDED_DIMENSION. "rounds" is then the dict of
    task.expansion_rounds: the number of rounds, the change of the curve
    after each, whether the last change is below the tolerance, and why
    they stopped. The change is a certificate of the expansion, not an
    error bound, and it does not see the error of the ground state
    itself. The guard on the state does (task.state_guard): the dict also
    holds the energy variance of the state, the spread of the poles,
    state_error = variance/(delta * spread) and state_ok, state_error at
    most task.STATE_TOL. get_poles does not warn on either;
    dynamical_correlator does, with a TaskRoundsWarning whose text also
    goes into the dict as "warning".

    derivative (None by default), a MultiOperator dH/dx of a parameter x
    of H, adds "slope", the Hellmann-Feynman derivative dw/dx of every
    pole, <alpha|dH/dx|alpha> - <GS|dH/dx|GS> (task.ritz_slopes),
    "residual", the residual norm of its Ritz vector, which bounds the
    term the slope leaves out (the tangent space moves with x), and
    "slope_seconds", the time of the slopes; the adaptive broadening of
    ysrtk.zaverage reads them. Not with expand_rounds="auto"."""
    _check_backend(self)
    from .pyitensor import task
    from .pyitensor.task import check_expansion_keywords,auto_rounds
    check_expansion_keywords(pad_bonds,expand_bonds,expand_rounds)
    rounds = None
    if auto_rounds(expand_rounds):
        if es is None or delta is None:
            raise ValueError("get_poles: expand_rounds=\"auto\" stops on "
                    "the change of the curve on es at the broadening delta; "
                    "pass es= and delta=")
        es = np.atleast_1d(np.asarray(es,dtype=float))
        if es.ndim!=1 or len(es)==0:
            raise ValueError("es must be a one-dimensional array of "
                    "frequencies")
        if not delta>0.0:
            raise ValueError("delta must be positive, got %s"%delta)
        rounds = {}
    elif _remedy: rounds = {} # filled by the rounds when they run
    from .multioperatortk import canonical
    A,B = operatornames.str2MO(self,name,i=i,j=j,
            require_symbolic_for="submode=\"TASK\"")
    if nkry is not None and (isinstance(nkry,bool)
            or not isinstance(nkry,(int,np.integer)) or nkry<1):
        raise ValueError("nkry must be a positive integer, got %r"%(nkry,))
    ground_state(self)
    if self.itensor_version=="julia_live": # MultiOperators, see _julia_mpo
        terms = lambda m: m
    else: terms = lambda m: m.to_terms()
    Adag = None if canonical.is_dagger_pair(A,B) else terms(A.get_dagger())
    scale = operator_scale(A,B)
    if callable(variance): # nothing to check on a vanishing correlator
        select = variance
        variance = lambda w,x: (select(w,x) if np.sum(np.abs(x))
                > WEIGHT_FLOOR*scale else np.zeros(len(w),dtype=bool))
    if derivative is not None and rounds is not None:
        raise ValueError("get_poles: the slopes (derivative=) are not taken "
                "with expand_rounds=\"auto\"")
    doubt = None
    if _remedy:
        def doubt(w,x,v,total):
            weight = float(np.sum(np.abs(x)))
            if max(weight,abs(total))<=WEIGHT_FLOOR*scale: return False,[],0.
            if _vanishing(self,A,B,w,x,es,delta,scale): return False,[],0.
            if abs(total-np.sum(x))>task.AUTO_MISSING*max(weight,abs(total)):
                return True,[],0.
            share,ref = line_shares(w,x,es,delta,height=True)
            # the same poles whatever variances the call asked for
            v = np.where(checked_poles(w,x,share,delta),v,np.nan)
            if loose_poles(w,x,v,share,delta,floor=WEIGHT_FLOOR*scale,
                           error=ROUNDS_ERROR):
                return True,[],0.
            # the lines together: their residuals can add up between them.
            # A line has one checked pole and can hold others, so the
            # residual is also computed where the poles whose variance was
            # not read reach POLE_SHARE of the curve
            y = residual_ceiling(w,x,v,es,delta)
            y = y + ROUNDS_ERROR/POLE_SHARE*((delta/(np.pi*(
                (es[:,None]-w[None,:])**2+delta**2)))@(np.abs(x)*np.isnan(v)))
            top = [k for k in np.argsort(-y) if y[k]>ROUNDS_ERROR*ref
                   and y[k]>=max(y[max(k-1,0):k+2])][:CEILING_POINTS]
            return False,es[top],ROUNDS_ERROR*ref
    sinfo = None if derivative is None else {}
    state,krylov = {},{}
    ws,wt,el,var,dim,ab = session_poles(self,terms(A),terms(B),Adag,
            None if nkry is None else int(nkry),variance=variance,
            terms_ij=terms(A*B),
            pad_bonds=pad_bonds,expand_bonds=expand_bonds,
            expand_rounds=expand_rounds,es=es,delta=delta,
            rounds_info=rounds,
            terms_d=None if derivative is None else terms(derivative),
            slope_info=sinfo,state_info=state,remedy=doubt,
            krylov_info=krylov)
    if _remedy and not rounds: rounds = None # the plain poles stand
    missing = ab-el-complex(np.sum(wt)) # rounding when at most the floor
    if rounds is not None:
        # a curve that a conserved charge forbids has no peak to be off by
        # a share of: its certificate stays as it is, and it is not warned
        rounds["vanishing"] = bool(state["eigenstate"] and
                _vanishing(self,A,B,ws,wt,es,delta,scale))
    weight = max(abs(ab),abs(el)+float(np.sum(np.abs(wt))))
    if abs(missing)>max(1e-6*weight,WEIGHT_FLOOR*scale):
        import warnings
        warnings.warn(
            "submode=\"TASK\": the poles and the elastic term miss %.3g of "
            "the sum rule <A B> = %.6g. The part of B|GS> outside the "
            "one-site tangent space is dropped, which the pole variances "
            "do not show: a bond operator, a fermion operator on a state "
            "of mixed parity (a degenerate Majorana pair), or, for A not "
            "B^dagger, a Krylov space too small for A^dagger|GS>, or a "
            "state of small Schmidt rank (a product state). Raise maxm (or "
            "nkry), project the state onto one parity sector, pass "
            "expand_bonds (with expand_rounds=2 for a product state) to "
            "get_poles, dynamical_correlator, ysr.get_stm_spectrum or "
            "zaverage.stm_poles, or "
            "pad_bonds=\"full\" on a short chain, which makes the tangent "
            "space the whole Hilbert space."
            %(abs(missing),ab.real if ab.imag==0 else abs(ab)),
            RuntimeWarning,stacklevel=3)
    out = dict(omega=ws,weight=wt,elastic=el,variance=var,dimension=dim,
            missing_weight=missing,scale=scale,rounds=rounds,
            eigenstate=state["eigenstate"],krylov=krylov or None)
    if rounds and rounds["rounds"]: # the Lanczos of the last round
        out["krylov"] = dict(steps=rounds["nkry"],change=rounds[
                "krylov_change"],error=rounds["krylov_error"])
    if sinfo is not None:
        out.update(slope=sinfo["slope"],residual=sinfo["residual"],
                   slope_seconds=sinfo["seconds"],
                   krylov_seconds=sinfo["krylov_seconds"])
    return out


def dynamical_correlator(self,es=np.linspace(-1.,10,100),delta=1e-1,
        name=None,i=0,j=0,nkry=None,return_poles=False,variance=None,
        pad_bonds=None,expand_bonds=None,expand_rounds=1):
    """Dynamical correlator from the tangent-space Krylov poles, each one
    broadened into a Lorentzian of half width delta.

    A state set with set_gs() that is not an eigenstate of H is served too:
    the state itself then enters the Krylov space (task.StateAndTangent).

    nkry is the number of Lanczos steps; by default the call takes as many
    as the curve on es needs at this delta (get_poles). A TaskRoundsWarning
    names it when the curve still moves by more than task.EXPAND_TOL of its
    peak over the last tenth of the steps.

    The method checks its tangent space too. The two-site variance is computed for the
    poles whose line (poles closer than CLUSTER*delta together) reaches
    more than POLE_SHARE of the largest line on es (line_shares), and a
    line is in doubt when one of them has sqrt(variance) above
    POLE_SPREAD*delta, or share*variance/delta^2 above POLE_ERROR. With
    neither pad_bonds nor expand_bonds the call enlarges its tangent
    space by itself, from ROUNDS_ERROR in place of POLE_ERROR (the rounds of
    expand_rounds="auto" with expand_bonds=task.AUTO_BONDS, inside a limit
    of cost), also when the
    lines together or missing_weight say that the curve can be off. A
    TaskPoleWarning, a RuntimeWarning, is raised when the rounds end with
    the curve still moving, or when a line is in doubt at keywords the
    caller gave. The curve is returned all the same.

    variance: None (the default) computes it for the poles the check
    reads, or for every pole with return_poles=True; True for every pole;
    "relevant" for the poles the check reads only; False for none, and
    then nothing is checked and the tangent space stays the plain one. With an int pad_bonds below the bound the
    padded directions inflate the variance, so it is not checked (the
    default computes it only with return_poles=True, as before); with
    pad_bonds="full" it is zero, and the default computes it only with
    return_poles=True.

    With return_poles=True returns (es, correlator, info), info being
    get_poles()'s dict: "variance" holds the variance of every pole, or
    of the checked poles with NaN for the others under
    variance="relevant", and "loose_poles" the lines the check flagged
    (loose_poles; empty when none, None when nothing was checked).
    "curve_error" is the largest residual_ceiling over the peak of the
    curve, and info["rounds"] is not None, with "automatic" True, when the
    call enlarged its space.
    pad_bonds, expand_bonds and expand_rounds are get_poles()'s. With
    expand_rounds="auto" the rounds stop on the curve on es at this delta,
    info["rounds"] is their certificate, and a TaskRoundsWarning is raised
    when they end with the curve still moving, or when the guard on the
    ground state fails (task.state_guard), naming maxm with cutoff=0; its
    text is info["rounds"]["warning"]."""
    if delta<=0.0: raise ValueError("delta must be positive, got %s"%delta)
    if variance not in (None,True,False,"relevant"):
        raise ValueError("variance must be None, True, False or "
                         "\"relevant\", got %r"%(variance,))
    if es is None: raise ValueError("es must be an array of frequencies")
    es = np.atleast_1d(np.asarray(es,dtype=float))
    if es.ndim!=1: raise ValueError("es must be a one-dimensional array "
            "of frequencies, got shape %s"%(es.shape,))
    check = variance is not False and not _int_pad(pad_bonds)
    if variance is None:
        if return_poles: variance = True
        elif check and pad_bonds!="full": variance = "relevant"
        else: variance = False
    # the default keywords: the call may enlarge its tangent space by itself
    auto = check and pad_bonds is None and expand_bonds is None
    if variance=="relevant":
        variance = lambda w,wt: checked_poles(w,wt,
                line_shares(w,wt,es,delta),delta)
    elif variance is True and auto:
        variance = lambda w,wt: np.ones(len(w),dtype=bool)
    p = get_poles(self,name=name,i=i,j=j,nkry=nkry,variance=variance,
            pad_bonds=pad_bonds,expand_bonds=expand_bonds,
            expand_rounds=expand_rounds,es=es,delta=delta,_remedy=auto)
    where = "get_dynamical_correlator(submode=\"TASK\")"
    rounds = p["rounds"]
    own = rounds is not None and bool(rounds.get("automatic"))
    if rounds is None or (own and not rounds["rounds"]):
        _warn_krylov(self,p,es,delta,where)
    elif own: _warn_state(rounds,where,maxm=self.maxm)
    else: warn_unconverged_rounds(rounds,where,maxm=self.maxm)
    found = None
    limit = UNSETTLED_ERROR if own and not rounds["rounds"] and \
            rounds["stop"]=="work" else POLE_ERROR
    if check and p["variance"] is not None:
        share,ref = line_shares(p["omega"],p["weight"],es,delta,height=True)
        var = p["variance"]
        if auto: # the poles that get_poles read to start the rounds, so that
            # return_poles=True, with every variance, warns as a plain call
            var = np.where(checked_poles(p["omega"],p["weight"],share,delta),
                           var,np.nan)
        found = loose_poles(p["omega"],p["weight"],var,share,
                            delta,floor=WEIGHT_FLOOR*p["scale"],ref=ref,
                            error=limit)
        top = residual_ceiling(p["omega"],p["weight"],var,es,delta)
        p["curve_error"] = float(np.max(top))/ref if ref>0. else 0.
        if own and rounds["converged"]: found = [] # the curve has settled
        elif own and not found and p["curve_error"]>limit:
            v = np.nan_to_num(np.abs(var))
            k = int(np.argmax(share*v)) # no single line, but all together
            found = [dict(omega=float(p["omega"][k]),share=float(share[k]),
                spread=float(np.sqrt(v[k])),width=float(delta),
                height=float(share[k]*ref))]
        if own and not rounds["converged"] and "residual" in rounds:
            # the rounds started on poles whose variance is not read, and
            # did not fit: a line with the variance of that residual
            w0,bound = rounds["residual"]
            if ref>0.:
                p["curve_error"] = max(p["curve_error"],bound/ref)
                if not found and bound>limit*ref:
                    h = float(np.sum(np.abs(p["weight"])*delta/(np.pi*(
                        (w0-p["omega"])**2+delta**2))))
                    found = [dict(omega=w0,share=h/ref,height=h,width=
                        float(delta),spread=float(delta*np.sqrt(bound/h)))]
        warn_loose_poles(found,where,error=p["curve_error"],
            rounds=rounds if own else None,cure=(
            LOOSE_POLE_CURE_SET_STATE if not p["eigenstate"] else
            None if rounds is None or own else LOOSE_POLE_CURE_ROUNDS))
    ws = np.concatenate([p["omega"],[0.]])
    wt = np.concatenate([p["weight"],[p["elastic"]]])
    lor = delta/(np.pi*((es[:,None]-ws[None,:])**2+delta**2))
    if return_poles:
        p["loose_poles"] = found
        return es,lor@wt,p
    return es,lor@wt
