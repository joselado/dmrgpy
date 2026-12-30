import warnings
import numpy as np
from . import mps


# The excited-state check: a state warns when its energy variance is above
# EXCITED_VARIANCE_FACTOR times that of the ground state of the same solve,
# floored at EXCITED_VARIANCE_FLOOR*S^2, S = groundstate.energy_scale. The
# floor is relative so that the verdict does not change when H is scaled;
# it sits about ten times above the roundoff of the exact variance (1e-14
# to 1e-13 S^2 on exact states, 12 sites). Measured on 12 to 40 sites
# (Heisenberg, t-V, XXZ in a field, v3 and "python", H scaled by 1e-3, 1
# and 1e3, 2026-12-06): states solved to maxm=48 in 10 sweeps sit at up to
# 29 times the reference, growing with the size, and the v3 penalty states
# of the XXZ chain that mixed two levels at 78 to 28000 times (the one at
# 78, 2e-7 of S off in energy, is missed).
#
# A solve whose ground state is as loose as its excited states
# (small maxm, few sweeps) gives ratios of order 1, so every state,
# the ground state included, also warns when its variance is above
# EXCITED_VARIANCE_BOUND*S^2. Measured on the same three chains at
# 12, 24, 40, 60 and 100 sites, v3 and "python", three states per solve
# (2026-12-06): converged states (maxm=64 in 12 sweeps to 60 sites, maxm=128
# in 10 sweeps at 60 and 100 on v3) sit at 3e-11 S^2 and below, the short
# schedules from 24 sites on at 9e-10 S^2 and above for maxm=20 in 6 sweeps,
# 1e-7 and above for maxm=10 in 4 sweeps, 1.7e-6 and above for maxm=4 in
# 2. The bound is set by that separation, a factor 28 on var/S^2 and 11
# on the per-site var*L/S^2. The energy error of a state, in units of S,
# is about L to 3L times its var/S^2 (6 to 11 times at 12 sites, 105 to
# 300 times at 100 sites), so a state at the bound is off by about 1e-9 of
# S at 12 sites and 1e-8 to 3e-8 of S at 100 sites. maxm=64 at 100 sites
# ("python", XXZ) reaches 1.3e-10 and warns, and its ground state is 1.8e-9
# of S above that of maxm=128. The old default maxm=30 in 15 sweeps was
# above the bound from 24 sites on (up to 1.1e-8 S^2 at 100 sites,
# energies off by up to 1.5e-6 of S), so the default is maxm=64 since
# 2026-12-06 (the author's pick): silent to 60 sites, it warns at 100. Not caught by
# either test: the third v3 penalty state of the XXZ chain at 100 sites,
# maxm=128, at 7.4e-11 S^2 and 74 times the reference, whose energy is
# 4e-7 of S above the "python" one at maxm=64, 5500 times its var/S^2:
# the error goes as the variance over the gap to the nearest level, and
# a close level gives a large error at a small variance.
EXCITED_VARIANCE_FACTOR = 100.0
EXCITED_VARIANCE_FLOOR = 1e-12
EXCITED_VARIANCE_BOUND = 1e-10


# How far below the ground-state solve a level has to be, relative to the
# energy scale of H, for the warning that this solve missed the ground state.
BELOW_GROUND_TOL = 1e-7


def _warn_unconverged_excited_states(energies,fluctuations,scale=None,
        factor=EXCITED_VARIANCE_FACTOR,floor=EXCITED_VARIANCE_FLOOR,
        bound=EXCITED_VARIANCE_BOUND,maxm=None,nsweeps=None):
    """scale is the energy scale S of H (groundstate.energy_scale); the
    reference variance is floored at floor*S^2. Without a scale the floor
    is relative to the largest |E| of the states, the same bound up to a
    factor of order one. A state also warns, the ground state included,
    when its variance is above bound*S^2 whatever the ground state's:
    this catches a solve whose bond dimension or sweeps are too few for
    every state alike, which the ratio to the ground state cannot see.
    One warning per state, whichever test fires.

    fluctuations[i] is the energy variance <(H-<H>)^2> of the i-th
    returned state, with nothing truncated (_session_variances).
    fluctuations[0] is the plain, unpenalized ground state's own
    fluctuation: a reliable per-Hamiltonian reference for how tight DMRG
    can make a genuine eigenstate at the current maxm/cutoff/nsweeps.
    States i>0 come from the overlap-penalty method instead, which has a
    confirmed failure mode (pyitensor/dmrg.py's dmrg_excited docstring:
    the penalized local solve can settle into a spurious, wrong-energy
    stationary point that more sweeps/weight cannot fix) that the plain
    ground-state solve doesn't share -- so a fluctuation many times above
    that reference is a cheap, already-computed sign a state is not a
    clean eigenstate, worth surfacing even though nothing here can fix it
    automatically."""
    if scale is None:
        scale = max(abs(complex(e)) for e in energies)
    s2 = float(scale)**2
    ref = max(fluctuations[0],floor*s2,1e-300)
    for i,f in enumerate(fluctuations):
        loose = f>bound*s2 # the schedule is too short for this state
        mixed = f>factor*ref # far above the ground state of the same solve
        if not (loose or mixed): continue
        what = "ground state" if i==0 else "excited state"
        msg = ("excited_states: state {} (E={:.6g}) has energy fluctuation "
               "<H^2>-<H>^2 = {:.3g}".format(i,energies[i],f))
        if loose:
            msg += (", {:.2g} of the squared energy scale of H, above the "
                    "bound {:g}: this {} is not converged; raise maxm{} or "
                    "nsweeps{}".format(f/max(s2,1e-300),bound,what,
                    "" if maxm is None else " (now {})".format(maxm),
                    "" if nsweeps is None else " (now {})".format(nsweeps)))
        if mixed:
            msg += (", {:.1f}x the reference ({:.3g}, the ground state's or "
                    "{:g} of the squared energy scale of H if larger) -- this "
                    "excited state may not have converged to a genuine "
                    "eigenstate; treat its energy and wavefunction with "
                    "caution".format(f/ref,ref,floor))
        warnings.warn(msg)
    # an energy is a variational bound, so a level below state 0 proves that
    # the ground-state solve ended above the ground state
    low = min(np.real(complex(e)) for e in energies)
    miss = np.real(complex(energies[0]))-low
    if miss>BELOW_GROUND_TOL*float(scale):
        warnings.warn("excited_states: a level at E={:.10g} is {:.3g} below "
                "the energy of the state the chain holds as its ground state "
                "({:.10g}): its solve missed the ground state, or the state "
                "was set by hand. gs_energy() and the correlators still use "
                "it. Solve again with get_gs(best=True, n=5) or raise maxm "
                "and nsweeps".format(low,miss,
                np.real(complex(energies[0]))))


def _scale(self,energies):
    """The energy scale of H the excited-state check is relative to, at most
    MOVING_SHARE times the terms that move something, as in
    groundstate.sweep_tolerance. Relative to a penalty of 3e3 in H a level that
    was 3.5e-3 off passed the check. v3 reads the variance with the rounding
    of S^2, S the full scale, so its scale is not below 1e-2 S."""
    from .groundstate import energy_scale,moving_scale,MOVING_SHARE
    s = energy_scale(self,np.real(energies[0]) if len(energies) else None)
    moving = MOVING_SHARE*moving_scale(self)
    least = 1e-6 if self.itensor_version=="python" else 1e-2
    return min(s,max(moving,least*s)) if moving>0.0 else s


def get_excited_states_dmrg(self,n=2,noise=0.0,scale=10.0,_nextra=0):
    """
    Excited states via the in-process pybind11 extension
    (mpscpp2/chain_session.h's Chain::excited_states). The "noise" kwarg is
    intentionally not passed through: in the old file-based backend it was
    written to tasks.in under the key "noise", but get_sweeps.h actually
    read the (differently spelled) key "moise" for the Sweeps object, so
    that kwarg never actually affected anything even before this backend
    was removed -- not reproducing a pre-existing no-op.

    The last _nextra of the n states are additions of the caller, and
    "python" returns fewer when it finds no state for them.
    """
    from .groundstate import warn_two_site
    warn_two_site(self,"The DMRG excited-state search")
    if self.itensor_version=="julia_live":
        from .mpsjulialive import excited as exjl
        energies,wfs = exjl.get_excited_states_dmrg(self,n=n,noise=noise,
                scale=scale)
        # the per-state variance the session backends return with their
        # states, computed here, so a penalized state that did not
        # converge is flagged on julia_live too
        from . import vev as _vev
        fluctuations = [abs(_vev.energy_variance(self,self.hamiltonian,
                wf=w)) for w in wfs]
        _warn_unconverged_excited_states(energies,fluctuations,
                scale=_scale(self,energies),
                maxm=self.maxm,nsweeps=self.nsweeps)
        self.excited_variances = np.abs(np.array(fluctuations))
        return energies,wfs
    wf0 = self.get_gs()
    from .groundstate import sweep_noise,sweep_cutoff,free_band_edge
    free_band_edge(self) # the penalty is set by the width of the spectrum
    self._session.set_sweep_params(self.maxm,self.nsweeps,sweep_cutoff(self),
                                   sweep_noise(self))
    self._session.set_verbose(self.verbose)
    self._session.set_mpomaxm(max(self.maxm,self.mpomaxm))
    kw = dict(nextra=_nextra) if self.itensor_version=="python" else {}
    energies,fluctuations,handles = self._session.excited_states(
            n,scale,self.excited_gram_schmidt,**kw)
    wfs = [mps.MPS(MBO=self,cpp_handle=h).copy() for h in handles]
    _warn_repeated_states(self,energies,handles)
    _warn_open(self)
    fluctuations = _session_variances(self,fluctuations,wfs)
    _warn_unconverged_excited_states(energies,fluctuations,
            scale=_scale(self,energies),
            maxm=self.maxm,nsweeps=self.nsweeps)
    # the exact variance of every state, read by degeneracy._level_accuracy
    self.excited_variances = np.abs(np.array(fluctuations))
    return np.array(energies),wfs


def _warn_open(self):
    """Warn when the session found a state below the highest one returned."""
    if self.itensor_version in (3,"python") and self._session.excited_open():
        warnings.warn("excited_states: solves for further states of the "
                "sector kept ending below the highest level returned, so a "
                "level may be missing: ask for more states, or fix every "
                "charge that H conserves with set_conserved_sector")


def _warn_repeated_states(self,energies,handles,tol=0.1):
    """Warn when two of the states the session returned are one state: a
    solve of the penalty method that stayed in a state found before it,
    after the retries of the session. Its level is then absent."""
    if self.excited_gram_schmidt: return # orthogonal by construction
    for j in range(1,len(handles)):
        for i in range(j):
            w = abs(self._session.overlap(handles[i],handles[j]))**2
            if w<=tol: continue
            warnings.warn("excited_states: states {} (E={:.8g}) and {} "
                    "(E={:.8g}) have an overlap of {:.2g} squared, so one "
                    "level is missing, or n is larger than the number of "
                    "states of the sector; ask for more states or use "
                    "mode=\"ED\" on a small chain".format(i,energies[i],j,
                    energies[j],w))
            break


def _session_variances(self,fluctuations,wfs):
    """The energy variance of each state the session returned, with
    nothing truncated. "python" and v3 compute it in the session: "python"
    by two layers of H-E in one contraction, with one exact apply of H-E
    where that is not above its rounding, v3 as <H H> - 2E<H> + E^2 by the
    operator set of the session's own H (Chain::energy_fluctuation), two
    uncompressed layers and nothing applied, so an H set as an MPO and a
    sector are covered; its floor is the roundoff of numbers of order E^2
    (3e-11 at E = -81). v2's Chain::
    energy_fluctuation applies H truncated to maxm, which keeps E|psi> and
    cuts the residual (H-E)|psi>, the quantity measured, so it read 2e-3
    to 4e-2 of the variance (2026-12-06); v2 is frozen and its states are
    measured here by vev.energy_variance, the route of
    gs_energy_fluctuation(). On v3 an H with a constant is measured again
    without it (_variances_without_constant)."""
    if self.itensor_version==3:
        return _variances_without_constant(self,fluctuations,wfs)
    if self.itensor_version!=2: return [abs(f) for f in fluctuations]
    from . import vev as _vev
    return [abs(_vev.energy_variance(self,self.hamiltonian,wf=w))
            for w in wfs]


def _variances_without_constant(self,fluctuations,wfs):
    """The v3 variances of the states, measured again on H-C when H, a
    MultiOperator, has a constant C. <H H> - 2E<H> + E^2 is a difference of
    numbers of order E^2, so its roundoff, eps E^2, grows with C: on an
    8-site Heisenberg chain with C/S = 470, states that match ED to 1e-11
    read 1.3e-10 to 2e-10 S^2 and warned "raise maxm", where
    vev.energy_variance gives 1e-25 S^2. The variance does not depend on
    C, so the same operator set of H-C, built from the terms of H without
    its constant ones (Chain::operator_set_matrix_element), gives it at the
    roundoff of the energy without C. Nothing changes for C=0. An H set as
    an MPO keeps the session's number, and so its constant (2026-12-10
    audit)."""
    out = [abs(f) for f in fluctuations]
    h = self.hamiltonian
    if not hasattr(h,"op"): return out # an H set as an MPO
    from .groundstate import (coefficient_scale,constant_free_mpo,
            two_layer_variance)
    if coefficient_scale(h)[1]==0: return out
    h0 = constant_free_mpo(self)
    if h0 is None: return out # H is a constant: every state is exact
    return [abs(two_layer_variance(self._session,h0,w.cpp_handle)[0])
            for w in wfs]


def get_excited_states_sa(self,n=2,nguard=0):
    """
    Excited states by state-averaged two-site DMRG (pyitensor/sadmrg.py):
    the n lowest eigenstates in one sweep sequence, one MPS whose center
    carries a state index, no overlap penalty and no ground state solved
    first. nguard solves n+nguard states and returns the n lowest, for an n
    that would cut a degenerate level. The solver is that of "python"; a
    chain on itensor_version=3 or "julia_live" solves there and gets the
    states back exactly (import_mps). The states come back orthonormal and
    diagonal in H in their span, so there is no purification step.
    """
    if self.itensor_version in (3,"julia_live"):
        sector = self.conserved_sector
        chain = self.clone()
        chain.setup_python()
        if sector: chain.set_conserved_sector(**sector)
        es,wfs = get_excited_states_sa(chain,n=n,nguard=nguard)
        self.excited_variances = chain.excited_variances
        return es,[self.import_mps(w) for w in wfs]
    if self.itensor_version!="python":
        raise NotImplementedError(
            "method=\"state_averaged\" runs on itensor_version=\"python\", "
            "3 and \"julia_live\" (this chain uses %s); use the default "
            "method=\"penalty\""%repr(self.itensor_version))
    from .groundstate import _session_parameters, send_hamiltonian
    _session_parameters(self)
    send_hamiltonian(self) # H on the session, without solving a ground state
    energies,fluctuations,handles = self._session.excited_states_sa(n,nguard)
    _warn_open(self)
    _warn_unconverged_excited_states(energies,fluctuations,
            scale=_scale(self,energies),
            maxm=self.maxm,nsweeps=self.nsweeps)
    # the variance of every state, read by degeneracy._level_accuracy
    self.excited_variances = np.abs(np.array(fluctuations))
    wfs = [mps.MPS(MBO=self,cpp_handle=h).copy() for h in handles]
    return np.array(energies),wfs


EXCITED_METHODS = ("penalty","state_averaged")

# the keywords get_excited_states_dmrg takes besides n: scale= sets the
# overlap penalty between states and noise= is a no-op kept for old calls,
# so neither has anything to act on at n=1
PENALTY_ONLY_KEYWORDS = ("noise","scale")
# and those of the Krylov search of a non-Hermitian Hamiltonian
# (excited_states_non_hermitian), which n=1 replaces by one ground-state
# solve
KRYLOV_ONLY_KEYWORDS = ("recursive","maxit","ncv","nextra","nkry_min",
        "nkry_max")


def hilbert_dimension(self):
    """The dimension of the chain's Hilbert space, or None when a site
    code is one this function does not know how to size. self.sites holds
    per-site *codes*, not dimensions: an int >=2 is the local dimension
    (spin/boson sites), 0 is the spinless-fermion code (dimension 2), 1
    is the native spinful-electron code (dimension 4) and -1, -2, -3 are
    the parafermions Z2, Z3, Z4. Any other code is
    not guessed, since a wrong guess would reject a legal request. A
    conserved sector is not counted: this is the full space."""
    SITE_DIM = {0:2, 1:4, -1:2, -2:3, -3:4}
    dim = 1
    for d in self.sites:
        try: di = int(d)
        except (TypeError,ValueError): return None
        if di in SITE_DIM: dim = dim*SITE_DIM[di]
        elif di>100: dim = dim*(di-100) # a boson site of di-100 levels
        elif di>=2: dim = dim*di
        else: return None
    return dim


def sector_dimension(self):
    """The number of basis states of the chain's conserved sector, or None
    when no sector is set or a site code has no charge table. Counted
    from the charges of the site types alone, by a dynamic program over
    the sites that keeps the number of product states per partial charge
    (the counting version of pyitensor/sector.py's sector_state_plan), so
    it costs nothing at any size and builds no ED object. The charges and
    their units are those of set_conserved_sector on every backend (Sz in
    2*Sz units), and a site that does not carry a quantity adds 0 to it."""
    sector = dict(getattr(self,"conserved_sector",None) or {})
    if not sector: return None
    from .multioperatortk.charge import chain_sites
    from .pyitensor.sites.siteset import wrap
    names = sorted(sector)
    target = tuple(int(sector[k]) for k in names)
    try: sites = chain_sites(self)
    except (ValueError,TypeError,KeyError): return None
    # a quantity that no site carries is not counted, rather than counted
    # as 0
    mod = sites.moduli(names)
    if any(not m and not any(k in own for own in sites.offered())
           for k,m in zip(names,mod)): return None
    counts = {tuple(0 for _ in names):1}
    for i in range(1,sites.length()+1):
        local = [sites.state_charge(i,st,names)
                 for st in range(1,sites.dim(i)+1)]
        new = {}
        for q,c in counts.items():
            for l in local:
                p = wrap(tuple(a+b for a,b in zip(q,l)),mod)
                new[p] = new.get(p,0)+c
        counts = new
    return counts.get(target,0)


def space_dimension(self,mode="DMRG"):
    """The most states an excited-state search of this chain can return
    under mode=: the dimension of the ED space (the conserved sector, if
    one is set), which the ED readers refuse to exceed, or on DMRG that of
    the conserved sector (sector_dimension) when one is set and of the
    full Hilbert space otherwise (hilbert_dimension, None when unknown).
    For the callers that grow n until a level closes, which used to rely
    on the ED readers cutting n to the dimension with no word."""
    from .edtk.edchain import EDchain
    if isinstance(self,EDchain): return self.get_hamiltonian().shape[0]
    if self.get_mode(mode=mode)=="ED":
        return self._ed_reader().get_hamiltonian().shape[0]
    dim = sector_dimension(self)
    return hilbert_dimension(self) if dim is None else dim


def get_excited(*args,**kwargs):
    """Return the excited state energies"""
    (es,ws) = get_excited_states(*args,**kwargs)
    return np.array(es)



def remove_none(ws):
    wout = []
    for w in ws:
        if w is not None: wout.append(w)
    return wout



def _set_state_is_no_level(self):
    """Whether the state of the chain was set by hand and is not an eigenstate
    of H: its energy variance is above EXCITED_VARIANCE_BOUND of the squared
    energy scale, the bound at which a state of the search warns. v2 has no
    way to move a state between two chains and is left out."""
    from . import groundstate,vev
    if self.itensor_version==2 or not groundstate.state_supplied(self):
        return False
    wf = self.get_gs() # takes the state, or sweeps from one given as a start
    if not groundstate.state_supplied(self): return False
    var = abs(vev.energy_variance(self,self.hamiltonian,wf=wf))
    return bool(var>EXCITED_VARIANCE_BOUND*_scale(self,[self.gs_energy()])**2)


def _levels_of_a_copy(self,**kwargs):
    """get_excited_states() of a copy of the chain, which solves its own ground
    state, for a chain whose state was set by hand and is no eigenstate. The
    search takes the state of the chain as its lowest level and looks for the
    others orthogonal to it, so no level was then one of H: <x|H|x> in the
    place of the ground state, and the next ones up to 0.02 off on 6 spins.
    The states go to this chain, which keeps its own."""
    from .groundstate import ground_state_clone
    warnings.warn("excited_states: the state of the chain was set by hand "
            "(set_gs(), set_initial_wf() or gs_energy_generalized()) and is "
            "not an eigenstate of H, so the levels are solved from the "
            "ground state of H, on a copy of the chain. gs_energy(), vev() "
            "and the correlators still use the state set by hand",
            RuntimeWarning,stacklevel=4)
    chain = ground_state_clone(self)
    es,ws = get_excited_states(chain,**kwargs)
    self.excited_variances = getattr(chain,"excited_variances",None)
    ws = [self.import_mps(w) for w in ws]
    for w in ws: w.set_MBO(self)
    return es,_grade_sector_states(self,ws)


def get_excited_states(self,n=2,purify=True,method="penalty",from_held=False,
        **kwargs):
    """Excited states. method="penalty" (the default) is the overlap-penalty
    search, one DMRG per state; method="state_averaged" is state-averaged
    DMRG on itensor_version="python" (get_excited_states_sa), which takes
    nguard= and no other keyword.

    The search starts from the state of the chain. One set by hand that is an
    eigenstate, a member of a degenerate level for one, is the first level.
    One that is not gives no levels, and a copy of the chain is solved instead
    (_levels_of_a_copy). from_held=True is for submode="EX" (dcex.py), whose
    basis has to hold the state it measures."""
    if method not in EXCITED_METHODS:
        raise ValueError("get_excited_states: unknown method %r, expected "
                         "one of %s"%(method,EXCITED_METHODS))
    # A request for more states than the Hilbert space holds has no answer
    # and no clean failure: the non-Hermitian Krylov route in particular
    # spins for minutes printing "state is not normalizable" once it runs
    # out of directions (seen with dcex's own default nex=20 on a 4-site
    # spin-1/2 chain, dimension 16), rather than saying so. In a conserved
    # sector the space is the sector: the penalty route returned fewer
    # states than asked with no error (one of n=2 at 4 sites, Sz=4, after
    # three "not normalizable" prints), as ED refuses since 2026-12-06.
    sdim = sector_dimension(self)
    dim = hilbert_dimension(self) if sdim is None else sdim
    if dim is not None and dim>0 and n>dim:
        if sdim is None:
            raise ValueError(
                "get_excited_states: asked for %d states, but this chain's "
                "Hilbert space has dimension %d"%(n,dim))
        raise ValueError(
            "get_excited_states: asked for %d states, but the conserved "
            "sector %s of this chain has dimension %d"
            %(n,dict(self.conserved_sector),dim))
    # the residuals of the non-Hermitian Arnoldi route belong to its last
    # call only
    self.excited_residuals = None
    H = self.hamiltonian # make a check
    if method=="state_averaged":
        # before the n==1 shortcut and the purify branch, so that n=1 runs
        # the state-averaged solve too
        if not self.is_hermitian(H):
            raise ValueError("method=\"state_averaged\" needs a Hermitian "
                             "Hamiltonian")
        return get_excited_states_sa(self,n=n,**kwargs)
    if not self.is_hermitian(H): # non-Hermitian Hamiltonians
        if n==1 and self.itensor_version in (2,3,"python","julia_live"):
            # ground state only: use the same NH-DMRG solve gs_energy()
            # routes to (groundstate.py's non-Hermitian branch), so the
            # two entry points cannot return different eigenpair members
            # of a degenerate multiplet or differently-normalized states
            # the keywords of the search have nothing to act on there
            kwargs = {k:v for k,v in kwargs.items()
                      if k not in PENALTY_ONLY_KEYWORDS+KRYLOV_ONLY_KEYWORDS}
            e0 = self.gs_energy(**kwargs)
            return (np.array([e0]),[self.wf0.copy()])
#        print("Non-Hermitian Hamiltonian, using Arnoldi method")
        return excited_states_non_hermitian(self,n=n,**kwargs)
    if not from_held and _set_state_is_no_level(self):
        return _levels_of_a_copy(self,n=n,purify=purify,**kwargs)
    if n==1: # workaround for just the ground state
        # the keywords of the overlap-penalty search (PENALTY_ONLY_KEYWORDS,
        # which get_excited_states_dmrg takes at n>=2 and the ED reader at
        # any n) have no penalty to act on with one state; they are dropped
        # here, and anything else still goes to get_gs/gs_energy, which
        # refuse an unknown keyword
        kwargs = {k:v for k,v in kwargs.items()
                  if k not in PENALTY_ONLY_KEYWORDS}
        w = self.get_gs(**kwargs)
        e0 = self.gs_energy(**kwargs)
        # np.array, not a bare list: every other return of this function
        # (the non-Hermitian n==1 short circuit three lines above,
        # get_excited_states_dmrg, the purify branch, and the whole ED
        # route) hands back an ndarray of energies, and consumers index
        # it as one -- groundstate.get_gs_manifold does
        # es[np.abs(es-e0)<tol], which raises TypeError on a list. This
        # was the single (n,mode) combination in the API returning a
        # different type.
        return (np.array([e0]),[w]) # return
    if not purify: # just compute excited states
        return get_excited_states_dmrg(self,n=n,**kwargs) # compute 
    else: # purify the states
        # two extra states to purify with, but never more than the space
        # (the sector, when one is set) holds: the guard above checks n
        # only, and on "python" an extra state with no room in a sector
        # left it through the charge penalty and raised for a legal n
        # (n=6 of the 6 states of Nf=2 on 4 spinless sites)
        nsolve = n+2 if (dim is None or dim<=0) else min(n+2,dim)
        es,ws = get_excited_states_dmrg(self,n=nsolve,_nextra=nsolve-n,**kwargs)
        ws = gram_smith(ws) # orthogonalize the MPS
        ws = remove_none(ws) # remove None wavefunctions
        ne = len(ws) # number of states
        # rediagonalize the Hamiltonian in this subspace once, taking
        # both refined eigenvalues and eigenvectors from the same
        # O(ne^2) representation matrix (this used to be built twice:
        # once here just for eigvalsh's eigenvalues, then again from
        # scratch inside rediagonalize for the eigenvectors)
        from .algebra.arnolditk import rediagonalize
        # one MPO of H for all the pairs: v3 and julia_live build it in
        # every <i|H|j> of a MultiOperator ("python" keeps the last one)
        if self.itensor_version in (3,"julia_live") and hasattr(H,"op"):
            H = self.toMPO(H)
        es,ws = rediagonalize(H,ws) # rediagonalize
        if ne<n: n = ne # redefine
        return (es[0:n],_grade_sector_states(self,ws[0:n]))


def _grade_sector_states(self,ws):
    """The states ws of a conserved sector on itensor_version="python" with
    their bond bases graded by the charges of the sector (pyitensor's
    grading.py), in place. The session grades the states it solves; the
    purified states are sums of them, and a sum is split by the dense SVD,
    which leaves bond bases that are not closed under the charges when it
    truncates. Other backends and chains without a sector return ws as it
    is."""
    session = getattr(self,"_session",None)
    if self.itensor_version=="python" and getattr(session,"sector",None):
        for w in ws:
            session._grade(w.cpp_handle,"get_excited_states")
    return ws


from .algebra.arnolditk import gram_smith


# The residual above which a returned non-Hermitian state is reported,
# relative to c + |E - e_id|, the scale of nhdmrg()'s certificate. On MPS
# it is at least NH_EXCITED_CUTOFF_FACTOR*sqrt(cutoff): the compressions of
# the Arnoldi route leave a residual of about ten times sqrt(cutoff) for a
# state whose bond dimension does not truncate (9e-6 at the default cutoff
# of 1e-12, 5e-8 at 1e-16, PT chain, 10 sites), and the factor 30 is that
# floor with a margin of three (docs/nh_eigensolver_plan.md).
NH_EXCITED_TOL = 1e-6
NH_EXCITED_CUTOFF_FACTOR = 30.


def send_session_parameters(self):
    """Send the chain's maxm, cutoff and sweep parameters to the session
    (v2, v3, "python"; julia_live reads them from the chain). The session
    holds the bond dimension every product and sum of the Arnoldi routes
    is truncated at, and nothing else on those routes sends it: a maxm
    raised after a cached is_hermitian() left the session at its old
    value."""
    if self.itensor_version in (2,3,"python") and \
            getattr(self,"_session",None) is not None:
        from .groundstate import _session_parameters
        _session_parameters(self)


def search_space_dimension(self):
    """The dimension of the space an Arnoldi search of this chain moves
    in: that of the conserved sector when one is set (sector_dimension,
    counted from the site charges at any size), otherwise that of the
    full Hilbert space, or None when unknown."""
    dim = sector_dimension(self)
    return hilbert_dimension(self) if dim is None else dim


def _sector_constraint(self):
    """sum_k (Q_k - q_k)^2 of the chain's conserved sector on "python",
    with 1 minus the projector for a charge modulo n, None otherwise: the constraint of the diagonalization in the span
    (arpacktk.rayleigh_ritz). The dense SVDs of "python" leak about 1e-16
    of amplitude into the other sectors, and a search for the lowest
    levels amplifies it as a sweep does, toward lower levels of other
    sectors. Taking only the directions of the span with a charge
    variance below 1/2 keeps the returned states in the sector. With H
    alone, the PT chain at Sz=0 returned a level of Sz=+-1 (6 and 8
    sites); a penalty lambda*(Q-q)^2 in the operator of the search
    stretched its spectrum and the search stalled (420 s, residual 1e-2
    on 8 sites), and in the small matrix only it widened the Ritz tie
    window to 6e-5 through the penalized values. v3 and julia_live keep
    the sector in their indices and need nothing."""
    from .algebra import arnolditk
    sector = getattr(self,"conserved_sector",None)
    if not sector or self.itensor_version!="python" or \
            arnolditk.arnoldimode!="DMRG":
        return None
    from .multioperatortk.charge import modular_projector
    try: ops = self.get_sector_charge_operators()
    except NotImplementedError: ops = dict()
    modular = self.get_modular_charge_operators()
    out = 0
    for name,target in dict(sector).items():
        if name in modular: # 1-P, P the projector on the charge
            out = out + 1 - modular_projector(self,name,target)
            continue
        q = ops[name]-target
        out = out + q*q
    return out


def _check_in_sector(self,n,es):
    """Raise when fewer than n of the states the search found are in the
    conserved sector ("python"): when lower levels lie in other sectors
    the leak of the dense SVDs grows toward them over the restarts, as in
    a power iteration. On the non-reciprocal chain of 8 sites at Nf=2 the
    second state was a level of Nf=3 before the constraint, with a
    residual of 2e-6, and before 2026-11-30 the first state was the global
    ground state, of Nf=4."""
    if len(es)<n:
        raise RuntimeError("get_excited_states: on itensor_version="
            "\"python\" in the sector %s the Arnoldi route found %d states "
            "of the sector for n=%d: lower levels of other sectors took over "
            "the search. Use itensor_version=3, whose indices hold the "
            "sector, or mode=\"ED\""%(dict(self.conserved_sector),len(es),n))


def excited_states_non_hermitian(self,n=3,recursive=False,
        maxit=40,ncv=None,nextra=6,nkry_min=None,nkry_max=None,scale=None,
     **kwargs):
    """The n eigenpairs of smallest real part of a non-Hermitian
    Hamiltonian, by the implicitly restarted Arnoldi method of
    algebra/arpacktk.py, followed by the diagonalization of H in the span
    of the states found (arpacktk.rayleigh_ritz).

    - recursive=False (default): one search for n+nextra levels with a
      Krylov space of ncv=40, of which the n most wanted are kept.
      recursive=True: one search per state, each deflated against the
      ones before, ncv=10, the default before 2026-11-30. One search
      found the four lowest levels of the two 10-site chains of
      docs/nh_eigensolver_plan.md in three seeds of three, where the
      recursive search found two of four on the non-reciprocal chain and
      returned Schur vectors, residual 0.3 to 0.6, before the
      diagonalization in the span was added. A degenerate copy is found
      by rounding only, as in ARPACK, since one search starts from one
      vector.
    - ncv defaults to max(40, 2*(n+nextra)+1). ncv and n+nextra are capped
      by the dimension of the space (search_space_dimension, the conserved
      sector when one is set); an explicit ncv shrinks nextra to ncv-2-n.
      A space of fewer than n+2 states, which no search fits in, is
      diagonalized in all of its product states (_whole_space). On v2 it
      raises ValueError, as an explicit ncv below n+2 does. nextra is
      not used with recursive=True.
    - On "python" in a conserved sector the diagonalization in the span
      keeps only the directions of the sector (_sector_constraint), and
      fewer than n of them raises.
    - The residual ||H x - E x|| of every returned state is measured, with
      nothing truncated on MPS, relative to the scale of nhdmrg()'s
      certificate, and stored as self.excited_residuals; a warning names
      every state above NH_EXCITED_TOL, on MPS above the larger of it and
      NH_EXCITED_CUTOFF_FACTOR*sqrt(cutoff). The Ritz bound of the search
      is not used: under truncation it read 1e-8 for a residual of 0.1
      (maxm=20, 10 sites).
    - The energies are one-sided, <x|H|x> of the normalized right state,
      first order in its error, while the NH-DMRG ground state of
      gs_energy() stores the biorthogonal one.
    - scale is accepted and unused: it is the energy rescaling of the
      Hermitian search, which dcex.dynamical_correlator always forwards.
      nkry_max is the old name of ncv and overrides it, nkry_min has no
      counterpart and is accepted for old callers."""
    if nkry_max is not None: ncv = nkry_max
    dim = search_space_dimension(self)
    from .algebra import arnolditk
    if dim is not None and 0<dim<n+2 and self.itensor_version!=2 and \
            arnolditk.arnoldimode=="DMRG":
        return _whole_space(self,n,dim)
    if recursive: # one state per search, each with nev=1 and ncv >= 3
        nev = n
        if ncv is None: ncv = 10
        if dim is not None and dim>0: # dim-(states found) directions left
            ncv = min(ncv,dim-(n-1))
        need = 3
    else:
        nev = n+nextra
        if ncv is None: ncv = max(40,2*nev+1)
        if dim is not None and dim>0: ncv = min(ncv,dim)
        nev = min(nev,ncv-2) # an explicit or capped ncv shrinks nextra
        need = n+2
    if ncv<need:
        raise ValueError("get_excited_states: the Arnoldi route for a "
            "non-Hermitian H needs a Krylov space of %d states for n=%d, "
            "and this chain allows %d (dimension of the space %s); use "
            "mode=\"ED\" or ask for fewer states"%(need,n,ncv,dim))
    send_session_parameters(self)
    from .multioperatortk.staticoperator import symbolic
    H = symbolic(self.hamiltonian) # its terms, also when set as an MPO
    from .algebra import arpacktk
    (es,wf) = arpacktk.excited_states(self,H,
                nwf=nev, # number of states searched
                which="SR", # smallest real part = "ground state" convention
                recursive=recursive,
                maxiter=maxit, # max number of IRAM restart cycles
                ncv=ncv, # Krylov subspace size
                rayleigh_ritz_step=True,
                constraint=_sector_constraint(self),
                **kwargs)
    if self.itensor_version=="python" and getattr(self,"conserved_sector",None):
        _check_in_sector(self,n,es)
    # kept in the order of rayleigh_ritz, whose tie window is that of the
    # Ritz values of the whole search: a sort of the n returned energies
    # alone (sorteigen) orders a tied level by the noise of MPS
    es,wf,missed = _polish(self,H,es,wf,n)
    if missed: # the final residuals cannot show a missing level
        warnings.warn("get_excited_states: maxm=%d truncated the search of a "
            "non-Hermitian H, so a level between the returned ones can be "
            "missing; raise maxm" % self.maxm,RuntimeWarning,stacklevel=3)
    self.excited_residuals = _measure_nh_residuals(self,H,es,wf)
    return (es,wf)


def _whole_space(self,n,dim):
    """(es,wfs) of excited_states_non_hermitian for a space of dim states, too
    few for a search: H is diagonalized in the span of its product states,
    which is the whole space."""
    send_session_parameters(self)
    from . import mpsinterop
    from .algebra import arpacktk
    from .multioperatortk.charge import chain_sites
    from .multioperatortk.staticoperator import symbolic
    from .pyitensor import sector as sectortk
    from .pyitensor.autompo import AutoMPO
    sites = chain_sites(self)
    sector = sorted((str(k),int(v)) for k,v in
                    (getattr(self,"conserved_sector",None) or {}).items())
    one = AutoMPO.from_terms(sites,[(1.0,[("Id",1)])]) # no state is above another
    plans = sectortk.low_product_states(sites,sector,one,dim,np.inf)[0]
    if len(plans)!=dim:
        raise ValueError("get_excited_states: %d of the %d states of the "
                         "space were found; use mode=\"ED\""%(len(plans),dim))
    span = [mpsinterop.from_arrays(self,[np.eye(sites.dim(i+1),dtype=complex)
                [x].reshape(1,-1,1) for i,x in enumerate(plan)])
            for plan in plans]
    H = symbolic(self.hamiltonian)
    es,wfs = arpacktk.rayleigh_ritz(self,H,span,nkeep=n)
    self.excited_residuals = _measure_nh_residuals(self,H,es,wfs)
    return es,wfs


# The steps (1+dt(H-E))^-1 of _polish, dt in the units of nhlevels._unit
POLISH_DTS = (5.,5.,25.,25.,25.,25.)
POLISH_ROUNDS = 4
POLISH_EARLY = 2  # steps after which a state shows its neighbours
# The residual of the search above which a level may have been skipped. At
# maxm=8 on 8 random spins it was 4e-2 to 6e-2, and 2 of 11 calls skipped one.
# Below it a polished pair counts as a level
NH_SEARCH_TOL = 1e-3
# A pair that keeps a residual between the two after its steps is a level that
# maxm does not hold well
NH_LEVEL_TOL = 1e-2


def _polish(self,H,es,wfs,n):
    """(es,wfs,missed): the n pairs of smallest real part out of the pairs of
    a search whose vectors maxm truncates, brought to the best states of that
    bond dimension, and whether a lower level can still be missing.

    The vectors of a Krylov space need a larger bond dimension than the
    eigenstates that they add up to. Steps of the resolvent at the energy of
    each state repair that, followed by the diagonalization in their span.
    When the search is rough (NH_SEARCH_TOL) its order of the levels is not
    known either, so all its pairs are taken, and not the first n: a level of
    the lowest n was then among the others. Two of them may end on one
    level, which the diagonalization drops. Not on v2, where the
    first n pairs as they are."""
    from .algebra import arnolditk,arpacktk
    from . import nhlevels
    from .mpsalgebra import handle_of,session_of
    es,wfs = list(es),list(wfs)
    old = _measure_nh_residuals(self,H,es[:n],wfs[:n],warn=False)
    rough = len(es)>0 and max(old)>NH_SEARCH_TOL
    if arnolditk.arnoldimode!="DMRG" or len(es)<n or \
            max(old)<=NH_EXCITED_TOL or \
            not hasattr(session_of(self),"implicit_evolve_with"):
        return np.array(es[:n]),wfs[:n],rough
    from .nhdmrg import _residual_scale
    rscale,e_id = _residual_scale(H.to_terms())
    def pairs(es,wfs,old=()):
        rs = list(old)+list(_measure_nh_residuals(self,H,es[len(old):],
                                                  wfs[len(old):],warn=False))
        return [(complex(e),x,r) for e,x,r in zip(es,wfs,rs)]
    def ordered(ps):
        return [ps[k] for k in
                arpacktk._ritz_order("SR",[p[0] for p in ps],H=H)]
    tol = NH_SEARCH_TOL
    def split(ps):
        """The n lowest levels found, and the pairs that can hide another"""
        good = [p for p in ps if p[2]<=tol][:n]
        cut = good[-1][0].real if len(good)==n else np.inf
        return good,[p for p in ps if p[2]>tol and
                p[0].real-p[2]*(rscale+abs(p[0]-e_id))<cut]
    Hop = nhlevels._mpo(self,H)
    betas = [dt/nhlevels._unit(H) for dt in POLISH_DTS]
    now = pairs(es,wfs,old) if rough else pairs(es[:n],wfs[:n],old)
    constraint = _sector_constraint(self)
    before = None
    for _ in range(POLISH_ROUNDS):
        good,left = split(now)
        move = [p for p in good if p[2]>NH_EXCITED_TOL]+left
        if not move: break
        rest = [p for p in now if not any(p is q for q in move)]
        # the other levels stay in the span as they are. Of a pair that is no
        # level yet, the state after the first steps still holds the levels
        # next to its own one, and shows those that no pair stood for
        span = [p[1] for p in rest if p[2]<=tol]
        for e,x,r in move:
            out = nhlevels._implicit_steps(self,Hop,handle_of(x),betas,
                                           len(betas),shift=e)
            if out is None: # the session does not make these steps
                return np.array(es[:n]),wfs[:n],rough
            span.append(out[-1])
            if r>tol: span.append(out[POLISH_EARLY-1])
        e1,new = arpacktk.rayleigh_ritz(self,H,span,constraint=constraint)
        now = ordered(pairs(e1,new)+[p for p in rest if p[2]>tol])
        # where maxm holds no level to NH_SEARCH_TOL, the best ones set it
        tol = max(NH_SEARCH_TOL,10.*min([p[2] for p in now],default=0.))
        good,left = split(now)
        got = len(good),max([p[2] for p in good],default=np.inf)
        if not left and before is not None and before[0]==got[0] and \
                got[1]>0.3*before[1]: break
        before = got
    # a level that maxm holds worse than the others is returned, with the
    # warning of its residual, and not skipped for a higher one
    good = [p for p in now if p[2]<=max(tol,NH_LEVEL_TOL)][:n]
    if len(good)<n: # the pairs of smallest residual fill it up
        rest = sorted([p for p in now if not any(p is q for q in good)],
                      key=lambda p: p[2])
        good = ordered(good+rest[:n-len(good)])
    if len(good)<n: return np.array(es[:n]),wfs[:n],rough
    return np.array([p[0] for p in good]),[p[1] for p in good],rough


def _measure_nh_residuals(self,H,es,wfs,warn=True):
    """||H x - E x||/(c + |E - e_id|) for every returned pair, with the
    scale of nhdmrg()'s certificate; warns for each one above the
    tolerance of excited_states_non_hermitian."""
    from .nhdmrg import _residual_scale,_certificate_scale
    from .algebra import arnolditk
    from .multioperatortk.staticoperator import symbolic
    Hs = symbolic(H)
    rscale,e_id = _residual_scale(Hs.to_terms())
    on_mps = arnolditk.arnoldimode=="DMRG"
    tol = NH_EXCITED_TOL
    if on_mps:
        tol = max(tol,NH_EXCITED_CUTOFF_FACTOR*np.sqrt(self.cutoff))
        from .mpsalgebra import residual_norm_untruncated
    else:
        M = self.toMPO(H,mode="ED")
    out = []
    for e,x in zip(es,wfs):
        e = complex(e)
        if on_mps: r = residual_norm_untruncated(self,H,x,x*e)
        else:
            d = M*x - e*x
            r = np.sqrt(abs(d.dot(d)))
        out.append(r/_certificate_scale(Hs,1.0,rscale,e_id,e))
    out = np.array(out)
    if not warn: return out
    if on_mps:
        cause = ("the bond dimension (maxm=%d) or the cutoff (%g) limits "
                 "it, or the search did not converge (maxit=, ncv=)"
                 %(self.maxm,self.cutoff))
    else: cause = "the search did not converge (maxit=, ncv=)"
    for i,(e,r) in enumerate(zip(es,out)):
        if not r<=tol:
            warnings.warn(
                "get_excited_states: non-Hermitian state %d (E=%.6g%+.6gj) "
                "has a relative residual ||H x - E x|| of %.2g, above %.2g; "
                "it is not an eigenstate to that accuracy: %s"
                %(i,e.real,e.imag,r,tol,cause),
                RuntimeWarning,stacklevel=4)
    return out
