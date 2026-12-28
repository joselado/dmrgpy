import contextlib
import warnings

import numpy as np

# The Kondo spectrum of a warm sample on the TASK route: the sums of
# conductance.py over every occupied eigenstate, weighted by its Boltzmann
# factor, as krylovkondo.py does on ED.
#
# The tangent space of the ground state holds the excitations of the ground
# state and not those of an excited one, so the Ritz states of
# TaskKondoSpectrum cannot be populated. Here each occupied state is solved
# by DMRG (get_excited_states) and gets a tangent space of its own, with
# row 0 the state and p one-hot on it. Every term of dI/dV is linear in the
# density matrix, so the sum over the states with weights exp(-e/kT)/Z is
# the thermal spectrum, whichever basis a degenerate level comes in, as long
# as the level is whole.

# The relative Boltzmann weight down to which a state is occupied. Each one
# costs a DMRG solve and a spectrum, so this is far above the 1e-8 of the
# ED route: what it leaves out is about this much of dI/dV per state.
P_CUT = 1e-3
# The most states that are solved. Above it the call raises.
MAX_STATES = 40
FIRST_STATES = 4


def occupied_states(chain, kT, p_cut=P_CUT, tol=0.):
    """(e, states, reached): the eigenstates of the chain with a Boltzmann
    factor above p_cut, their energies from the lowest one, and the energy
    up to which every state is known. A level closer than tol to the last
    state kept is kept too, so that a multiplet is not cut."""
    from .. import excited
    if not 0. < p_cut < 1.:
        raise ValueError("p_cut must be between 0 and 1, got %r" % (p_cut,))
    top = kT*np.log(1./p_cut)
    dim = excited.space_dimension(chain)
    most = MAX_STATES if not dim else min(MAX_STATES, int(dim))
    n = min(FIRST_STATES, most)
    while True:
        es, ws = chain.get_excited_states(n=n)
        es = np.real(np.asarray(es))
        order = np.argsort(es)
        e = es[order] - es[order[0]]
        complete = bool(dim) and n == int(dim)
        m = int(np.sum(e <= top))
        while m < len(e) and e[m] - e[m-1] <= tol:
            m += 1
        if m < len(e) or complete:
            return e[:m], [ws[i] for i in order[:m]], e[-1]
        if n == most:
            raise ValueError(
                "get_kondo_spectrum(mode=\"DMRG\", submode=\"TASK\"): at this "
                "temperature more than %d states have a Boltzmann factor "
                "above p_cut=%.1g (the lowest %d reach %.3g above the ground "
                "state, and %.3g is needed). Lower T, raise p_cut, or use "
                "mode=\"ED\" with submode=\"KRYLOV\""
                % (n, p_cut, n, e[-1], top))
        n = min(2*n, most)


@contextlib.contextmanager
def states_in_turn(chain):
    """A context that puts the solved state of the chain back at its end:
    wf0, e0, computed_gs, the solver key and the injection mark, plus the
    state of the session, so that gs_energy() is that of the ground state
    again. Inside, chain.set_gs(w) makes w the state that a correlator
    reads, unswept, with its own energy."""
    from .. import groundstate
    gs0 = chain.get_gs()
    chain.gs_energy()
    snapshot = (chain.wf0, chain.e0, chain.computed_gs,
                getattr(chain, "_gs_solver_key", None),
                getattr(chain, "_gs_injected", None),
                getattr(chain, "_gs_supplied", False))
    try:
        yield gs0
    finally:
        (chain.wf0, chain.e0, chain.computed_gs, chain._gs_solver_key,
         chain._gs_injected, chain._gs_supplied) = snapshot
        if chain.itensor_version != "julia_live": # it reads wf0 alone
            chain._session.set_wavefunction(
                groundstate.detached_copy(gs0).cpp_handle)


def thermal_task_dIdV(chain, eV, site, Jrho_s, T, U=0., T0=1., omega0=20e-3,
                      Gamma0=5e-6, order=3, kB=8.617333262e-5, nkry=100,
                      p_cut=None, stacklevel=4):
    """dI/dV of conductance.py at the bias energies eV with the sample in
    its thermal state at T, summed over the occupied eigenstates
    (occupied_states), each with the tangent-space spectrum of its own
    state. The checks of the spectra (the space, the poles the Krylov space
    has not converged) warn once, for the state where they weigh most."""
    from .stepfunctions import cached_fbuilder
    p_cut = P_CUT if p_cut is None else p_cut
    kT = kB*T
    Fb = (cached_fbuilder(T, omega0=omega0, Gamma0=Gamma0, kB=kB)
          if order == 3 else None)
    with states_in_turn(chain):
        e, states, _ = occupied_states(chain, kT, p_cut, tol=1e-3*kT)
        p = np.exp(-e/kT)
        out = _sum_of_states(chain, p/np.sum(p), states, eV, site, Jrho_s, T,
                             dict(U=U, T0=T0, omega0=omega0, Gamma0=Gamma0,
                                  order=order, Fb=Fb), kB, nkry, stacklevel+1)
    return out, len(states)


def _sum_of_states(chain, p, states, eV, site, Jrho_s, T, kw, kB, nkry,
                   stacklevel, **spectrum):
    """The sum over the states, with the weights p, of dI/dV from the
    tangent-space spectrum of each one, set in turn as the state of the
    chain. The checks warn once, for the state where they weigh most."""
    from . import conductance
    from .taskkondo import TaskKondoSpectrum, UNCONVERGED_STEP
    from ..taskdmrg import in_doubt
    emax = float(np.max(np.abs(eV))) if len(eV) else None
    total, worst, doubt = np.zeros(len(eV)), (0., None), (0., None)
    for w, x in zip(p, states):
        chain.set_gs(x)
        ks = TaskKondoSpectrum(chain, site, nkry=nkry, kB=kB, T=T,
                               order=kw["order"], emax=emax, excited=True,
                               **spectrum)
        total = total + w*conductance.folded_dIdV(ks, eV, Jrho_s, **kw)
        if emax is not None:
            ks.warn_unresolved(eV, stacklevel=stacklevel+1) # at T=0 only
            step = w*ks.convergence(emax)["step"]
            if step > worst[0]:
                worst = (step, ks)
        c = ks.space_check
        if c is not None and in_doubt(c) and w > doubt[0]:
            doubt = (w, ks)
    if doubt[1] is not None:
        doubt[1].warn_space(stacklevel=stacklevel+1)
    if worst[0] > UNCONVERGED_STEP:
        worst[1].warn_unconverged(emax, stacklevel=stacklevel+1)
    return total


def sector_task_dIdV(chain, eV, site, Jrho_s, T, U=0., T0=1., omega0=20e-3,
                     Gamma0=5e-6, order=3, kB=8.617333262e-5, nkry=100,
                     p_cut=None, n_gs=1, stacklevel=4):
    """thermal_task_dIdV, also at T=0, of a chain in a sector that the spin of
    the site leaves: the initial states are those of the sector, its n_gs lowest ones at T=0 and
    the occupied ones at T>0, each solved in the sector and set on a copy of
    the chain without it, whose tangent space holds the final and the
    intermediate states of every sector"""
    from .stepfunctions import cached_fbuilder
    from ..sectorpair import without_sector
    spectrum = {}
    if T > 0.:
        kT = kB*T
        e, states, _ = occupied_states(chain, kT, P_CUT if p_cut is None else p_cut,
                                       tol=1e-3*kT)
        p = np.exp(-e/kT)
    else:
        spectrum.update(broadening=Gamma0, n_gs=n_gs)
        if n_gs == 1: states = [chain.get_gs()]
        else:
            e, states = chain.get_excited_states(n=n_gs, purify=True)
            spectrum["member_split"] = float(np.ptp(np.real(np.asarray(e))))
            if spectrum["member_split"] > Gamma0:
                warnings.warn("get_kondo_spectrum(n_gs=%d): the averaged states of "
                              "the sector are %.3g apart, more than Gamma0, and "
                              "each one has the same weight"
                              % (n_gs, spectrum["member_split"]), RuntimeWarning,
                              stacklevel=stacklevel)
        p = np.ones(len(states))
    wide = without_sector(chain, "DMRG", wf0=states[0])
    states = [wide.import_mps(x) for x in states]
    Fb = (cached_fbuilder(T, omega0=omega0, Gamma0=Gamma0, kB=kB)
          if order == 3 and T > 0. else None)
    out = _sum_of_states(wide, p/np.sum(p), states, eV, site, Jrho_s, T,
                         dict(U=U, T0=T0, omega0=omega0, Gamma0=Gamma0,
                              order=order, Fb=Fb), kB, nkry, stacklevel+1,
                         **spectrum)
    return out, len(states)
