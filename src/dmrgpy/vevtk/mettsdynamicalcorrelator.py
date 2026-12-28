"""METTS-based finite-temperature dynamical correlator -- a
Many_Body_Chain-facing wrapper around Chain.metts_dynamical_correlator()
(pyitensor.chain.Chain for itensor_version="python", mpscpp3's
Chain::metts_dynamical_correlator in-process pybind11 method for
itensor_version=3, mpsjulialive.metts.metts_dynamical_correlator ->
metts.jl's metts_dynamical_correlator for itensor_version="julia_live").

Reference: Z. Wang, P. McClarty, D. Dankova, A. Honecker, A. Wietek,
"Spectroscopy and complex-time correlations using minimally entangled
typical thermal states", arXiv:2405.18484 -- Sec. II ("Dynamical METTS
algorithm"), Algorithm 1. Extends the static thermal_vev/metts_vev
machinery (arXiv:1002.1305, see mettsvev.py) from thermal expectation
values <A>_beta to the real-time two-time correlator
C_AB(t) = <A(t)B>_beta = <e^{iHt} A e^{-iHt} B>_beta: for every METTS
sample |psi_i> sampled by the same Markov chain metts_vev already uses,
define |v_i(0)>=B|psi_i>, |w_i(0)>=|psi_i>, evolve both in real time
under H, and average C^i(t)=<w_i(t)|A|v_i(t)> over samples -- no
importance reweighting needed, for exactly the same reason the static
algorithm's plain sample average already converges to the thermal
average (see metts.py's module docstring).

Only itensor_version in ("python", 3, "julia_live") are wired up, same
restriction as metts_vev (itensor_version=2/mpscpp2 has no TDVP module at
all, so no route to real- or imaginary-time evolution).
"""

import random

import numpy as np

from .. import operatornames


def metts_dynamical_correlator(MB, name, T, nt=200, dt=0.1, nsamples=100,
                                nwarmup=20, dbeta_half_step=None,
                                basis_ops=None, seed=None, niter=30,
                                tdvp_cutoff=None, tdvp_maxdim=None,
                                tdvp_niter=50, njobs=1, itime=None,
                                itime_options=None, i=None, j=None):
    """Real-time dynamical correlator C_AB(t) = <A(t)B>_T at temperature T
    via dynamical METTS sampling (arXiv:2405.18484, Sec. II).

    MB: a Many_Body_Chain with itensor_version in ("python", 3,
        "julia_live") and a Hamiltonian already set via
        MB.set_hamiltonian(...).
    name: the (A,B) operator pair, in the same format
        operatornames.str2MO() accepts elsewhere in this codebase -- a
        string like "ZZ" with the site indices i= and j= (default 0), or an
        explicit (MultiOperator,MultiOperator) tuple/list. A and B are
        used exactly as resolved (no dagger applied to either), matching
        edtk/dynamics.py's dynamical_correlator_ED/dynamical_correlator_kpm
        convention -- this method is meant to be validated directly
        against MB.get_dynamical_correlator(mode="ED", submode="ED",
        T=..., name=name) (see edtk/dynamics.py's
        dynamical_correlator_finite_T), which shares that exact same
        convention.
    T: temperature (>0).
    nt, dt: number of real-time measurements and the (uniform) time step
        between them, i.e. C(t) is sampled at t=0,dt,...,(nt-1)*dt --
        same convention as Many_Body_Chain.evolution_DC's own (nt,dt).
    nsamples, nwarmup, dbeta_half_step, basis_ops, seed, niter, itime,
        itime_options: as in MB.metts_vev() -- control the shared METTS
        Markov chain (imaginary-time sampling) each retained sample is
        measured from. In a conserved sector the average is the canonical
        one (mettssector.py), and A and B may leave the sector.
    tdvp_cutoff, tdvp_maxdim: truncation controls for the *real-time*
        evolution of |v_i(t)>/|w_i(t)> specifically, separate from this
        chain's own cutoff/maxm (used for the imaginary-time METTS
        sampling step) -- default None, meaning "same as this chain's own
        cutoff/maxm" (see pyitensor.metts.metts_dynamical_correlator's own
        docstring on why real-time evolution generally wants a looser
        cutoff/larger bond dimension).
    tdvp_niter: Krylov-iteration bound for the *real-time* TDVP evolution
        of |v_i(t)>/|w_i(t)> specifically (separate from `niter`, which
        only controls the imaginary-time sampling step) -- see
        pyitensor.metts.metts_dynamical_correlator's own docstring on why
        real- and imaginary-time evolution get independent controls here.
        Accepted but silently ignored for itensor_version="julia_live",
        same reason MB.metts_vev()'s own `niter` is: ITensorMPS.jl's
        tdvp() manages its own internal Krylov dimension with no exposed
        per-step iteration-count knob.
    njobs: run njobs independent METTS Markov chains in parallel worker
        processes and pool their statistics, as in MB.metts_vev(njobs=...).

    Returns (ts, means, stderrs): ts is the array of nt measurement
    times, means[k] the sample-averaged C_AB(ts[k]) (complex), stderrs[k]
    its naive iid standard error over nsamples retained METTS samples --
    see MB.metts_vev()'s own docstring for the same Markov-correlation
    caveat on what that stderr does and doesn't capture.
    """
    from . import mettssector
    # whether the samples take the random bases of mettssector.py
    sector = bool(getattr(MB, "conserved_sector", None)) or \
        mettssector.own_collapse(MB, basis_ops)
    if sector:
        mettssector.check(MB, basis_ops, "metts_dynamical_correlator")
        from ..sectorpair import hermitian_beyond
        if not hermitian_beyond(MB):
            raise ValueError("metts_dynamical_correlator: the Hamiltonian is "
                             "not Hermitian outside of the conserved sector, "
                             "where B|phi> can evolve; use evolution_DC(T=)")
    if basis_ops is None: basis_ops = ("Sz", "Sx")
    if MB.itensor_version not in ("python", 3, "julia_live"):
        raise NotImplementedError(
            "metts_dynamical_correlator is only implemented for "
            "itensor_version='python', 3 or 'julia_live' so far (got "
            "itensor_version=%r)" % (MB.itensor_version,))
    from .mettsvev import long_enough
    MB = long_enough(MB, "metts_dynamical_correlator")
    if T <= 0:
        raise ValueError("metts_dynamical_correlator: T must be > 0, got %r" % (T,))
    if not basis_ops:
        raise ValueError("metts_dynamical_correlator: basis_ops must be non-empty")
    if nsamples < 1:
        raise ValueError("metts_dynamical_correlator: nsamples must be >= 1, got %r" % (nsamples,))
    if nt < 1:
        raise ValueError("metts_dynamical_correlator: nt must be >= 1, got %r" % (nt,))
    if njobs < 1:
        raise ValueError("metts_dynamical_correlator: njobs must be >= 1, got %r" % (njobs,))
    if njobs > 1 and MB.itensor_version == "julia_live":
        # as in metts_vev
        raise NotImplementedError(
            "metts_dynamical_correlator: njobs>1 (parallel independent Markov "
            "chains) runs on itensor_version='python' and 3, not on "
            "'julia_live'")
    # the collapse basis guard of metts_vev, since the same Markov chain
    # freezes the same way here; before str2MO, which builds operators
    from .mettsvev import _check_basis
    if not sector:
        _check_basis(MB, basis_ops, caller="metts_dynamical_correlator")

    if not isinstance(name, str) and not (i is None and j is None):
        raise TypeError("metts_dynamical_correlator: i= and j= are the sites "
                        "of a name given as a string; an operator pair "
                        "carries its own sites")
    resolved = operatornames.str2MO(MB, name, i=i or 0, j=j or 0,
            require_symbolic_for="the METTS dynamical correlator")
    A, B = resolved[0], resolved[1]

    # Both backends' metts_dynamical_correlator want a concrete integer
    # seed, same as metts_vev -- draw one here when the caller didn't pin
    # one, rather than silently becoming deterministic.
    seed_arg = seed if seed is not None else random.getrandbits(63)

    from ..imaginarytime import (metts_plan, metts_step,
                                 session_plan_kwargs)
    dbeta_half_step = metts_step(MB, dbeta_half_step)
    plan = metts_plan(MB, T, itime, itime_options, dbeta_half_step)
    if sector: # A and B can leave it, the samples do not
        means, stderrs = mettssector.sample(
            MB, "dynamical", (A.to_terms(), B.to_terms(), nt, dt, tdvp_cutoff,
                              tdvp_maxdim, tdvp_niter), T, nsamples, nwarmup,
            dbeta_half_step, niter, plan, seed_arg, njobs)
        return dt*np.arange(nt), means, stderrs
    if MB.itensor_version == "julia_live":
        # This backend has no MB._session at all (its state lives in the
        # live Julia session instead, via MB.hamiltonian/MB.jlsites) --
        # mirrors mettsvev.py's own julia_live branch.
        from ..mpsjulialive.metts import metts_dynamical_correlator as metts_dc_jl
        means, stderrs = metts_dc_jl(MB, A, B, T, nt, dt, nsamples, nwarmup,
                dbeta_half_step, basis_ops, seed_arg, niter,
                tdvp_cutoff, tdvp_maxdim, tdvp_niter, plan=plan)
        ts = np.array([dt * k for k in range(nt)])
        return ts, np.array(means), np.array(stderrs)

    from . import mettsjobs
    from .mettsvev import expansion_order
    kwargs = dict(gse_order=expansion_order(MB), tdvp_niter=tdvp_niter,
                  **session_plan_kwargs(MB, plan))
    if tdvp_cutoff is not None: kwargs["tdvp_cutoff"] = float(tdvp_cutoff)
    if tdvp_maxdim is not None: kwargs["tdvp_maxdim"] = int(tdvp_maxdim)
    args = (A.to_terms(), B.to_terms(), T, nt, dt, None, nwarmup,
            dbeta_half_step, list(basis_ops), None, niter)
    if MB.itensor_version == "python":
        kwargs["njobs"], njobs = njobs, 1   # its session has the processes
    means, stderrs = mettsjobs.run(MB, "metts_dynamical_correlator", nsamples,
                                   seed_arg, args, kwargs, njobs)
    ts = np.array([dt * k for k in range(nt)])
    return ts, np.array(means), np.array(stderrs)
