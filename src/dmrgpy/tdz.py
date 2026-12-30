"""
Complex-time-evolution dynamical correlator (submode "TDZ"), following
Cao, Lu, Stoudenmire & Parcollet, "Dynamical correlation functions from
complex time evolution", arXiv:2311.10909.

Idea: instead of evolving |psi(t)> along the real-time axis (submode
"TD", timedependent.py), evolve along a complex-time contour
z(t,alpha0) = Integral_0^t exp(-i*alpha0*f(t')) dt', f(t)=exp(-t*omega0)
(the paper's "decreasing-angle" contour, its Appendix A). Since
Im(z(t,alpha0))<0, this evolution damps high-energy content as it goes,
so the MPS bond dimension needed for a given accuracy grows far more
slowly than under real-time evolution (the paper reports chi~20-30 vs
chi~500-700 for comparable accuracy on the Anderson impurity model). The
true real-time (alpha0=0) correlator is then recovered order by order via
a perturbative Taylor expansion in alpha0 around this simulated contour
(Eq. 6), see _reconstruct_real_axis below.

Each order n of that expansion needs two ingredients (Eq. 7 and
Appendix B):
  - phi^(n)(t,alpha0) = <GS|O1 H^n|psi(t,alpha0)> -- since H is
    Hermitian this is just <H^n(O1^dagger GS)|psi(t,alpha0)>, so
    {H^n(O1^dagger GS)}_{n=0..n_max} can be precomputed ONCE (repeated
    MPO application to a fixed vector, independent of t) and reused as a
    fixed bra at every time step -- the per-step cost is then just
    n_max+1 overlaps against the evolving state, not n_max+1 fresh MPO
    applications per step.
  - J^(n)(t,alpha0) = -i*d^n/dalpha0^n[z(t,alpha0)] -- a pure scalar
    contour integral, no tensor-network work at all.

This module implements the algorithm as plain Python using only the
already-exposed toMPO()/StaticOperator/.dot() primitives (the same
pattern cvm.py's cvm_correction_vector uses for its own hand-rolled
Python-level CG algorithm), plus one new backend primitive per
itensor_version: a single complex-time-step propagator
(self._session.tdvp_step(H_handle, wf_handle, dz), see
pyitensor/chain.py and, once added, mpscpp3/mpscpp2's own pybind11
bindings) -- distinct from quench_tdvp/evolve_and_measure_tdvp
(timedependent.py), which assume one constant *real* dt for their whole
internal loop and thus can't be reused here, since the per-step contour
increment dz_k varies with t_k (f(t) is not constant).
"""
import math
import warnings

import numpy as np
from .multioperatortk.staticoperator import symbolic

from . import operatornames
from . import mps
from . import multioperator
from .timedependent import _fourier_transform_correlator
from .timedependent import lehmann_density_from_one_sided
from .timedependent import time_step, step_integrator
from .timedependent import short_series_error, warn_short_series
from .timedependent import without_cbe_in_a_sector

_MAX_SUPPORTED_ORDER = 4  # explicit Appendix-B g^(n) formulas only go this far

# The contour angle when the caller gives none, before the cap of
# _default_alpha0.
DEFAULT_ALPHA0 = 0.1
# The expansion back to real time counts as converged when its last order
# moves the curve by at most this part of its peak. At n_max=4 the error of a
# line is about half of what the last order moves it by. The default angle
# itself moves a line at the reach by 4e-3 at n_max=4 and 2.1e-2 at n_max=1.
LAST_ORDER_TOL = 3e-2
# How far the energy of the state may rise along the contour, in units of the
# reach of the lines, before the step is called unstable. The exact evolution
# only lowers it.
ENERGY_RISE_TOL = 2e-2


def _default_alpha0(reach, omega0, n_max):
    """The contour angle at which the expansion of order n_max brings the
    lines of the pair back, at most DEFAULT_ALPHA0. reach is the energy
    scale of the lines (timedependent.excitation_reach).

    The contour damps a line at energy D by e^{-x}, with
    x = alpha0 D (1-e^{-omega0 t})/omega0, and the series of order n_max
    returns it multiplied by e^{-x} sum_{n<=n_max} x^n/n!. The parameter
    of the expansion is therefore alpha0 D/omega0, omega0 = 2 pi/T, and
    not alpha0: at a fixed angle a longer time, so a smaller delta, loses
    the lines at high energy. The cap is
    alpha0*reach/omega0 = (n_max!/4!)^(1/n_max), which is 1 at n_max=4 and
    keeps the size x^n/n! of the last order at a lower one."""
    if not reach > 0.0:
        return DEFAULT_ALPHA0
    n = max(1, int(n_max))
    x = (math.factorial(n)/24.0)**(1.0/n)
    return min(DEFAULT_ALPHA0, x*omega0/reach)


# Whether to take each step's n_max+1 phi^(n) overlaps as one batched sweep
# (pyitensor's BatchedBras) rather than as n_max+1 separate ones, when the
# backend offers it. On by default; the switch exists so
# benchmarks/gpu/tdz_bench.py can attribute a device speedup to this change
# specifically. Both paths compute the same overlaps.
_BATCHED_BRAS = [True]


def set_batched_bras(enabled=True):
    """Enable/disable the batched phi^(n) overlap path (performance only --
    see _complex_time_correlator)."""
    _BATCHED_BRAS[0] = bool(enabled)
    return _BATCHED_BRAS[0]


def _cumtrapz0(y, dt):
    """Cumulative trapezoidal integral of y (uniform grid, spacing dt),
    with out[0]=0 and len(out)==len(y)."""
    out = np.zeros(len(y), dtype=complex)
    out[1:] = np.cumsum(0.5*(y[:-1]+y[1:])*dt)
    return out


def _reconstruct_real_axis(alpha0, n_max, Jn, phi):
    """
    Combine phi^(n)(t,alpha0) (n=0..n_max, overlaps of H^n(B|GS>) against
    the complex-time-evolved state) and J^(n)(t,alpha0) (n=1..n_max, pure
    contour-integral scalars) into the real-time (alpha0->0) correlator,
    via the explicit order-by-order reconstruction of arXiv:2311.10909's
    Eq. 6, with the g^(n) terms given explicitly in its Appendix B
    (reproduced here verbatim for n=1..4, a hardcoded cap rather than a
    fully general Faa-di-Bruno recursion for arbitrary n). How large
    alpha0 may be at a given order depends on the total time and on the
    energies of the lines, see _default_alpha0.

    phi[0](t,alpha0) is the raw complex-time correlator itself (n=0, no
    Hamiltonian insertion): G>(t,alpha0) = -i*phi[0](t,alpha0) is the
    base point of the Taylor series in Eq. 6, i.e.
    G>(t,0) ~= -i*(phi[0](t,alpha0) + sum_n g^(n)(t,alpha0)) -- the
    literal g^(n) formulas hardcoded below (Appendix B) are consistent
    with the paper's own Eq. 3/4/7/B1 definitions only once this overall
    "-i" on the *whole* bracket is included (confirmed independently by
    an exact single-eigenstate toy-model derivation: expanding
    G>(alpha0)=-i*exp(-i*z(alpha0)*E1) directly in alpha0 and comparing
    to the phi^(n)/J^(n) machinery pins down this placement uniquely).
    This function instead returns the *bare* correlator
    C(t,0) := i*G>(t,0) = phi[0] + sum_n g^(n), matching this codebase's
    own evolution_dmrg_DC/quench_tdvp convention (no -i prefactor)
    rather than the paper's own G> convention directly, so the result
    can feed the same downstream Fourier tail unchanged (see
    dynamical_correlator_tdz) -- note this is *not* i*phi[0]+i*sum_n
    g^(n): the two i's from C:=i*G> and G>=-i*(...) cancel exactly.
    """
    if n_max > _MAX_SUPPORTED_ORDER:
        raise NotImplementedError(
                "TDZ only implements the explicit n<=%d Taylor "
                "reconstruction terms given in arXiv:2311.10909's "
                "Appendix B; use a smaller alpha0 instead"
                % _MAX_SUPPORTED_ORDER)
    gsum = 0.0
    if n_max >= 1:
        gsum = gsum - alpha0*Jn[1]*phi[1]
    if n_max >= 2:
        gsum = gsum + (alpha0**2/2.)*(Jn[2]*phi[1] + Jn[1]**2*phi[2])
    if n_max >= 3:
        gsum = gsum + (-alpha0**3/6.)*(Jn[3]*phi[1] + 3*Jn[1]*Jn[2]*phi[2]
                + Jn[1]**3*phi[3])
    if n_max >= 4:
        gsum = gsum + (alpha0**4/24.)*(Jn[4]*phi[1]
                + (4*Jn[1]*Jn[3] + 3*Jn[2]**2)*phi[2]
                + 6*Jn[1]**2*Jn[2]*phi[3] + Jn[1]**4*phi[4])
    return phi[0] + gsum


# The methods that take the two-site TDVP step here
_TWO_SITE = ("TDVP", "AUTO", "TEBD")


def _advance_complex_time_step(self, Hop, wf, dz, do_gse=False, reuse=None):
    """
    One complex-time evolution step of size dz (a possibly-complex
    scalar), advancing wf under exp(-i*dz*Hop). Uses two-site TDVP
    (whose forward/backward coefficients are already generic to complex
    time steps -- see pyitensor/tdvp.py's module docstring and
    mpscpp3/TDVP/README.md, which documents its own "t" argument as
    "real, imaginary, or complex") when available, matching exactly the
    same TDVP-vs-Taylor-MPO choice self.tevol_method/timedependent.py
    already makes for real-time evolution. Falls back to the MPO-Taylor
    evolve_taylor_step() (also generic to complex z -- see
    mpscpp2/mpscpp3's own evoloperator()/pyitensor's _evoloperator())
    otherwise -- mpscpp2's only route to TDZ, since it has no TDVP at
    all.

    self.tevol_method="TDVP_GSE" instead runs one-site TDVP; when
    do_gse=True (the caller gates this to the first self.tdvp_gse_sweeps
    steps, mirroring quench_tdvp_gse()/evolve_and_measure_tdvp_gse()) a
    global_subspace_expand() call precedes the one-site step, since dz's
    per-step contour increment varies with t here (unlike quench_tdvp_gse's
    fixed real dt), which is exactly why this stays a Python-level driver
    loop instead of a C++ one like those two. Same itensor_version support
    as plain "TDVP" (3 or "python" only) -- see evolution_dmrg_DC's
    docstring for why a v2 port isn't available here.

    self.tevol_method="TDVP_CBE" ("python" and 3 only, other backends raise
    in check_tevol_method) runs one-site TDVP with controlled bond
    expansion at every step (pyitensor/cbe.py, mpscpp3/cbe.h), through
    Chain.tdvp_cbe_step.

    self.tevol_method="AUTO" and "TEBD" behave exactly like "TDVP" here:
    no session has a TEBD step of complex time. "TEBD" took the MPO-Taylor
    step until 2026-12-24, which is unstable at a step made for TDVP;
    dynamical_correlator_tdz warns about the switch.

    julia_live honors self.tevol_method too, through its own branch below
    ("TDVP"/"TDVP_GSE"/"AUTO" implemented, the last as an alias for
    "TDVP" for the same reason as above; "TEBD"/"MPO" rejected -- see
    mpsjulialive/timedependent.py's advance_complex_time_step and
    _check_tevol_method). It is routed through the same do_gse gating as
    the session backends, so this function's choice of integrator no
    longer depends on which backend it is running on.

    reuse, on "python" only, is one dict per trajectory with the keywords
    "hermitian" and "env_cache" of its tdvp_step: Hermiticity decided once,
    and the environments one step hands the next.
    """
    from .timedependent import check_tevol_method
    check_tevol_method(self) # reject a typo instead of running MPO-Taylor
    if self.itensor_version=="julia_live":
        from .mpsjulialive.timedependent import advance_complex_time_step
        return advance_complex_time_step(self,Hop,wf,dz,do_gse=do_gse)
    if self.itensor_version in (3, "python") and self.tevol_method in _TWO_SITE:
        handle = self._session.tdvp_step(Hop.cpp_handle, wf.cpp_handle, dz,
                                         **(reuse or {}))
    elif self.itensor_version in (3, "python") and self.tevol_method == "TDVP_CBE":
        # one-site TDVP with controlled bond expansion at every step, the
        # expansion being local and cheap, so there is no do_gse gate
        handle = self._session.tdvp_cbe_step(Hop.cpp_handle, wf.cpp_handle, dz)
    elif self.itensor_version in (3, "python") and self.tevol_method == "TDVP_GSE":
        wf_handle = wf.cpp_handle
        if do_gse:
            wf_handle = self._session.global_subspace_expand(Hop.cpp_handle,
                    wf_handle, self.tdvp_gse_krylov_order, self.tdvp_gse_cutoff, 0)
        handle = self._session.tdvp_step(Hop.cpp_handle, wf_handle, dz, 1,
                                         **(reuse or {}))
    else:
        handle = self._session.evolve_taylor_step(Hop.cpp_handle, wf.cpp_handle, dz)
    from . import mps as mpsmod
    return mpsmod.MPS(self, cpp_handle=handle).copy()


def _start_expansion_steps(self, wf):
    """How many of the first steps of the complex-time evolution of wf are
    preceded by a global subspace expansion: START_GSE_STEPS when a term of
    the chain's H skips a site and a bond of wf is below full, on the
    two-site and CBE steps of every MPS backend but v2
    (timedependent._skips_a_site, _below_full_bonds), else 0. A two-site
    step sees a term only through its two sites, so from A|GS> = C_0|GS>
    of a Hubbard chain, an eigenstate of n_0 whose every move skips a
    site, no step opened the first bond, and the spectral function of
    the end orbital was 0.78 of its peak off on 6 sites (2026-12-18b
    audit). Its own count, not do_gse, which follows tdvp_gse_sweeps;
    TDVP_GSE expands by its own rule first, and MPO-Taylor is left as it is."""
    if self.itensor_version not in (3, "python", "julia_live"):
        return 0
    if self.tevol_method not in _TWO_SITE+("TDVP_CBE",):
        return 0
    from .timedependent import (_skips_a_site, _below_full_bonds,
                                START_GSE_STEPS)
    if not _skips_a_site(self.hamiltonian):
        return 0
    if self.itensor_version == "julia_live":
        from .mpsjulialive.timedependent import start_below_full
        below = start_below_full(self, wf)
    else:
        below = _below_full_bonds(self, wf.cpp_handle)
    return START_GSE_STEPS if below else 0


def _complex_time_correlator(self, A, B, alpha0, n_max, dt, nt, omega0):
    """
    Single-direction complex-time-evolution correlator
    C(t,0) ~ <B GS|exp(-iHt)A GS> (bare convention, matching
    evolution_dmrg_DC/quench_tdvp -- see this module's docstring),
    reconstructed from an alpha0!=0 complex-time simulation. A,B are
    MultiOperators; the caller is responsible for any dagger convention
    (dynamical_correlator_tdz passes A=O1.get_dagger(),B=O2, exactly
    mirroring evolution_dmrg_DC's own A/B convention).

    Returns (ts,cs,last,rise) with ts=dt*arange(nt) and cs as evolution_DC
    has it before its conjugation, so the two submodes can share the same
    downstream windowing/Fourier tail. last is the part of cs that order
    n_max alone adds (zero at n_max=0), and rise the energy <H> of the
    evolved state at the last time minus the one at the first, both for the
    checks of dynamical_correlator_tdz. The contour damps every state by its
    energy, so rise is never positive in an exact evolution, from an excited
    state either, and a positive one says that the step amplifies the top of
    the band.
    """
    self.get_gs()  # ensures self.wf0 (ground state) and self.e0 are set
    Hop = self.toMPO(symbolic(self.hamiltonian) - self.e0)  # build once, reused every step
    wf_g = self.wf0

    wf_fwd = self.toMPO(A)*wf_g  # |psi(0,alpha0)> = A|GS>, forward-evolved
    bras = [self.toMPO(B)*wf_g]  # bras[0] = B|GS> (n=0, no H inserted)
    for _n in range(n_max):
        bras.append(Hop*bras[-1])  # bras[n] = H^n(B|GS>), built once, not per step

    if any(abs(w.dot(w)) == 0.0 for w in (wf_fwd,bras[0])):
        # A|GS> or B|GS> is exactly zero, and so is the correlator; a step
        # on a zero state raises, or aborts the process on v3
        zero = np.zeros(nt,dtype=complex)
        return dt*np.arange(nt),zero,zero.copy(),0.0

    def energy(w):
        n2 = complex(w.dot(w)).real
        return complex(w.dot(Hop*w)).real/n2 if n2 > 0.0 else np.nan
    e_start = energy(wf_fwd)

    ts = dt*np.arange(nt+1)
    f_t = np.exp(-ts*omega0)  # decreasing-angle contour f_D(t), Appendix A
    dz_dt = np.exp(-1j*alpha0*f_t)  # dz(t,alpha0)/dt
    z = _cumtrapz0(dz_dt, dt)
    dz = np.diff(z)  # per-step complex contour increment, nt steps

    Jn = {}
    for n in range(1, n_max+1):
        integrand = -1j*((-1j*f_t)**n)*dz_dt
        Jn[n] = _cumtrapz0(integrand, dt)

    # The bras are fixed for the whole run, so they can be prepared once
    # into a single batched bra family and every step's n_max+1 overlaps
    # taken in one sweep instead of n_max+1 -- see
    # pyitensor/mpsalgebra.py's BatchedBras for why that matters on a GPU
    # (same arithmetic, a fifth of the array dispatches, and dispatch is
    # what the cost is made of at these bond dimensions). Backends that
    # don't expose batched_bras -- the compiled C++ sessions and
    # julia_live -- keep the plain loop over dot(); it is the same
    # numbers either way, so this is purely a question of how the
    # overlaps are scheduled.
    bundle = None
    session = getattr(self, "_session", None)   # julia_live has none
    if _BATCHED_BRAS[0] and hasattr(session, "batched_bras"):
        bundle = session.batched_bras([b.cpp_handle for b in bras])

    phi = {n: np.zeros(nt+1, dtype=complex) for n in range(n_max+1)}
    nexpand = _start_expansion_steps(self, wf_fwd)  # once, on the start
    start = None # the later expansions, on the two session backends
    from .timedependent import StartExpansion, _takes_start_expansion
    gse = self.tevol_method == "TDVP_GSE" # its own expansions come first
    if self.itensor_version in (3, "python") and (nexpand or (
            gse and _takes_start_expansion(self, self.hamiltonian))):
        start = StartExpansion(self, symbolic(self.hamiltonian), dt, "TDZ",
                               hint="; use tevol_method='TDVP_GSE'")
    reuse, keep = None, None
    if self.itensor_version == "python":
        from .pyitensor.mpsalgebra import mpo_is_hermitian
        reuse = {"hermitian": mpo_is_hermitian(Hop.cpp_handle),
                 "env_cache": {"bras": [bras[0].cpp_handle]}}
        if not reuse["hermitian"]: # Hermitian in the sector only
            from .timedependent import _sector_keeper
            keep = _sector_keeper(self, symbolic(self.hamiltonian),
                                  wf_fwd.cpp_handle)
    for k in range(nt+1):
        if bundle is not None:
            row = bundle.overlaps(wf_fwd.cpp_handle)
            for n in range(n_max+1):
                phi[n][k] = row[n]
        else:
            for n in range(n_max+1):
                phi[n][k] = bras[n].dot(wf_fwd)
        if k < nt:
            if start is not None:
                if start.due(k, wf_fwd.cpp_handle) and not (
                        gse and k < self.tdvp_gse_sweeps):
                    wf_fwd = mps.MPS(self, cpp_handle=start.expand(
                        Hop.cpp_handle, wf_fwd.cpp_handle)).copy()
            elif k < nexpand:
                from .mpsjulialive.timedependent import expand_start
                wf_fwd = expand_start(self, Hop, wf_fwd, "TDZ")
            wf_fwd = _advance_complex_time_step(self, Hop, wf_fwd, dz[k],
                    do_gse=(k < self.tdvp_gse_sweeps), reuse=reuse)
            if keep is not None: keep(wf_fwd.cpp_handle)

    cs = _reconstruct_real_axis(alpha0, n_max, Jn, phi)
    last = np.zeros_like(cs)
    if n_max >= 1:
        last = cs - _reconstruct_real_axis(alpha0, n_max-1, Jn, phi)
    e_end = energy(wf_fwd)
    rise = e_end-e_start if np.isfinite(e_end) else np.inf
    return ts[:nt], cs[:nt], last[:nt], rise


@without_cbe_in_a_sector
def dynamical_correlator_tdz(self, name="XX", es=None, alpha0=None, n_max=4,
        dt=None, tmax=None, nt=None, delta=5e-2, damping_periods=6,
        window=[-1, 10], factor=1, damping="exp", predict=False,
        lp_order=20, lp_extend_factor=10, lp_fit_start_fraction=0.5,
        lp_max_pole_radius=1.0, i=0, j=0):
    """
    Dynamical correlator via complex-time evolution + perturbative
    real-axis reconstruction (submode "TDZ"; Cao, Lu, Stoudenmire &
    Parcollet, "Dynamical correlation functions from complex time
    evolution", arXiv:2311.10909). See this module's own docstring for
    the algorithm.

    alpha0: complex-time contour angle parameter. Larger alpha0 reduces
        the bond dimension needed to reach a given accuracy further, but
        the expansion back to the real axis holds only while
        alpha0*D*T/(2 pi) is about 1 or less, D the energy of the lines
        and T the total time. The default None is the smaller of 0.1 and
        that limit (_default_alpha0), so it shrinks with delta. A call
        whose last order still moves the curve by more than
        LAST_ORDER_TOL of its peak is warned.
    n_max: order of the Taylor-in-alpha0 reconstruction, <=4 (see
        _reconstruct_real_axis's docstring for why 4 is the current cap).
    dt,tmax/nt: as in submode "TD" (timedependent.py), with its default
        step and its warning (timedependent.time_step) -- dt is the
        real-time step of the underlying TDVP propagator (the complex
        contour is layered on top of it, not a replacement for it); nt
        defaults from damping_periods/delta/dt exactly as "TD" does, if
        tmax is not given either, and a time too short for delta is warned
        as there.
    es,delta,damping_periods,window,factor,damping,predict,lp_*: passed
        straight through to the same windowing/Fourier tail "TD" uses
        (timedependent._fourier_transform_correlator) -- delta here is
        the *final* broadening applied to the reconstructed real-time
        correlator before the Fourier sum, a separate knob from alpha0 (which
        only controls entanglement growth during the simulation itself,
        not the output broadening). `damping` selects the taper shape
        ("exp"/"gaussian"/"parzen"), see
        `timedependent._damping_window`'s docstring; `predict`/`lp_*`
        enable/configure linear-prediction extrapolation of the
        reconstructed real-time correlator before that taper is applied,
        see `dynamicstk.linearprediction.linear_predict_extend`.

    The second branch. Only the "greater" contour
    G>_{O1,O2}(t) ~ <B GS|exp(-iHt)A GS> is evolved (A=O1^dagger, B=O2,
    exactly evolution_dmrg_DC's own convention), and a one-sided
    transform of it is a resolvent rather than the spectral density this
    codebase returns. The missing half comes from the adjoint pair on the
    *same* contour, not from the paper's own Eq. 5 second run at
    alpha0->-alpha0: see timedependent.lehmann_density_from_one_sided,
    which this shares with submode="TD". The contour does not obstruct
    that identity, because the damping it puts on each Lehmann term,
    exp(-D_n*alpha*t), is real and is the same for a pair and for its
    adjoint, so conjugating the adjoint run reproduces the backward-time
    half envelope and all. A pair that is provably its own adjoint, which
    is every example here, still costs one run.

    i,j: the sites of a string `name` ("ZZ", "cdc", ...), as everywhere
        else; ignored for an explicit operator pair. They are named here,
        and there is no **kwargs, because this function used to take one
        and read nothing from it: a misspelled keyword (alpha= for alpha0=,
        nmax= for n_max=) returned the default-parameter spectrum bit for
        bit, and i=/j= on the lower-level get_dynamical_correlator_MB route
        silently became i=j=0 (2026-09-24 audit, findings 9 and 10).
    """
    # Resolve the pair here, before anything else, and insist on symbolic
    # operators: the contour rebuilds A and B from their terms through
    # toMPO(), so a compiled one would otherwise pass the adjoint test,
    # survive get_dagger() and die inside toMPO several frames deeper
    # instead of raising the TypeError that names the problem.
    name = operatornames.str2MO(self, name, i=i, j=j,
            require_symbolic_for="submode='TDZ'")
    if self.tevol_method == "TEBD" and self.itensor_version in (3, "python"):
        warnings.warn("submode='TDZ': tevol_method='TEBD' has no step of "
                "complex time, two-site TDVP is used", RuntimeWarning,
                stacklevel=4)
    dt, reach = time_step(self, name, i, j, dt, "TDZ", delta=delta,
            integrator=step_integrator(self, "TDZ"), periods=damping_periods)
    if nt is None:
        if tmax is None: nt = int(damping_periods/delta/dt)
        else: nt = max(1, int(np.ceil(tmax/dt-1e-9)))
    tmax_eff = nt*dt
    omega0 = 2.*np.pi/tmax_eff  # paper's own convention: lowest resolvable frequency
    if alpha0 is None:
        alpha0 = _default_alpha0(reach, omega0, n_max)
        # a line at -|D| grows as e^{+|x|}, and the alternating series that
        # brings it back is 7 times worse at |x|=1 than for one at +|D|;
        # at half the angle it is at the error of the lines above
        if getattr(self, "_lines_below", False): alpha0 = alpha0/2.
    moved = []  # by the last order of the expansion, in units of the peak
    short = []  # by the times after the last one, in units of the peak
    rises = []  # of the energy along the contour, in units of the reach

    def transform(pair):
        O1, O2 = pair[0], pair[1]
        A = O1.get_dagger()  # matches evolution_dmrg_DC's own A=O1.get_dagger()
        B = O2
        ts, cs, last, rise = _complex_time_correlator(self, A, B, alpha0,
                n_max, dt, nt, omega0)
        cs = cs.real - 1j*cs.imag  # match evolution_DC's conjugation convention
        def curve(t, c):
            return _fourier_transform_correlator(t, c, dt, es=es,
                    window=window, delta=delta, factor=factor,
                    damping=damping, predict=predict, lp_order=lp_order,
                    lp_extend_factor=lp_extend_factor,
                    lp_fit_start_fraction=lp_fit_start_fraction,
                    lp_max_pole_radius=lp_max_pole_radius)
        out = curve(ts, cs)
        short.append(short_series_error(ts, cs, out[1], delta, damping,
                                        predict, lambda t, c: curve(t, c)[1]))
        peak = np.max(np.abs(out[1]), initial=0.0)
        if reach > 0.0 and peak != 0.0:  # else the correlator vanishes
            _es, y = _fourier_transform_correlator(ts, np.conj(last), dt,
                    es=es, window=window, delta=delta, damping=damping)
            moved.append(np.max(np.abs(y))/peak)
            rises.append(rise/reach)
        return out
    out = lehmann_density_from_one_sided(self, name, transform, i=i, j=j)
    warn_short_series("submode='TDZ'", max(short, default=0.0), nt, dt, delta,
            stacklevel=4)
    if max(rises, default=0.0) > ENERGY_RISE_TOL:
        warnings.warn("submode='TDZ': the time step dt=%.3g is unstable, the "
                "energy of the evolved state rises by %.1e of the energy of "
                "the lines where the contour can only lower it, and the curve "
                "is not reliable. Leave dt out, take a smaller one, or use "
                "tevol_method='TDVP'"
                % (dt, max(rises)), RuntimeWarning, stacklevel=4)
    elif max(moved, default=0.0) > LAST_ORDER_TOL:
        warnings.warn("submode='TDZ': the expansion back to real time is not "
                "converged, its last order (n_max=%d) moves the curve by %.1e "
                "of its peak, and lines at high energy lose height. Use a "
                "smaller alpha0 (now %.3g), or leave it out"
                % (n_max, max(moved), alpha0), RuntimeWarning, stacklevel=4)
    return out
