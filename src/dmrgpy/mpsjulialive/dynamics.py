import numpy as np

from .. import multioperator
from ..algebra import kpm
from ..kpmdmrg import dynamical_correlator_from_moments


def _max_energy_bound(self,H):
    """Variational upper bound on H's spectrum, from a reduced-effort
    ground-state search on -H (mirrors pyitensor.chain.Chain's own
    _maximum_energy: a Chebyshev-window bound, never a physical result).

    Runs on a clone, the bandwidth()/lowest_eigenvalue() path of the other
    backends, so the chain's own state, Hamiltonian and solve marks are
    never touched: a Julia deepcopy keeps the ITensor Index ids, so the
    clone's sites are the chain's. It used to run in place on the chain
    and put everything back afterwards; the solve is the same one (a cold
    start at min(maxm,20) and min(nsweeps,5)), so the bound is unchanged."""
    mbc = self.clone()
    mbc.maxm = min(self.maxm,20)
    mbc.nsweeps = min(self.nsweeps,5)
    mbc.set_hamiltonian(-1*H) # restart=True: a cold start
    return -mbc.gs_energy()


def _min_energy(self,H):
    """H's lower band edge from a solve at the chain's own parameters, for
    the Chebyshev window when the chain's e0 is not marked as that edge
    (groundstate.mark_lower_edge()): a state set with set_gs() or
    set_initial_wf(), gs_energy_generalized()'s, or one swept from a warm
    start (wf0=, reconverge=True, restart=False). On a clone, like
    _max_energy_bound() above, so the chain's state stays as it is."""
    mbc = self.clone()
    mbc.set_hamiltonian(H) # restart=True: a cold start
    return mbc.gs_energy()


def band_edge(self,H,which):
    """The upper ("max") or lower ("min") band edge of H for the Chebyshev
    window, solved once and kept on the chain, as the "python" session
    keeps its _bandwidth_max and _bandwidth_min. Each edge is a cold solve
    from a random start (_max_energy_bound, _min_energy), so before
    2026-12-16 every KPM call solved it again and two calls on the same
    state differed: on a 30-site Heisenberg chain at Sz=0 the upper edge
    came out 7.2249, 7.2184 and 7.2265 on three calls, and the curve moved
    by up to 1.6e-3 of the peak. The cache holds the Hamiltonian object it
    was solved for and the conserved sector, so set_hamiltonian(), a new
    sector and restart() (which drops it) solve again; a change of maxm
    or nsweeps keeps it, as on "python"."""
    sector = tuple(sorted((getattr(self,"conserved_sector",None)
                           or {}).items()))
    cache = getattr(self,"_julia_band_edges",None)
    if cache is None or cache[0] is not H or cache[1] != sector:
        cache = (H,sector,{})
        self._julia_band_edges = cache
    edges = cache[2]
    if which not in edges:
        if which == "max":
            edges[which] = _max_energy_bound(self,H)
        elif which == "min":
            edges[which] = _min_energy(self,H)
        else:
            raise ValueError("band_edge: which is 'max' or 'min', not %r"
                             % (which,))
    return edges[which]


def _same_mps(vi,vj,maxm,cutoff):
    from .juliasession import Main as Mainjl
    return bool(Mainjl.same_mps(vi,vj,maxm,cutoff))


def _kpm_moments_full(jlmpo,vi,vj,n,kpmmaxm,kpmcutoff):
    """Chebyshev moments <vj|T_k(scaledH)|vi>, via the standard three-term
    recursion T_{k+1} = 2*scaledH*T_k - T_{k-1}. The whole loop runs
    natively in Julia (kpm.jl's kpm_moments_full, driven through
    mpsalgebra.jl's own apply_op()/summps) rather than one
    Python<->Julia round trip per Chebyshev step -- confirmed directly
    that the per-step-round-trip version this replaced was ~1.7x slower
    than the compiled ITensor v3 backend even with a warm Julia session
    (30-site Heisenberg chain), which this closes. apply_op() (rather
    than mpsalgebra.jl's applyoperator(), which does an extra, redundant
    MPO contraction per call -- see its own docstring) roughly halves
    the cost again on top of that, since this recursion is O(n moments)
    calls and dominates KPM's total runtime."""
    from .juliasession import Main as Mainjl
    # on the GPU (device.set_backend("cuda")) a dense recursion runs on
    # copies of the MPO and the two vectors there (kpm_device.jl), and only
    # the moments come back; a sector stays on the CPU, with a warning
    from . import device
    from .device import julia_error_as_runtime
    try:
        out = device.kpm_moments(jlmpo,vi,vj,n,kpmmaxm,kpmcutoff)
        if out is not None:
            out = out[0]
        else:
            out = Mainjl.kpm_moments_full(jlmpo,vi,vj,n,kpmmaxm,kpmcutoff)
    except Exception as ex:
        # kpm.jl's error() (the moment bound) and a failure of the copy to
        # the card or of the recursion on it reach the caller as the
        # RuntimeError the other backends raise
        err = julia_error_as_runtime(ex)
        if err is ex:
            raise
        raise err from ex
    return list(out)


def _kpm_moments_accelerated(jlmpo,vi,n,kpmmaxm,kpmcutoff):
    """Same recursion as _kpm_moments_full, specialized for vi==vj (a
    diagonal correlator): the even/odd moment pair at each step is read
    off two consecutive Chebyshev vectors instead of two separate
    recursions, roughly halving the MPO applications. Native Julia loop,
    see _kpm_moments_full's note. Returns (moments, gap), gap the
    truncation check of the session backends (kpm_doubling_gap)."""
    from .juliasession import Main as Mainjl
    from ..pyitensor.chain import kpm_doubling_gap
    from . import device
    from .device import julia_error_as_runtime
    try:
        out = device.kpm_moments(jlmpo,vi,None,n,kpmmaxm,kpmcutoff)
        if out is None:
            out = Mainjl.kpm_moments_accelerated(jlmpo,vi,n,kpmmaxm,
                                                 kpmcutoff)
        out,direct = out
    except Exception as ex:
        err = julia_error_as_runtime(ex)
        if err is ex:
            raise
        raise err from ex
    out = [complex(x) for x in out]
    direct = [complex(x) for x in direct]
    return out,kpm_doubling_gap(out,direct)


def _check_first_moments(self,moments,Aop,Bop,M,wf):
    """kpmdmrg.check_kpm_first_moments on julia_live: the first two
    moments of the recursion against those of A|wf> and B|wf> applied with
    nothing truncated (kpm.jl's kpm_first_moments_exact)."""
    from .juliasession import Main as Mainjl
    from ..kpmdmrg import check_kpm_first_moments
    mu0,mu1,bound = Mainjl.kpm_first_moments_exact(Aop,Bop,M,wf)
    check_kpm_first_moments(self,moments,(complex(mu0),complex(mu1)),
                            float(bound))


def kpm_moments(self,mi,mj,delta,n_scale):
    """The KPM moments <mj|T_k(H_scaled)|mi> of the chain's current state
    on julia_live, what the session backends' kpm_dynamical_correlator
    returns: (moments,emin,emax,scale,n), with the moments not yet cut to
    the calibrated count n (kpmdmrg.dynamical_correlator_moments does the
    cut and kpm_extrapolate for every backend). mi=B and mj=A^dagger, as
    kpmdmrg passes them; delta is the effective resolution. The ground
    state is read, not solved, so the caller has it current already.

    The moments are computed with kpm.jl's native recursions
    (kpm_moments_full, or kpm_moments_accelerated when B|GS> and
    A^dagger|GS> are the same vector and kpm_accelerate is on)."""
    H = self.hamiltonian
    e0 = self.e0
    wf0 = self.wf0
    # The state is measured from its own energy e0, and the window takes
    # its lower edge from e0 only when a plain solve marked e0 as H's lower
    # edge (groundstate.mark_lower_edge), and from a solve of its own
    # otherwise, as the session backends do (2026-09-24c audit, finding 1).
    from ..groundstate import e0_is_lower_edge
    emin = e0 if e0_is_lower_edge(self) else band_edge(self,H,"min")
    emax = band_edge(self,H,"max")
    shift = -(emin+emax)/2.0
    scale = 1.0/((emax-emin)*self.kpm_scale)
    # the shared calibrated moment count, see
    # algebra/kpm.py::polynomials_for_broadening and kpmdmrg.py
    from ..algebra.kpm import polynomials_for_broadening
    n = polynomials_for_broadening(1.0/scale,delta,n_scale=n_scale)
    Hscaled_MO = (H+shift*multioperator.identity())*scale
    from .mpo import MPO
    from .juliasession import Main as Mainjl
    Hscaled = MPO(Hscaled_MO,MBO=self)
    Aop = MPO(mi,MBO=self)
    Bop = MPO(mj,MBO=self)
    from ..kpmdmrg import kpm_bond_dimension
    kpmmaxm = kpm_bond_dimension(self)
    psi1 = Mainjl.apply_op(Aop.jlmpo,wf0.jlmps,kpmmaxm,self.kpmcutoff)
    psi2 = Mainjl.apply_op(Bop.jlmpo,wf0.jlmps,kpmmaxm,self.kpmcutoff)
    from ..kpmdmrg import check_kpm_truncation
    if self.kpm_accelerate and _same_mps(psi1,psi2,kpmmaxm,self.kpmcutoff):
        moments,gap = _kpm_moments_accelerated(Hscaled.jlmpo,psi1,
                n,kpmmaxm,self.kpmcutoff)
        check_kpm_truncation(self,gap)
    else:
        moments = _kpm_moments_full(Hscaled.jlmpo,psi1,psi2,
                n,kpmmaxm,self.kpmcutoff)
    # the first two moments against the exact ones, as on v3 and "python"
    _check_first_moments(self,moments,Aop.jlmpo,Bop.jlmpo,Hscaled.jlmpo,
                         wf0.jlmps)
    return np.array(moments),emin,emax,scale,n


def general_kpm_moments(self,X,wfa,wfb,num_p,accelerate):
    """Chebyshev moments <wfb|T_k(X)|wfa> of an already rescaled operator
    X, the julia_live counterpart of the sessions' general_kpm: the same
    kpm.jl recursions, the vectors at kpm_bond_dimension and the chain's
    cutoff as on v3 and "python", the accelerated one when accelerate is
    on and the two states are the same vector, with the same two checks
    of the truncation (the doubling gap, and the first two moments against
    <wfb|wfa> and <wfb|X|wfa>)."""
    from .mpo import MPO
    from .juliasession import Main as Mainjl
    from ..kpmdmrg import (kpm_bond_dimension,check_kpm_truncation,
                           check_kpm_first_moments)
    Xop = MPO(X,MBO=self)
    vi,vj = wfa.jlmps,wfb.jlmps
    m = kpm_bond_dimension(self)
    if accelerate and _same_mps(vi,vj,self.maxm,self.cutoff):
        out,gap = _kpm_moments_accelerated(Xop.jlmpo,vi,int(num_p),
                m,self.cutoff)
        check_kpm_truncation(self,gap)
    else:
        out = _kpm_moments_full(Xop.jlmpo,vi,vj,int(num_p),
                m,self.cutoff)
    mu0 = complex(Mainjl.overlap(vj,vi))
    mu1 = complex(Mainjl.aMb(vj,Xop.jlmpo,vi))
    bound = float(np.sqrt(abs(complex(Mainjl.overlap(vi,vi)).real
                              *complex(Mainjl.overlap(vj,vj)).real)))
    check_kpm_first_moments(self,out,(mu0,mu1),bound)
    return np.array(out)


def kpm_dynamical_correlator(self,name=None,delta=1e-1,kernel="jackson",
        es=np.linspace(-1.,10,500),hodc_order=6,hodc_eta=None,**kwargs):
    """submode="KPM" on julia_live: kpmdmrg.dynamical_correlator_moments,
    whose julia_live branch calls kpm_moments() above, then the shared
    reconstruction. **kwargs goes to dynamical_correlator_moments, which
    takes i=/j= and raises TypeError on anything else. Kept here, rather
    than in kpmdmrg.get_dynamical_correlator, so that the reconstruction
    stays this module's dynamical_correlator_from_moments."""
    from ..kpmdmrg import dynamical_correlator_moments
    mus,emin,emax,scale,n,delta = dynamical_correlator_moments(self,
            name=name,delta=delta,**kwargs)
    # the frequency origin is the measured state's own energy, as on the
    # session backends (2026-09-24c audit, finding 1)
    return dynamical_correlator_from_moments(mus,emin,emax,scale,n,es,
            kernel=kernel,delta=delta,
            hodc_order=hodc_order,hodc_eta=hodc_eta,origin=self.e0)
