from __future__ import print_function
import numpy as np
import os
from . import mps
from . import timedependent
from . import groundstate
from . import operatornames
from . import correlator
from . import densitymatrix
from . import dynamics
from . import funtk
from . import vev
from . import mpsalgebra
from . import capabilities
from . import entanglement
from . import entropy
from . import excited
from . import effectivehamiltonian
from . import multioperator
from . import cppext
from .cppext import DEFAULT_ITENSOR_VERSION

dmrgpath = os.path.dirname(os.path.realpath(__file__)) # path to this package

one = np.matrix(np.identity(3))



class Coupling():
  def __init__(self,i,j,g):
    """Store a two-site coupling constant g between sites i and j"""
    self.i = i
    self.j = j
    self.g = g




class Many_Body_Chain():
  # counts the site sets the session has had: a change of conserved sector
  # gives the same session other site indices, which an operator built
  # before it does not have (staticoperator._site_stamp)
  _site_epoch = 0

  @property
  def maxm(self):
      """Maximum MPS bond dimension kept in the DMRG/TDVP truncations."""
      return self._maxm

  @maxm.setter
  def maxm(self,m):
      """Validated on assignment rather than several calls deep.

      maxm<=0 was checked nowhere: itensor_version=2/3 died inside
      ITensor with an uncatchable SIGABRT ("m > maxdim"), taking the
      user's whole process with them, and itensor_version="python"
      silently returned a bond-dimension-1 (product-state) energy for
      maxm=0 and something else again for maxm<0. Raising here names the
      parameter and the value, and does it at the line that set it."""
      try: mi = int(m)
      except (TypeError,ValueError):
          raise ValueError("maxm must be a positive integer, got "+repr(m))
      if mi<1:
          raise ValueError("maxm must be >= 1, got "+repr(m))
      self._maxm = mi

  @property
  def compress_method(self):
      """How sums of MPO-MPS products are truncated, see
      mpsalgebra.push_compress_method."""
      return self._compress_method

  @compress_method.setter
  def compress_method(self,method):
      """Sent to the session when it is set: every operation that
      truncates reads it there, and most of them have no entry of their
      own that would send it."""
      from .mpsalgebra import check_compress_method
      self._compress_method = check_compress_method(method)
      self._send_compress_method()

  def _send_compress_method(self):
      """Also called for every new session (sites.initialize, a copy)."""
      if (getattr(self,"_session",None) is not None
              and self.itensor_version in (3,"python")):
          self._session.set_compress_method(
                  getattr(self,"_compress_method","auto"))

  def __init__(self,sites,itensor_version=None,**kwargs):
      """Create a many-body chain over the given list of sites, and
      initialize its DMRG/ED backend (itensor_version selects which one).

      itensor_version=None (the default) means "pick one for me", which is
      cppext.default_backend(): the compiled ITensor v3 extension when it
      exists, and the pure-Python pyitensor backend when it does not (a
      pip install, which ships no C++). Naming a version explicitly is
      taken at face value and never re-routed here -- see
      cppext.default_backend()'s docstring.

      Any other keyword names a setting of the chain (maxm=, nsweeps=,
      noise=, kpmmaxm=, mode=, ...) and takes effect as if assigned right
      after construction, through its property setter where it has one
      (maxm=0 raises); a keyword that is not a setting raises TypeError
      naming it, see sites.check_settings()."""
      # what the model class built before handing over (Fermionic_Chain's
      # N, C, Cdag, Parafermionic_Chain's Sig, ...): the model's, and so
      # not a setting a keyword may overwrite
      model = set(vars(self))
      self.sites = sites # list of the sites
      self.Id = self.get_operator("Id",0)
#      self.path = id_generator() # random ID in dmrgpy_tmp
      self.ns = len(sites) # number of sites
      self.mode = None # no mode (use the input parameter)
      # fields, resorder, resordered_indexes, hubbard_matrix and fit_td
      # used to be set here too; nothing read any of them, and a
      # constructor keyword naming one was accepted and stored where
      # nothing reads it (2026-09-25b hole hunt, finding 4)
      self.fermionic = False
      self.sites_from_file = False
      self.excited_gram_schmidt = False # it does not seem very effective
      self.hamiltonian = None # Hamiltonian, as a multioperator
      self._dcex_excited_cache = None # cache for dcex.py's excited-state
          # search (submode="EX" dynamical correlator), invalidated in
          # restart()
      self._n_gs_manifold = None # the n_gs manifold of get_kondo_spectrum
          # (submode="TASK", kondomethod._task_manifold), dropped with the
          # state like the cache above
      self.use_ampo_hamiltonian = False # use ampo Hamiltonian
      # additional arguments
      self.kpmmaxm = None # bond dimension of the KPM Chebyshev vectors;
          # None follows the chain's maxm at the time of the call
          # (kpmdmrg.kpm_bond_dimension), a number fixes it
      self.maxm = 64 # bond dimension in wavefunctions
      self.mpomaxm = 5000 # bond dimension for operators
      self.nsweeps = 15 # number of sweeps
      # White density-matrix noise for the DMRG sweeps, applied at full
      # amplitude for the FIRST HALF of the sweeps and exactly zero for the
      # second (mpscpp3/chain_session.h: `sw <= nsweeps_/2 ? noise_ : 0.0`),
      # so it is an escape-from-a-local-minimum aid that anneals away rather
      # than a permanent perturbation.
      #
      # 1e-7 follows ITensor's own convention: its Sweeps constructor
      # defaults noise to 0, and its canonical DMRG samples lead with
      # 1E-7 and decay (ITensor/sample/dmrg.cc and mixedspin.cc use
      # `sweeps.noise() = 1E-7,1E-8,0.0`; the hubbard_2d samples use
      # 1e-6..1e-8).
      #
      # This default used to be 1e-1 -- six orders larger, and three to four
      # above anything in ITensor's own examples. Measured on a spinful
      # two-orbital open chain (16 spin-orbitals) against an exact
      # diagonalization, at matched maxm/nsweeps/penalties with noise as the
      # only variable: 1e-1 cost +1.29 meV of accuracy and 1.4x runtime at
      # maxm=40. The mechanism is the annealing schedule -- at 1e-1 the
      # second, noise-free half of the sweeps does not fully recover from
      # what the first half did.
      #
      # Among SMALL values the same model mildly prefers no noise at all
      # (maxm=60, error/time): 0 -> 0.043 meV/141s, 1e-8 -> 0.052 meV/170s,
      # 1e-6 -> 0.052 meV/174s, 1e-4 -> 0.082 meV/174s. So 1e-7 is not
      # chosen because it beats 0 here; it costs ~0.01 meV and ~20% runtime
      # against 0 on this model. It is kept because noise is an escape-from-
      # a-local-minimum mechanism and a default of exactly 0 removes it for
      # every caller, including the models that need it -- a trap that no
      # amount of extra sweeps or bond dimension escapes is a real failure
      # mode in this codebase (see docs/known_issue_idmrg_product_state_
      # collapse.md for the iDMRG analogue, which needed noise added, not
      # removed). A caller who has checked their model can still set 0, and
      # groundstate.py's own reconvergence retry already does exactly that.
      self.noise = 1e-7 # noise for dmrg (ITensor's own sample value)
      # Bond-dimension ramp for the ground state (mpscppN/chain_session.h's
      # Chain::make_sweeps_ramped(), pyitensor/chain.py's
      # _make_sweeps_ramped()): rather than running all nsweeps at the
      # full self.maxm, spend the first bond_ramp_fraction of the schedule
      # growing the sweep bond dimension geometrically from
      # bond_ramp_start up to self.maxm, and hold it there for the rest.
      # Since two-site DMRG costs ~O(m^3) per bond, those early sweeps --
      # which mostly just locate the right variational subspace and gain
      # little from a large m -- become much cheaper, and the expensive
      # full-maxm sweeps start from an already-good state. This is the
      # standard ITensor sweep-table idiom (see the example table at the
      # top of ITensor's own sweeps.h).
      #
      # The ramp spans a fixed *fraction* of the schedule rather than
      # growing as fast as it can (doubling per sweep, which is what was
      # tried first): growing fast minimizes the number of cheap sweeps
      # and so gives away nearly all of the speedup: on a 30-site
      # inhomogeneous Heisenberg-Hubbard chain at nsweeps=20, doubling
      # leaves only 4 of 20 sweeps below a maxm of 150. Filling half the
      # schedule instead measures 2.15x at maxm=90 and 1.7-2.0x at
      # maxm=60 on that model, for the same energy to ~1e-8 -- rerun it
      # with examples/groundstate/bond_dimension_ramp.
      # At the default 0.5 the second half of the schedule -- and hence
      # the returned energy -- always runs at the full self.maxm.
      self.bond_ramp = True # ramp the bond dimension across gs sweeps
      self.bond_ramp_start = 10 # bond dimension of the first sweep
      self.bond_ramp_fraction = 0.5 # fraction of the sweeps spent ramping
      # The noise term is most useful while the state is still being
      # built; it decays by this factor per ramping sweep and is off
      # entirely once the schedule reaches the full self.maxm, so the
      # final, converged sweeps are noise-free.
      self.bond_ramp_noise_decay = 0.1
      self.dmrg_method = "TWO_SITE" # ground-state solver: "TWO_SITE"
          # (two-site DMRG, every backend) or "CBE" (one-site DMRG with
          # controlled bond expansion, Gleis, Li, von Delft, PRL 130,
          # 246402 (2023); itensor_version in ("python",3,"julia_live"),
          # pyitensor/cbe.py, mpscpp3/cbe.h and mpsjulialive/cbe.jl, the
          # last two not in a conserved sector; v2 raises). Only the ground-state solve reads
          # it; the excited-state, generalized and non-Hermitian solves run
          # without it and warn (groundstate.warn_two_site).
      self.nh_gs_method = "imaginary_time" # how gs_energy()/get_gs()
          # solve a non-Hermitian H on DMRG: "imaginary_time" (implicit
          # imaginary-time steps with H and a Rayleigh-Ritz on the last
          # states, nhlevels.py; v3 and "python", with
          # NH-DMRG elsewhere and as its fallback), "filter" (a restarted
          # Chebyshev filter on an ellipse by sketched sums, nhfilter.py;
          # experimental, v3 and "python", with the imaginary-time route
          # as its fallback) or "nhdmrg" (NH-DMRG alone, nhdmrg.py).
          # mode="ED" is untouched.
      self.cbe_delta = 0.1 # "CBE" and tevol_method="TDVP_CBE": each bond is
          # expanded to (1+cbe_delta)*maxm before a one-site update and
          # trimmed back to maxm after it (the paper's delta)
      self.verbose = False # print the C++ DMRG per-sweep progress output
      self.kpmcutoff = 1e-12 # cutoff in KPM
      self.cutoff = 1e-12 # cutoff in ground state
      self.tevol_custom_exp = True # custom exponential function for Tevol
      self.tevol_method = "TDVP" # real-time MPS evolution method: "TDVP"
          # (default, itensor_version in (3,"python"), two-site TDVP via
          # mpscpp3/chain_session.h's or pyitensor's quench_tdvp()/
          # evolve_and_measure_tdvp()), "TDVP_GSE" (one-site TDVP with
          # Krylov global subspace expansion, arXiv:2005.06104 -- same
          # itensor_version support as "TDVP"; see tdvp_gse_* below),
          # "TDVP_CBE" (one-site TDVP with controlled bond expansion
          # before every local step, arXiv:2208.10972, pyitensor/cbe.py,
          # mpscpp3/cbe.h and mpsjulialive/cbe.jl, so itensor_version in
          # ("python",3,"julia_live"), v2 raises; the
          # bond grows up to maxm at every step, see cbe_delta),
          # "TEBD" (2nd-order-Trotter TEBD, pyitensor/tebd.py or
          # mpscpp3/tebd.h -- itensor_version in (3,"python"), and only
          # for a strictly nearest-neighbor Hamiltonian; gates are built
          # once from the bare bond Hamiltonians and reused every step,
          # so it's cheaper per step than TDVP whenever it applies),
          # "AUTO" (tries "TEBD" first and transparently falls back to
          # "TDVP" if self.hamiltonian turns out not to be strictly
          # nearest-neighbor -- same itensor_version support as "TEBD";
          # see timedependent.py's _tebd_or_tdvp() for the actual
          # try/fallback and why this isn't the default), or
          # "MPO" (the legacy 2nd-order Taylor-expanded evoloperator()
          # backup, the only option for itensor_version=2, since none of
          # TDVP/TDVP_GSE/TEBD exist there -- a v2-API port of TDVP was
          # attempted but reverted after a severe, unresolved performance
          # regression at n>~10 sites, see git history around
          # mpscpp2/TDVP/ if picking this up again). See
          # timedependent.py's evolution_dmrg_DC()/evolve_and_measure_dmrg()
          # for the actual dispatch.
      self.tdvp_gse_sweeps = 3 # "TDVP_GSE" only: number of leading TDVP
          # sweeps preceded by a global-subspace-expansion step; after
          # that, bond dimension is left to whatever GSE already grew it
          # to (one-site TDVP alone never grows it further) and only
          # plain one-site TDVP sweeps run. Mirrors mpscpp3/TDVP/sample/
          # run.cc's own "if(n<3)" -- GSE mainly matters early, while the
          # state's bond dimension is still small.
      self.tdvp_gse_krylov_order = 3 # "TDVP_GSE" only: dimension of the
          # Krylov subspace {phi,H*phi,...} built at each GSE step
          # (TDVP/README.md's "KrylovOrd").
      self.tdvp_gse_cutoff = 1e-8 # "TDVP_GSE" only: SVD cutoff used both
          # for each Krylov-vector MPO application and for the final
          # density-matrix truncation in global_subspace_expand().
      self.cvm_tol = 1e-5 # tolerance of cvm_solver="cg" and of
          # applyinverse, relative to ||b|| = eta*||B|GS>||
          # (cvm.py::cvm_correction_vector)
      self.cvm_nit = 1e3 # iterations of the same two
      self.cvm_patience = 50 # cvm_solver="cg" early stop: iterations without a new
          # minimum of the CG functional phi, which exact CG lowers at
          # every step, so this fires only once a truncated recurrence has
          # stopped improving (see cvm.py::cvm_correction_vector)
      self.cvm_blowup = 100.0 # cvm_solver="cg" early stop: phi above its minimum
          # and the running residual this many times above the best
          # iterate's means the truncated recurrence is diverging
      self.cvm_solver = "direct" # CVM linear solver: "direct" (the
          # two-site sweeps of submode="CVM_explicit", cvmexplicit.py, on
          # "python", 3 and "julia_live"; the conjugate gradient on v2, and
          # with a warning for compiled operators or a non-Hermitian H in a
          # conserved sector, where "julia_live" sweeps), "cg" (global conjugate gradient over whole-MPS
          # primitives, every backend) or "variational" (Jeckelmann's dynamical
          # DMRG: minimize <x|M|x>-2Re<b|x> by two-site sweeping, so the
          # truncation is part of the ansatz instead of an error injected
          # after every operation -- itensor_version="python", 3 or
          # "julia_live", and only for A=B^dagger, the conjugate gradient
          # with a warning otherwise; see pyitensor/ddmrg.py). Any other
          # value raises (cvm.resolve_cvm_solver)
      self.cvm_nsweeps = 6 # largest number of sweeps for cvm_solver="variational"
      self.cvm_local_maxiter = 200 # conjugate-gradient iterations of
          # each two-site solve of cvm_solver="variational"; the route
          # warns when solves of its last sweep end here unconverged
      self.compress_method = "auto" # truncation of the sums of MPO-MPS
          # products in KPM, NH-KPM and the BiCGSTAB inverse:
          # "deterministic", "sketch" (a random sketch, arXiv:2504.06475,
          # itensor_version="python" and 3) or "auto", see
          # mpsalgebra.push_compress_method
      self.inverse_solver = None # applyinverse() on DMRG:
          # "bicgstab" (global BiCGSTAB over whole-MPS primitives, every
          # backend) or "sweep" (two-site sweeps with local GMRES,
          # pyitensor/implicit.py's linear_solve, itensor_version="python",
          # 3 (Chain::apply_inverse_sweep, since 2026-12-02) and, without
          # a conserved sector, "julia_live");
          # None takes "sweep" on "python" and "julia_live" without a
          # conserved sector for
          # an operator not proven Hermitian (a resolvent z-H off the real
          # axis) and "bicgstab" otherwise (mpsalgebra.resolve_inverse_solver)
      self.inverse_nsweeps = 10 # largest number of sweeps for "sweep",
          # and for the direct sweeps of submode="CVM_explicit"
      self.cvm_weight_tol = 1e-2 # relative tolerance on the spectral
          # weight of the two sweep routes, submode="CVM_explicit" on
          # "python" and 3 (cvmexplicit.py) and cvm_solver="variational":
          # each warns naming cvm_maxm when its estimate of the relative
          # error is above it; CVM_explicit's sweeps end once the weight
          # changes by less than a tenth of it
      self.cvm_maxm = None # bond dimension for the CVM correction
          # vector, independent of the ground state's own maxm (mirrors
          # kpmmaxm): a correction vector solving [(H-omega)^2+eta^2]xc=b
          # can need a different entanglement structure than the GS.
          # None (the default, the author's pick of 2026-12-02) follows
          # the chain's maxm at the time of the call; a number fixes it.
          # Every reader goes through cvm.correction_vector_maxm.
      self.kpm_scale = 0.7 # scaling of the spectra for KPM
      self.kpm_accelerate = True # set to true
      # Multiplier on the calibrated number of Chebyshev moments, whose
      # base value (algebra/kpm.py::polynomials_for_broadening) already
      # makes the KPM line FWHM = 2*delta at the band centre, the width
      # the resolvent submodes give for the same delta. So 1 asks for the
      # broadening you asked for and larger values buy a sharper curve at
      # proportionally higher cost. It defaulted to 3 while the base count
      # was the uncalibrated round((emax-emin)/delta). It must be a
      # positive integer, checked on every route before dispatch
      # (algebra/kpm.py::validate_kpm_n_scale): 1.5, 0.5, 0 or True
      # raise, where some backends used to round them down silently. It
      # cannot ask for fewer moments than the calibration, so a broader
      # line than delta gives is asked for with a larger delta.
      self.kpm_n_scale = 1 # multiplier on the calibrated polynomial count
      self.gs_from_file = False # start from a random wavefunction
      self.excited_from_file = False # read excited states
      self.e0 = None # no ground state energy
      self.wf0 = None # no initial WF
      self.skip_dmrg_gs = False # skip the DMRG minimization
      self.computed_gs = False # computed the GS already
      # the sweep check of the last Hermitian ground-state solve on "python",
      # v3 and julia_live (groundstate.check_gs_convergence), None before one
      self.gs_certificate = None
      # ITensor version, resolving the "pick one for me" default
      self.itensor_version = (cppext.default_backend()
              if itensor_version is None else itensor_version)
      self.has_ED_obj = False # ED object has been computed
      self.ED_obj = None # no ED object
      # KPM moment extrapolation (algebra/kpmextrapolate.py): compute the
      # moments for kpm_extrapolate_factor*delta and continue the series to
      # the count of delta with an autoregressive fit (statsmodels); the
      # mode rescales the moments before the fit, "plain" (as they are),
      # "1/n" (times n+1) or "power" (a fitted power law divided out)
      self.kpm_extrapolate = False # use extrapolation
      self.kpm_extrapolate_factor = 2.0 # factor for the extrapolation
      self.kpm_extrapolate_mode = "plain" # mode of the extrapolation
      # KPM energy truncation (Holzner et al., PRB 83, 195115 (2011),
      # Sec. III-B) -- itensor_version "python" or 3 only (mpscpp2/v2 has
      # no port), see pyitensor/kpm_energy_truncation.py +
      # mpscpp3/chain_session.h's kpm_dynamical_correlator_truncated()
      # (an independent method from kpm_dynamical_correlator, not a
      # branch inside it) and kpmdmrg.py's own dispatch between the two.
      # Off by default (existing kpm_scale behavior is unaffected);
      # enables kpm_scale to be pushed below its current safe floor
      # (~0.5 in this codebase's bandwidth-midpoint-centered rescaling
      # convention) for higher KPM spectral resolution, at the cost of
      # the extra truncation-sweep work per Chebyshev vector.
      self.kpm_energy_truncate = False # enable energy truncation
      self.kpm_truncate_dK = 10 # per-site Krylov subspace dimension
      self.kpm_truncate_nsweeps = 1 # number of truncation sweeps
      self.kpm_truncate_threshold = 1.0 # energy threshold (rescaled units)
      # the check of the last filtered KPM call (kpmwindow.py), None until
      # one, and set to None again at the start of every correlator and
      # distribution call (kpmwindow.clear_certificate)
      self.kpm_window_certificate = None
      self.krylov_certificate = None # of get_krylov_spectrum
      # in-process session (mpscpp2/mpscpp3's pybind11 bindings.cc for
      # itensor_version 2/3, or pyitensor.chain.Chain -- a plain Python
      # object, no pybind11 involved -- for itensor_version="python"),
      # built in sites.py::initialize() for itensor_version in
      # (2,3,"python"). Stays None if a C++ extension isn't compiled, in
      # which case mode.py falls back to ED -- there is no file-based DMRG
      # backend left to fall back to. ("python" has no such precondition:
      # it's always available, see cppext.py.)
      self._session = None
      # Conserved-sector (quantum-number) targeting, off by default -- see
      # set_conserved_sector(). None means "no sector": DMRG searches the
      # full Hilbert space, which is what every backend has always done.
      self.conserved_sector = None
      # whether self._session actually carries that sector. False both
      # when no sector is set and when only the ED backend can represent
      # it (a chain whose DMRG sites lack the quantum number, e.g. Nf
      # alone on a chain of spins and fermions, which mode="ED" targets
      # and DMRG cannot) -- mode.py refuses DMRG in the latter case.
      self._sector_on_session = False
      # Every other keyword is a chain setting and takes effect as if it
      # had been assigned right after construction; anything else raises
      # (sites.check_settings). They used to go to initialize(), which
      # ignores them, so Spin_Chain(sites, maxm=4) ran at maxm=30. All of
      # them after initialize(), mode included: applied first, mode="ED"
      # built no session, so a later mode=None had no DMRG to go back to
      # and Thermal_Spin_Chain, which writes its own mode onto the chain,
      # failed where sc.mode="ED" after construction keeps a session.
      from .sites import check_settings
      settings = check_settings(self,kwargs,model=model)
      self.initialize() # and initialize the sites
      for k,v in settings.items(): setattr(self,k,v) # through any setter
  def initialize(self,**kwargs):
      """Initialize the sites"""
      if self.mode=="ED": return # do nothing
      if self.itensor_version in [2,3,"python","julia"]:
          from .sites import initialize
          initialize(self)
      elif self.itensor_version=="julia_live":
          from .mpsjulialive.sites import initialize
          initialize(self)
      else: raise ValueError("Unknown itensor_version %r" % self.itensor_version)
  def __copy__(self):
      """copy.copy(chain) is chain.copy(). A shallow copy shared the live
      session, so a solve on the copy left its state and its Hamiltonian
      there for the correlators of the original (2026-12-24b hole hunt,
      finding 21)."""
      return self.copy()
  def _same_attributes(self):
      """A second object with the attributes of this one, the session
      included: for the library, to drop some of them before a pickle or a
      deepcopy. Do not calculate with it."""
      out = self.__class__.__new__(self.__class__)
      out.__dict__.update(self.__dict__)
      return out
  def __getstate__(self):
      """What a pickle of the chain holds. A session of ITensor (v2, v3)
      does not pickle, so the chain goes without it and without its caches.
      On v3 its ground state, solved or set by hand, goes along as site
      arrays, and the restored chain answers with it; v2 has no array
      bridge, so the restored chain solves on its first ground-state read.
      On "python" and on ED the whole chain pickles."""
      if self._session is None or self.itensor_version not in (2,3):
          return self.__dict__
      held = groundstate.held_state(self) if self._moves_states() else None
      if held is None and (getattr(self,"_gs_supplied",False)
              or getattr(self,"_gs_injected",None) is not None):
          import warnings
          warnings.warn("the state given with set_gs() or set_initial_wf() "
                  "is not kept in the pickle of an itensor_version=%s chain; "
                  "pickle the state next to the chain and set it again"
                  %self.itensor_version,stacklevel=2)
      out = self._same_attributes()
      out._reset_dmrg_state()
      for k in ("_session","pychain_object","_session_ham_cache",
                "_n_gs_manifold"): out.__dict__[k] = None
      out.__dict__["_pickled_session"] = True
      out.__dict__["_pickled_gs"] = held
      return out.__dict__
  def __setstate__(self,state):
      """Restore a pickled chain, with a new session when it had one"""
      self.__dict__.update(state)
      if not self.__dict__.pop("_pickled_session",False): return
      from . import cppext
      self._session = cppext.get_backend(self.itensor_version).Chain(self.sites)
      self._send_compress_method()
      if self.conserved_sector: self._apply_conserved_sector()
      # states restored before their chain, which holds them
      for wf in self.__dict__.pop("_pickled_states",[]): wf._restore()
      held = self.__dict__.pop("_pickled_gs",None)
      if held is not None: groundstate.hold_state(self,held)
  def _moves_states(self):
      """Whether a state of this chain can go to another session of its
      backend: v2 has no way, and neither has an extension that cannot tell
      whose site indices a state has"""
      return hasattr(self._session,"mps_site_set")
  def __deepcopy__(self,memo):
      """Deepcopy that never tries to copy the in-process extension session
      (an opaque Chain object -- pybind11-backed for itensor_version 2/3,
      see mpscpp2/mpscpp3's bindings.cc, or a plain pyitensor.chain.Chain
      for itensor_version="python"): the C++ handle has no pickle/deepcopy
      support, and cloning a live session doesn't have a well-defined
      meaning anyway for either backend. clone() (used by
      bandwidth()/lowest_eigenvalue()) needs a working session of its own
      though, so a fresh Chain is built for the clone instead of copying
      the original one (a Chain only needs the site list to construct; any
      wavefunction/Hamiltonian state is set up again by whatever the clone
      is used for)."""
      from copy import deepcopy
      cls = self.__class__
      out = cls.__new__(cls)
      memo[id(self)] = out
      for k,v in self.__dict__.items():
          if k=="_session": out.__dict__[k] = None
          elif k=="pychain_object": out.__dict__[k] = None # a cache, rebuilt
          elif k in ("_session_ham_cache","_gs_terms"): out.__dict__[k] = None
              # groundstate.py's Hamiltonian-send cache holds a reference
              # to the session itself: deepcopying it would try to copy
              # the pybind11 Chain (unsupported), and the clone gets a
              # fresh, empty session below anyway, so it must start with
              # no send-cache
          elif (k in ("jlsites","jlsites_dense")
                  and self.itensor_version=="julia_live"):
              out.__dict__[k] = v # shared on purpose: a Julia Index is
              # immutable, and a clone on the same indices is what lets
              # its states contract with the original's (sectordc.py)
          elif (k in ("_dcex_excited_cache","_sector_states_cache",
                      "_n_gs_manifold")
                  and (self._session is not None
                       or self.itensor_version=="julia_live")):
              out.__dict__[k] = None # MPS of the old session, see below;
              # the sector cache would also deepcopy whole clone chains
          else: out.__dict__[k] = deepcopy(v,memo)
      if self._session is not None:
          from . import cppext
          out._session = cppext.get_backend(self.itensor_version).Chain(out.sites)
          out._send_compress_method()
          # a fresh session starts sector-less; re-apply the clone's own
          # sector so it searches the same Hilbert space the original did
          if out.conserved_sector: out._apply_conserved_sector()
          # ...and with no ground state. The copied wf0 (and every cached
          # MPS: dcex's excited states, sectordc's per-sector solves) is an
          # MPS whose indices belong to the ORIGINAL session's site set,
          # which the fresh Chain(out.sites) does not share: handing it to
          # the clone's session aborts the process on v3 (an index
          # mismatch inside a contraction) and raises on "python". The
          # clone used to keep computed_gs=True with that wf0 and an empty
          # session, and every correlator ran only because its first line
          # forced a re-solve (2026-09-24b hole hunt, finding 13's
          # reviewer); now the clone solves on its first ground-state read,
          # like any fresh chain. copy() gives it the state, converted.
          out._reset_dmrg_state()
          # an MPO Hamiltonian is an operator of the original chain
          groundstate.own_hamiltonian(out)
      return out
  def _reset_dmrg_state(self):
      """Invalidate any cached ground state computed under the previous
      backend/session. Without this, switching backend on an existing
      chain (setup_cpp/setup_python/setup_julia) would leave
      self.computed_gs=True and self.wf0 pointing at the OLD backend's
      wavefunction: gs_energy() would then silently return the stale
      energy without recomputing on the new backend, and vev()/get_gs()
      would hand the old backend's MPS handle to the new backend's
      session (a hard crash for the C++ backends, since an mpscpp2 MPS
      cpp_handle is not valid input to an mpscpp3 Chain, or vice versa).
      Same fields restart() resets, minus has_ED_obj (the ED backend is
      independent of itensor_version, so it doesn't need invalidating
      just because the DMRG backend changed). The MPS caches built on the
      old session (dcex's excited states, sectordc's per-sector solves)
      and any pending injected state go with it, for the same reason."""
      self.computed_gs = False
      self.gs_from_file = False
      self.skip_dmrg_gs = False
      self.wf0 = None
      self.e0 = None
      self._gs_solver_key = None
      self._gs_injected = None
      self._gs_promoted = None # see groundstate.promoted_sector()
      self._gs_terms = None # see groundstate._terms_of_state()
      self._gs_block_open = False # see groundstate.check_sector_blocks()
      self._gs_no_edge = None # see groundstate.free_band_edge()
      self._gs_supplied = False
      self._dcex_excited_cache = None
      self._sector_states_cache = None
      self._kpm_window_cache = None
      # the sweep check of the old solve: read after a switch, it named
      # the old backend's sweeps for a state the new one had not solved
      self.gs_certificate = None
      self.generalized_certificate = None
      self._gs_sweeps_unconverged = None
      self._gs_record_kept = None # see groundstate._keep_first_solve()
      self._n_gs_manifold = None
  def set_conserved_sector(self,**qns):
      """Confine every calculation on this chain to one quantum-number sector.

      Called with no arguments, sector targeting is switched off again and
      the chain goes back to searching the full Hilbert space (the default).
      Otherwise each keyword is a conserved quantity and its target value:

          fc.set_conserved_sector(Nf=6)        # exactly 6 particles
          sc.set_conserved_sector(Sz=0)        # total Sz=0
          hc.set_conserved_sector(Nf=8,Sz=0)   # Hubbard: both at once

      Which quantities a chain offers follows from its site types: `Nf`
      (particle number) for spinless and spinful fermions, `Sz` (total spin
      projection, in ITensor's integer 2*Sz units -- Sz=1 is one spin-1/2's
      worth) for every spin chain and for spinful fermions, `Nb` (boson
      number) for boson chains.
      Some charges are defined modulo n only. `Pf` is the parity of the
      number of fermions, 0 (even) or 1 (odd), on every fermionic chain. It
      is what a Hamiltonian with pairing conserves. `T` is the clock charge
      of a parafermion chain, sum_i N_i modulo Z, from 0 to Z-1. `Ps` is the
      parity of the steps of the spins from their lowest state, on every
      chain with Sz, where an up electron counts as one step: a term
      Sx_i Sx_j conserves it (the XYZ chain, the Ising chain in a field
      along z). `Pb` is the parity of the number of excitations of a chain
      with bosons, the bosons and the steps of the spins: a coupling
      Sx (A+Adag) conserves it (the Rabi model). On a chain of spins and
      bosons `Nexc` is that number itself, which S+ A + S- Adag conserves
      (the Jaynes-Cummings model).
      The charges can be fixed together, and one that the others fix is
      only checked.
      Asking for only some of what a site type offers is allowed and means
      exactly what it says: a Hubbard chain with Nf alone conserves particle
      number while leaving Sz free, so Sz-breaking terms remain legal.

      Two things follow from turning this on, both enforced rather than left
      to be discovered. Every operator built on the chain -- the Hamiltonian,
      but also anything passed to vev()/correlators -- must itself conserve
      the requested quantities, or a ValueError names the offending operator
      (`Sx` on an Sz-conserving chain, a bare `C` on an Nf-conserving one);
      a Hamiltonian written as Sx.Sx+Sy.Sy+Sz.Sz is fine, since that sum does
      conserve Sz even though its individual terms do not. And the sector
      invalidates the Hamiltonian/ground state already sent to the session,
      so the next gs_energy() re-sends and re-solves.

      Four solvers implement this: DMRG with itensor_version=3 (genuinely
      block-sparse QN tensors), DMRG with itensor_version="julia_live"
      (ITensors.jl's QN site indices, see mpsjulialive/sector.py), DMRG
      with itensor_version="python" (a charge grading on dense storage
      plus a charge penalty on the variational solves, see
      pyitensor/sector.py), and mode="ED" (the charge is diagonal in the
      ED product basis, so a sector is a set of basis states and every
      assembled operator is restricted to the corresponding submatrix, see
      edtk/edchain.py). The API, the units (Sz in 2*Sz units) and the
      answers are the same on all four; itensor_version=2 has no quantum
      numbers at all and still refuses rather than answering with the
      global ground state.

      Two things about the ED implementation differ in kind rather than in
      result. It builds the *full* Hilbert space and then restricts, so a
      sector buys a smaller eigenproblem and not a smaller construction.
      And an unreachable target (Nf=99 on an 8-site chain) surfaces at the
      first calculation rather than here, since the ED object is built
      lazily; the quantum-number *names* are checked immediately either way.
      """
      previous = self.conserved_sector # restored below if the request is rejected
      previous_on_session = self._sector_on_session
      if not qns: # switch sector targeting off
          self.conserved_sector = None
      else:
          for k,v in qns.items():
              if not isinstance(v,(int,np.integer)):
                  raise ValueError("set_conserved_sector: %s must be an integer "
                                   "(Sz is in 2*Sz units), got %s"%(k,repr(v)))
          self.conserved_sector = self._checked_sector(
                  {k:int(v) for k,v in qns.items()})
      if qns and self.itensor_version not in (3,"python","julia_live"):
          # DMRG on this backend cannot do it, but ED can -- as long as
          # this chain type defines the requested quantum numbers at all
          try: charges = self.get_sector_charge_operators()
          except NotImplementedError: charges = dict()
          charges = {**charges,**self.get_modular_charge_operators()}
          unknown = sorted(k for k in qns if k not in charges)
          if len(charges)==0 or len(unknown)>0:
              self.conserved_sector = previous
              raise NotImplementedError(
                  "set_conserved_sector%s is implemented for "
                  "itensor_version=3, \"python\", \"julia_live\" and "
                  "mode=\"ED\" (this chain uses %s%s). Switch with "
                  "setup_cpp(version=3) or setup_python(), or run it "
                  "with mode=\"ED\"."
                  %("" if len(unknown)==0 else " with %s"%unknown,
                    repr(self.itensor_version),
                    "" if len(charges)>0 else
                    ", whose ED backend defines no conserved quantities"))
      try:
          self._apply_conserved_sector()
      except Exception: # unreachable target, wrong quantum number for these
          self.conserved_sector = previous # sites, ...: leave the chain as it was
          self._sector_on_session = previous_on_session
          # A session rolls a rejected request back by itself and keeps its
          # Hamiltonian and its state. Setting the old sector on it again
          # would drop both, on new site indices, while the chain still
          # counts them as sent. julia_live's site set is put back here.
          if self.itensor_version=="julia_live":
              try: self._apply_conserved_sector()
              except Exception: self._sector_on_session = previous_on_session
          raise
      self.restart() # the Hamiltonian/ground state were built on the old sites
  def get_sector_charge_operators(self):
      """The conserved quantities this chain offers to
      set_conserved_sector(), as {name: MultiOperator} measuring each one
      over the whole chain -- `Nf` counts particles, `Sz` is in ITensor's
      integer 2*Sz units (so one spin-1/2's worth is 1), `Nb` counts
      bosons.

      This is what the ED backend targets a sector with: each operator is
      diagonal in the ED product basis, so its eigenvalue labels every
      basis state and the sector is the set of states carrying the
      requested labels (see edtk/edchain.py::set_conserved_sector). The
      DMRG backends do not use it -- they get their quantum numbers from
      the site set instead -- but the names and units are deliberately the
      same on both sides.

      The parafermion chains conserve no such charge and leave this raising;
      theirs is modulo Z (get_modular_charge_operators).
      """
      raise NotImplementedError(
          "%s defines no conserved quantities for set_conserved_sector"
          %type(self).__name__)
  def get_modular_charge_operators(self):
      """The conserved quantities that are defined modulo n only, as
      {name: (n, MultiOperator)}: the charge is the operator modulo n. Every
      chain that counts electrons offers their parity `Pf`, n=2, and every
      chain with Sz the parity `Ps` of the steps of the spins from their
      lowest state and of the up electrons. They are
      kept apart from get_sector_charge_operators(), whose charges add up
      as integers."""
      try: charges = self.get_sector_charge_operators()
      except NotImplementedError: return dict()
      out = {"Pf":(2,charges["Nf"])} if "Nf" in charges else dict()
      if "Sz" in charges:
          # 2Sz is Nup-Ndn on electrons and 2(steps-S) on a spin
          steps = charges["Sz"]+sum(s-1 for s in self.sites if 1<s<10)*self.Id
          if "Nf" in charges: steps = steps+charges["Nf"]
          out["Ps"] = (2,0.5*steps)
      return out
  def _checked_sector(self,sector):
      """The sector of set_conserved_sector with the charges modulo n in
      0,...,n-1, or ValueError. A charge by name that the others fix, as Nf
      fixes the parity Pf, is left out when they agree, and the sector is
      empty when they do not (charge.without_fixed)."""
      from .multioperatortk.charge import without_fixed
      from .pyitensor.sites.siteset import LABELLED
      modular = self.get_modular_charge_operators()
      for k,(n,_) in modular.items():
          if k in sector and not 0<=sector[k]<n:
              raise ValueError("set_conserved_sector: %s is a charge modulo "
                      "%d, one of %s, got %d"
                      %(k,n,list(range(n)),sector[k]))
      by_name = set(sector)&set(LABELLED)
      if by_name:
          try: offered = set(self.get_sector_charge_operators())|set(modular)
          except NotImplementedError: offered = set(modular)
          if by_name-offered:
              raise ValueError("set_conserved_sector: this chain does not "
                      "have %s, it offers %s. Pb, the parity of the number of "
                      "excitations, needs a chain with bosons, their number "
                      "Nexc a chain of spins and bosons, and Ps, the parity "
                      "of the spins, one with spins"
                      %(sorted(by_name-offered),sorted(offered)))
      return without_fixed(self,sector) if len(sector)>1 else sector
  def _site_spins(self):
      """The spin of the electron that every site holds, +1 (up), -1
      (down) or 0 (no label), when the chain stores spinful fermions on
      spinless modes; None when it does not. This is what lets the DMRG
      sites of such a chain carry Sz: an occupied up mode then counts as
      Sz=+1 and an occupied down mode as Sz=-1, in 2*Sz units, next to
      Nf=1. The type codes of the sites, and so every calculation outside
      an Sz sector, do not change."""
      return None
  def _apply_sector_to_ed(self,edobj):
      """Push this chain's conserved sector down to a freshly built ED
      object. Called from every get_ED_obj(): restart() (which
      set_conserved_sector calls) drops the cached ED object, so the
      sector is applied exactly once, when the object is rebuilt."""
      # the order of the sites is the order of the basis of its states
      edobj.site_codes = tuple(int(s) for s in self.sites)
      sector = getattr(self,"conserved_sector",None)
      if not sector: return edobj
      try: charges = dict(self.get_sector_charge_operators())
      except NotImplementedError: charges = dict()
      modular = self.get_modular_charge_operators()
      charges.update({k:op for k,(n,op) in modular.items()})
      edobj.set_conserved_sector(sector,charges,
                                 {k:n for k,(n,op) in modular.items()})
      return edobj
  def _drop_ED_obj(self):
      """Forget the ED objects, which carry the sector and the Hamiltonian
      they were built with (_apply_sector_to_ed); the next ED call builds
      them again. Every change of either has to drop them."""
      self.has_ED_obj = False
      self.ED_obj = None
      if getattr(self,"pychain_object",None) is not None:
          self.pychain_object = None # pychainwrapper.get_pychain's cache
  def _apply_conserved_sector(self):
      """Push self.conserved_sector down to the in-process session, which is
      where the site set actually gets rebuilt (chain_session.h's
      Chain::set_conserved_sector). hasattr-guarded so an extension compiled
      before this existed still works as long as no sector is requested."""
      self._sector_on_session = False
      ed_only_ok = self.mode=="ED" # ED targets the sector by itself
      if self.itensor_version=="julia_live":
          # the sector lives on the chain's Julia site set
          # (mpsjulialive/sector.py): a QN set on self.jlsites while it is
          # set, the dense self.jlsites_dense otherwise
          if not hasattr(self,"jlsites_dense"): return # no Julia sites
          # (a chain pinned to mode="ED" never builds them)
          from .mpsjulialive import sector as jlsector
          self._sector_on_session = jlsector.apply(self)
          return
      if self.itensor_version not in (3,"python"):
          # this DMRG backend has no quantum numbers at all
          if self.conserved_sector and not ed_only_ok:
              raise NotImplementedError(
                  "this chain targets the conserved sector %s, which DMRG "
                  "only implements for itensor_version=3, \"python\" and "
                  "\"julia_live\" -- clear it with "
                  "set_conserved_sector(), or run it with mode=\"ED\""
                  %(self.conserved_sector,))
          return
      if self._session is None: return
      if not hasattr(self._session,"set_conserved_sector"):
          if self.conserved_sector and not ed_only_ok:
              raise NotImplementedError(
                  "this compiled mpscpp3 extension predates conserved-sector "
                  "support -- rebuild it with 'python install.py "
                  "--itensor-version=3'")
          return
      qns = sorted((self.conserved_sector or {}).items())
      spins = self._site_spins()
      from .pyitensor.sites.siteset import LABELLED
      if spins is not None and any(k=="Sz" or k in LABELLED for k,_ in qns):
          # only for the charges of the spin: a sector of Nf alone is that
          # of spinless modes
          try: self._session.set_conserved_sector(qns,[int(s) for s in spins])
          except TypeError: # an extension built before spin labels
              raise NotImplementedError(
                  "this compiled mpscpp3 extension predates the Sz sectors of "
                  "spinful electrons on spinless modes -- rebuild it with "
                  "'python install.py --extension-only', or take "
                  "itensor_version=\"python\" or mode=\"ED\"") from None
      else: self._session.set_conserved_sector(qns)
      self._site_epoch = self._site_epoch + 1 # the session has other sites
      self._sector_on_session = bool(self.conserved_sector)
  def set_sector_penalty(self,lam=None):
      """Strength of the charge penalty the pure-Python backend adds to its
      variational solves while a conserved sector is set
      (itensor_version="python" only -- itensor_version=3 confines the
      calculation with genuinely block-sparse tensors and has no such
      knob). `None` restores the default, derived from the Hamiltonian's
      own coefficient scale.

      The penalty is lambda*sum_k (Q_k-q_k)^2, with lambda times 1 minus
      the projector for a charge modulo n, identically zero on the
      target sector, so this changes no converged number -- only how
      strongly an excursion out of the sector is suppressed on the way
      there. It exists because dense storage lets a truncating SVD leak
      ~1e-16 of amplitude across charge sectors, which a variational sweep
      then amplifies; see pyitensor/sector.py. Setting it to 0 disables
      confinement entirely and is only useful for demonstrating that.
      """
      if self.itensor_version!="python":
          raise NotImplementedError(
              "set_sector_penalty applies to itensor_version=\"python\" only "
              "(this chain uses %s): the other backends with sector support "
              "confine the calculation structurally instead."
              %repr(self.itensor_version))
      self._session.set_sector_penalty(lam)
  def promote_to_dense(self):
      """Leave conserved-sector mode while *keeping* the state computed in it.

      `set_conserved_sector()` with no arguments also switches the sector
      off, but it throws the ground state away along with everything else
      built on the sector's site set. This keeps it, converted exactly to
      its dense equivalent, so that the operations a sector forbids become
      available on a state that was nevertheless obtained inside one:

          fc.set_conserved_sector(Nf=6)   # solve at exactly 6 particles
          fc.gs_energy()
          fc.promote_to_dense()           # ... then leave the sector
          wf = fc.applyoperator(fc.C[3],fc.wf0)   # legal only now

      While a sector is set, every operator built on the chain must
      conserve it -- a bare `C` changes Nf, `Sx` changes Sz -- and that is
      enforced rather than merely discouraged, because ITensor's AutoMPO
      aborts the whole process over a flux-violating term instead of
      raising something catchable. After promoting, the same wavefunction
      lives on ordinary dense indices and all of it is legal again:
      applying `C`/`Cdag`, a pairing or transverse-field quench, a
      dynamical correlator of a charge-changing operator.

      The conversion is exact and involves no re-solve: a QN-conserving MPS
      is the same state as its dense counterpart, only stored block-sparsely
      (ITensor's own `removeQNs`, see `Chain::promote_to_dense` in
      mpscpp3/chain_session.h). What it costs is the block-sparsity speedup,
      which is gone from here on -- so promote after the expensive
      sector-confined part of the calculation, not before it. On
      itensor_version="python" the state was dense all along (see
      pyitensor/sector.py) and the conversion only relabels its site
      indices, so nothing is lost there; what promotion buys is the same on
      both backends -- the charge-changing operations the sector forbids.

      The Hamiltonian and the band-edge/iDMRG/VUMPS caches are dropped (they
      were built on the QN indices) and re-sent on the next call that needs
      them; the ground-state energy and wavefunction are kept, so a bare
      `gs_energy()` afterwards returns the sector's energy rather than
      re-solving unconstrained. Call `restart()` if an unconstrained
      re-solve is what you want. A solve that a later change asks for (maxm,
      reconverge=True, another backend) is unconstrained too, and warns when
      it leaves the sector: set the sector again to keep the state in it.

      The state kept is the DMRG one: mode="ED" answers in the full space
      from here on, since its object was restricted to the sector.

      Nothing happens if no sector is set. itensor_version=3, "python" and
      "julia_live" only, like `set_conserved_sector` itself.
      """
      if not self.conserved_sector: return # nothing to promote
      if self.itensor_version not in (3,"python","julia_live"):
          raise NotImplementedError(
              "promote_to_dense is implemented for itensor_version=3, "
              "\"python\" and \"julia_live\" only (this chain uses %s)."
              %repr(self.itensor_version))
      if self.itensor_version=="julia_live":
          if not getattr(self,"_sector_on_session",False):
              self.conserved_sector = None # never on the Julia sites
              self._drop_ED_obj()
              return
          pending = groundstate.pending_injection(self)
          current = groundstate.gs_is_current(self)
          supplied = groundstate.state_supplied(self)
          left = dict(self.conserved_sector)
          self.wf0 = self.promote_mps(self.wf0) # while still in the sector
          self.conserved_sector = None
          self._drop_ED_obj()
          self._apply_conserved_sector() # back on the dense site set
          self._session_ham_cache = None
          if self.wf0 is not None and (pending is not None or current):
              groundstate.mark_injected(self,self.wf0,
                      reconverge=(pending=="reconverge"),supplied=supplied)
              self._gs_promoted = (left,self.wf0) # what SECTOR refers to
          return
      if self._session is None:
          # No live session to promote: the sector was only ever recorded
          # on the Python object (_apply_conserved_sector is a no-op
          # without one), so clearing it here is the whole job.
          self.conserved_sector = None
          self._drop_ED_obj()
          return
      if not hasattr(self._session,"promote_to_dense"):
          raise NotImplementedError(
              "this compiled mpscpp3 extension predates conserved-sector "
              "promotion -- rebuild it with 'python install.py "
              "--itensor-version=3'")
      # read before the sector changes, since both key on it
      pending = groundstate.pending_injection(self)
      current = groundstate.gs_is_current(self)
      supplied = groundstate.state_supplied(self)
      left = dict(self.conserved_sector)
      self._session.promote_to_dense()
      self._gs_block_open = True # its next solve starts in that sector
      self._site_epoch = self._site_epoch + 1 # the session has other sites
      self.conserved_sector = None
      self._drop_ED_obj()
      self._sector_on_session = False # the session is on its dense sites
      # (mpsinterop._has_sector reads this, not conserved_sector)
      # The session dropped its Hamiltonian MPO along with the QN sites, so
      # the send-cache must not claim it is still there. (sector_key() would
      # already force a re-send on its own, since the sector changed -- this
      # keeps it true independently of that.)
      self._session_ham_cache = None
      # self.wf0 is a *separate* C++ MPS from the session's own (see
      # groundstate.gs_energy_single, which copies gs_wavefunction() out),
      # so promoting the session does not reach it.
      self.wf0 = self.promote_mps(self.wf0)
      # Keep the state the chain holds, as the docstring promises: re-mark
      # the promoted copy, so the next read takes it unswept with its own
      # energy on every backend. Without it the copy retired a pending
      # set_gs() mark (x lost, overlap 0.0000), and a state already taken
      # was re-swept on the dense sites, on "python" whenever the session
      # held no energy for it and on v3 always, since set_hamiltonian_mpo
      # clears the energy promote_to_dense carries (2026-09-24c audit,
      # findings 3 and 4). A pending set_initial_wf_guess() stays a guess.
      if self.wf0 is not None and (pending is not None or current):
          groundstate.mark_injected(self,self.wf0,
                  reconverge=(pending=="reconverge"),supplied=supplied)
          self._gs_promoted = (left,self.wf0) # what SECTOR refers to
      elif hasattr(self._session,"drop_promoted_gs"):
          # a setting changed since the solve: its energy answers no more
          self._session.drop_promoted_gs()
  def import_mps(self,wf,project=False):
      """The state wf as a state of this chain: wf may come from
      another backend (v3, "python" or julia_live), from another chain
      with the same sites, or from another storage (a conserved sector or
      dense sites). The result is on this chain's conserved sector when
      one is set and dense otherwise, with the norm wf has; wf itself is
      returned when it is already there. The conversion is exact, except
      that a state of dense storage enters a sector by its projection,
      compressed at the chain's cutoff (at most 1e-7/L per bond): it
      has to have a definite charge, and a weight outside the sector
      above 1e-6 of its norm squared raises ValueError, naming the weight,
      and project=True returns the part of wf in the sector instead. A
      state of a chain with another site list raises ValueError. Every
      method that takes a state converts it this way on its own
      (mpsinterop.py)."""
      from . import mpsinterop
      return mpsinterop.native(self,wf,project=project)
  def promote_mps(self,wf):
      """Convert one wavefunction from a conserved sector's QN-carrying site
      indices to this chain's dense ones, exactly -- the per-wavefunction
      counterpart of `promote_to_dense`, which only reaches the chain's own
      ground state. Any `MPS` obtained while the sector was set (an excited
      state, an `applyoperator` result, a state saved before promoting) needs
      this before it can be contracted against an operator built afterwards.
      Returns a new `MPS`; a no-op on one that is already dense."""
      if wf is None: return None
      if self.itensor_version=="julia_live":
          if getattr(wf,"jlmps",None) is None \
                  or not hasattr(self,"jlsites_dense"): return wf
          from .mpsjulialive import sector as jlsector
          out = wf.copy()
          out.jlmps = jlsector.promote(self,wf.jlmps)
          return out
      if self.itensor_version not in (3,"python") \
              or getattr(wf,"cpp_handle",None) is None:
          return wf
      if not hasattr(self._session,"promote_mps"):
          # Returning wf unconverted would hand back a handle still on the
          # sector's QN indices, whose next contraction aborts the process
          # from inside ITensor rather than raising -- say so instead.
          raise NotImplementedError(
              "this compiled mpscpp3 extension predates conserved-sector "
              "promotion -- rebuild it with 'python install.py "
              "--itensor-version=3'")
      out = wf.copy()
      out.cpp_handle = self._session.promote_mps(wf.cpp_handle)
      return out
  def _switch_backend(self,version):
      """Move this chain onto another DMRG backend, atomically.

      The three setup_*() methods below used to assign
      self.itensor_version and only then call initialize(). initialize()
      can raise -- Bosonic_Chain.initialize() refuses itensor_version=2
      for any local dimension other than 4 (bosonchain.py, where ITensor
      would otherwise abort the process), and sites.py::initialize's
      _apply_conserved_sector() refuses a backend with no quantum numbers
      -- and the chain was then left half-switched: the new
      itensor_version alongside the previous backend's self._session.
      Everything that keys on the session kept working off the stale one
      (gs_energy(mode="DMRG") still answered correctly), while everything
      keying on itensor_version diverged from it -- tevol_method's "TDVP
      only on itensor_version==3", and __deepcopy__'s
      cppext.get_backend(self.itensor_version).Chain(...), which would
      mint a session of the version the switch never actually reached.

      Everything initialize() writes is snapshotted, because any of it
      can be the part already written when the raise happens:
      sites.py::initialize assigns self._session and only *then* applies
      the conserved sector, which is where a backend with no quantum
      numbers is refused -- so a sector refusal leaves behind both the new
      session and a cleared _sector_on_session, the mirror image of the
      boson case, where nothing has been built yet.
      _reset_dmrg_state() (which discards the cached ground state) is
      likewise deferred until the switch has actually succeeded: a chain
      left on its old backend still has a valid wavefunction for it."""
      # The stored ground state goes along as the start of the new
      # backend's first solve (the author's pick of 2026-12-19): its site
      # arrays are read while the old session still holds the state
      # (mpsinterop.py)
      carry = self._state_to_carry()
      old = (self.itensor_version,getattr(self,"_session",None),
             getattr(self,"_sector_on_session",False))
      self.itensor_version = version
      # the previous backend's session is not the new one's. initialize()
      # builds none for julia_live, nor for a C++ version whose extension
      # is missing (mode.py falls back to ED there) or on a chain whose mode
      # is "ED", so it used to stay behind: setup_julia() left the python or
      # C++ Chain on the chain, and every reader that tests for a session
      # found one of a backend the chain no longer uses
      self._session = None
      self._sector_on_session = False
      try:
          self.initialize()
      except Exception:
          (self.itensor_version,self._session,
              self._sector_on_session) = old
          raise
      self._reset_dmrg_state()
      self._carry_state(carry)
  def _state_to_carry(self):
      """What a backend switch hands to the new backend: the site arrays
      of the stored state when it is current or pending, or None. A state
      that cannot leave its session (v2) is recorded as such, so that the
      switch says it was dropped."""
      from . import mpsinterop
      wf = getattr(self,"wf0",None)
      if wf is None or mpsinterop.kind(wf) is None: return None # none, or ED
      # an eigenvector of H - lambda*A can sit in another sector of H
      if groundstate.generalized_state(self): return None
      pending = groundstate.pending_injection(self)
      if pending is None and not groundstate.gs_is_current(self): return None
      try: arrays = mpsinterop.export_arrays(wf)
      except NotImplementedError: arrays = None # v2: no array bridge
      return arrays
  def _carry_state(self,carry):
      """Make the state _state_to_carry() read the start of the new
      backend's next ground-state solve, converted as import_mps() does
      (into the conserved sector when one is set): a warm start, the
      reconverge mark of set_initial_wf_guess(), so the next read sweeps
      from it and the answer is the new backend's own, with its own sweep
      check (the author's pick of 2026-12-19; a carried state taken
      unswept made a comparison of two solvers on one chain read the old
      backend's state twice). It does not count as the caller's state
      (supplied=False), so SECTOR does not refuse it. A state set with
      set_gs() before the switch is a start too; set_gs() after the switch
      reuses a state as it is. A target that cannot receive it (v2, a
      fallback to ED) drops it with a warning, and the next read solves
      from scratch."""
      if carry is None: return
      import warnings
      from . import mpsinterop
      arrays = carry
      why = None
      backend = mpsinterop._chain_backend(self)
      if arrays is None:
          why = "itensor_version=2 has no array bridge"
      elif backend not in (3,"python","julia_live"):
          why = ("the chain now answers by ED" if backend is None
                 else "itensor_version=2 has no array bridge")
      else:
          try:
              wf = mpsinterop.from_arrays(self,arrays,project=True)
              groundstate.mark_injected(self,wf,reconverge=True,
                                        supplied=False)
          except (NotImplementedError,ValueError) as e:
              why = str(e)
      if why is not None:
          warnings.warn("the stored ground state was not carried to "
                  "itensor_version=%r (%s); the next read solves again"
                  % (self.itensor_version,why),RuntimeWarning,stacklevel=4)
  def setup_julia(self):
      """Setup the Julia mode"""
      self._switch_backend("julia_live")
  def setup_cpp(self,version=DEFAULT_ITENSOR_VERSION):
      """Setup the C++ mode (version 2 = ITensor v2, 3 = ITensor v3)"""
      self._switch_backend(version)
  def setup_python(self):
      """Setup the pure-Python DMRG backend (pyitensor.chain.Chain, no
      compiler/pybind11 needed) -- see cppext.py."""
      self._switch_backend("python")
  def get_mode(self,**kwargs):
      """Resolve the effective calculation mode ("DMRG" or "ED") for this
      chain, see mode.py"""
      from .mode import get_mode
      return get_mode(self,**kwargs)
  def copy(self):
      """Return an independent copy of the chain that answers as this one
      does: the same Hamiltonian, settings and conserved sector, and the
      same state, solved, set by hand (set_gs(), set_initial_wf()) or
      promoted out of a sector. On the copy too, a change of a setting of
      the solver or of the Hamiltonian makes the next read solve again.
      itensor_version=2 cannot move a state to another session: its copy
      solves again, with a warning when the state was set by hand."""
      if self._session is None: return self._duplicate() # with the state
      out = self.clone()
      held = groundstate.held_state(self)
      if held is None: return out
      if self._moves_states(): groundstate.hold_state(out,held)
      elif held["supplied"]:
          import warnings
          warnings.warn("the state given with set_gs() or set_initial_wf() "
                  "is not kept in the copy of an itensor_version=%s chain, "
                  "which solves for its ground state"
                  %self.itensor_version,RuntimeWarning,stacklevel=2)
      return out
  def clone(self):
      """A copy of the chain without its ground state on v2, v3 and
      "python" (copy() keeps it), for a calculation with another
      Hamiltonian, sector or state. On julia_live a ground state that was
      solved goes along, and one that a solve of the copy would not give, set
      by hand or promoted out of a sector, does not."""
      out = self._duplicate()
      if (self.itensor_version=="julia_live"
              and (groundstate.state_supplied(out)
                   or groundstate.promoted_sector(out) is not None)):
          out.restart()
      return out
  def _duplicate(self):
      """copy.deepcopy(chain) with a label of its own"""
      from copy import deepcopy
      name = "dmrgpy_clone_"+str(np.random.randint(10000))
      out = deepcopy(self) # full copy of the object
      out.path = "/tmp/"+name # new path (label only, see sites.py::initialize)
      return out # return new object
  def set_hamiltonian(self,MO,restart=True): 
      """Set the Hamiltonian.

      `MO` is normally a MultiOperator (a symbolic sum of products of named
      site operators). It may instead be an already-built MPO -- a
      StaticOperator, as returned by `toMPO()` and closed under the MPO
      algebra that class exposes (`*` for MPO products, `+` for compressed
      MPO sums, scalar scaling). That route exists for operators that are
      cheap as an MPO and expensive as a term list: a total-spin penalty
      g*S^2_total is O(n^2) symbolic terms but only three squares of
      extensive one-body operators as MPOs, so

          Sx = sum(self.Sx) ; Sy = sum(self.Sy) ; Sz = sum(self.Sz)
          S2 = self.toMPO(Sx)*self.toMPO(Sx) + self.toMPO(Sy)*self.toMPO(Sy) \
               + self.toMPO(Sz)*self.toMPO(Sz)
          self.set_hamiltonian(self.toMPO(H) + g*S2)

      stays compact at any system size. itensor_version=3 takes the MPO as
      it is (Chain::set_hamiltonian_mpo), "julia_live" too, and "python"
      the terms of its recipe (StaticOperator.multioperator); v2 raises. It
      is a structural convenience rather than automatically a speedup --
      ITensor's toMPO already compresses a term list well (measured: 6.7x
      the terms cost 1.4x the sweep time on a spinful chain), so reach for
      it when the term list is awkward or quadratic, not on the assumption
      that term count drives the solve. An MPO of another chain with the
      same site list, or built before a change of backend or of conserved
      sector, is built again on this chain's sites.

      A number c, such as a sum over an empty list, is c times the identity.

      restart=False keeps the previous state as the warm start of the next
      solve and nothing else: the stored ground state, its energy, the
      cached excited-state and sector solves and the ED object all belong
      to the old Hamiltonian and are dropped, so every read solves again.
      It used to keep the stored state current, so gs_energy(), vev(),
      get_excited() and the direct KPM moments answered for the old
      Hamiltonian while the public correlator re-solved (-1.616025 against
      an exact -1.780099 on a 4-site chain, 2026-09-24c audit, finding 5).
      On v2/v3 the warm start is the session's own state, whose sweeps can
      stay in a block of a charge that H conserves (the old total Sz in a
      field sweep). On v3 and "python" the solve is compared with the other
      blocks and goes on from a lower one with a RuntimeWarning
      (groundstate.check_sector_blocks). julia_live, which has no session, sweeps from the stored
      state instead (groundstate.mark_warm_start())."""
      if multioperator.isnumber(MO): MO = multioperator.obj2MO(MO)
      # an MPO of another chain becomes one of this chain, or is refused
      # before anything changes
      MO = groundstate.own_operator(self,MO)
      if restart: self.restart() # restar the calculation
      else:
          mark = getattr(self,"_gs_injected",None)
          copied = (mark is not None and len(mark)>3
                    and mark[1] is self.wf0) # groundstate.hold_state()
          if copied and self.itensor_version=="python":
              # as on the chain it is a copy of, whose session drops its
              # state when the terms change
              self._gs_injected = None
          elif copied or groundstate.pending_injection(self)=="skip":
              # a state that no read has taken yet belongs to the old
              # Hamiltonian too: it is a start now and not the answer
              groundstate.mark_injected(self,self.wf0,reconverge=True,
                                        supplied=False)
              if copied: # still no start that the caller gave
                  self._gs_injected += (dict(mark[3],key=None,left=None),)
              self.skip_dmrg_gs = False
          groundstate.mark_warm_start(self) # the julia_live warm start
          self._gs_block_open = True # its block is that of the old H
          self.computed_gs = False
          self.has_ED_obj = False
          if getattr(self,"pychain_object",None) is not None:
              self.pychain_object = None # get_pychain's cache
          self._gs_supplied = False
          self._dcex_excited_cache = None
          self._sector_states_cache = None
          self._kpm_window_cache = None
          self._n_gs_manifold = None
      self.hamiltonian = MO
      self.use_ampo_hamiltonian = True # use ampo Hamiltonian
      # the chain no longer knows a single-particle basis of its modes;
      # Fermionic_Chain.set_gaussian_basis sets one after this call
      self.gaussian_basis = None
      self.site_hamiltonian = None
  def get_heff(self,**kwargs):
      """Return the couplings of an effective Hamiltonian, one per operator
      in `operators=`, fitted in the `n` lowest eigenstates.

      With `projector=` (for instance
      effectivehamiltonian.single_occupancy_projector(self) for the spin
      operators of a Hubbard chain) the eigenstates are projected on that
      model space and Lowdin orthonormalized (des Cloizeaux), and the fit
      reproduces the low-energy spectrum. Without it, the operators are
      fitted inside the span of the eigenstates; see
      effectivehamiltonian.py's module docstring."""
      return effectivehamiltonian.get_effective_hamiltonian_coefficients(self,
              **kwargs)
  def bandwidth(self,h,**kwargs):
      """Compute the bandwidth of an Hermitian operator"""
      from .edtk.edchain import EDOperator
      if isinstance(h,EDOperator):
          return -h.lowest_eigenvalue()-(-h).lowest_eigenvalue()
      mbc = self.clone() # clone the object
      mbc.set_hamiltonian(h) ; e0 = mbc.gs_energy(**kwargs)
      mbc.set_hamiltonian(-h) ; e1 = mbc.gs_energy(**kwargs)
      return -e0 -e1
  def lowest_eigenvalue(self,X,**kwargs):
      """Given an operator X, return its smallest eigenvalue"""
      from .edtk.edchain import EDOperator
      if isinstance(X,EDOperator): return X.lowest_eigenvalue()
      mbc = self.clone() # clone the object
      mbc.set_hamiltonian(X) 
      return mbc.gs_energy(**kwargs)
  def restart(self):
      """Restart the calculation"""
      self.computed_gs = False
      self.gs_from_file = False
      self.has_ED_obj = False # restart ED obj
      if getattr(self,"pychain_object",None) is not None:
          self.pychain_object = None # pychainwrapper.get_pychain's cache
      self.skip_dmrg_gs = False
      self.wf0 = None # initial file for GS
      self.gs_certificate = None # ...and the sweep check of its solve
      self.generalized_certificate = None # that of gs_energy_generalized
      self._gs_supplied = False # the chain's state is no longer the caller's
      self._gs_block_open = False
      self._dcex_excited_cache = None # invalidate cached excited states
          # (dcex.py), tied to the ground state being replaced above
      self._kpm_window_cache = None # kpmsector.py's target windows
      self._julia_band_edges = None # mpsjulialive band_edge's cache
      self._sector_states_cache = None # same, for sectordc.py's cached
          # per-sector solves (which hold a whole clone chain alive, so
          # dropping them here also releases that session)
      self._n_gs_manifold = None # kondomethod._task_manifold's members
      self._session_ham_cache = None # invalidate groundstate.py's
          # Hamiltonian-send cache so the next gs_energy() re-sends the
          # Hamiltonian (clearing the session's energy/band-edge caches)
          # even when the terms are unchanged -- restart() promises a
          # genuinely cold recalculation
      # ...and that includes the start of the next solve: the v2/v3 session
      # kept its own MPS and swept from it, so a chain reused across
      # set_hamiltonian() stayed in the total-Sz sector of the previous
      # Hamiltonian's state whenever every term conserves Sz (a field sweep
      # on a Kondo chain, 5 of 12 runs on v3). "python" already dropped its
      # state when the terms changed; julia_live has no session.
      session = getattr(self,"_session",None)
      if session is not None and hasattr(session,"clear_wavefunction"):
          session.clear_wavefunction()
  def is_hermitian(self,H):
      """Check if an operator is Hermitian.

      Cached by H's own identity (not by value -- MultiOperator terms are
      never mutated in place, see multioperator.py's copy() docstring, so
      identity is a safe proxy for "unchanged"): gs_energy() calls this
      unconditionally on every invocation, so a parameter sweep or
      best_gs()'s repeated gs_energy() calls against the same
      self.hamiltonian would otherwise re-pay the (still nontrivial even
      after mpsalgebra.is_hermitian's own bond-dimension fix) witness
      check on every single call. Only the most recently checked H is
      cached -- callers here always check either self.hamiltonian
      (unchanged across such repeated calls) or a fresh clone's H
      (bandwidth(), lowest_eigenvalue(), each a different object with no
      repeat to benefit from anyway), so a one-entry cache captures the
      case that matters without the bookkeeping of an unbounded one."""
      if H is None:
          # every DMRG reader probes self.hamiltonian here first, so this is
          # where a chain with none is refused, by name, rather than with
          # "'NoneType' object has no attribute 'get_dagger'" from
          # mpsalgebra (2026-09-25b hole hunt, finding 6)
          groundstate.require_hamiltonian(self)
          raise TypeError("is_hermitian() needs an operator, got None")
      from .edtk.edchain import EDOperator
      if isinstance(H,EDOperator): return H.is_hermitian()
      from .multioperatortk.staticoperator import StaticOperator
      if isinstance(H,StaticOperator) and H is self.hamiltonian:
          H = groundstate.own_hamiltonian(self)
      cache = getattr(self,'_is_hermitian_cache',None)
      # the probe draws its state from the conserved sector, so its verdict
      # holds there only: i*Sz_tot is zero at Sz=0 and not at Sz=2
      sector = tuple(sorted((self.conserved_sector or {}).items()))
      if cache is not None and cache[0] is H and cache[2]==sector:
          return cache[1]
      from .mpsalgebra import is_hermitian
      if isinstance(H,StaticOperator) and H.proven_hermitian(): out = True
      else: out = is_hermitian(self,H)
      self._is_hermitian_cache = (H,out,sector)
      return out
  def vev_MB(self,MO,**kwargs):
      """
      Compute a vacuum expectation value, as vev()
      """
      return self.vev(MO,**kwargs)
  def get_gs_degeneracy(self,**kwargs):
      """Return the degeneracy of the ground state, the number of levels
      within a window of E0, read from the lowest levels of get_excited()
      (degeneracy.gs_degeneracy_simple). It is a float, close to an
      integer when the levels are well separated.

      tol: the window, relative to the energy scale per site of H
          (default 1e-3); on DMRG it is widened to the accuracy of the
          levels.
      nmax: the most levels the search asks for (default 32); the search
          doubles its request while every level found is in the window,
          and warns naming nmax when it reaches it.
      dmode: "real" (default) compares the real parts of the levels,
          "complex" their distance in the complex plane (non-Hermitian H).
      mode: "DMRG" or "ED"."""
      from . import degeneracy
      return degeneracy.gs_degeneracy(self,**kwargs)
  def vev(self,MO,mode="DMRG",**kwargs):
      """Compute the vacuum expectation value <GS|MO|GS> of an operator,
      dispatching between DMRG and ED. An explicit ED state wf= is read
      by the ED reader whatever the chain's mode, as the MPS algebra
      takes the backend from the state (mpsalgebra.wavefunction_mode); it
      used to reach the DMRG reader and raise AttributeError (2026-12-06
      hole hunt, left open)."""
      from .edtk.edchain import State
      if isinstance(kwargs.get("wf",None),State): mode = "ED"
      from .multioperatortk.staticoperator import symbolic
      MO = symbolic(MO) # an operator of toMPO() is read as its terms
      mode = self.get_mode(mode=mode) # overwrite mode
      if mode=="DMRG":
          if self.itensor_version in (2,3,"python"): # C++ or pure-Python version
              return vev.vev(self,MO,**kwargs)
          elif self.itensor_version=="julia_live": # julia live version
              from .mpsjulialive.vev import vev as vevjl
              return vevjl(self,MO,**kwargs)
          else: raise RuntimeError("vev: unknown itensor_version %r" % self.itensor_version)
      elif mode=="ED":
          ed = self._ed_reader() # refuses a chain with no Hamiltonian
          MOf = self.toMPO(MO,mode="ED") # fast operator
          return ed.vev(MOf,**kwargs) # ED object
      else: raise RuntimeError("vev: unknown mode %r" % mode)
  def metts_vev(self,MO,T,**kwargs):
      """Finite-temperature <MO> via METTS sampling (White & Stoudenmire,
      arXiv:1002.1305) -- see vevtk/mettsvev.py. Implemented for
      itensor_version='python', 3 and 'julia_live' (not 2, which has no
      TDVP). A collapse basis whose samples cannot leave a symmetry sector
      of H is refused (vevtk/mettsvev.py's _check_basis). MO may
      also be a list/tuple of MultiOperators, measured together on one
      shared METTS sample chain (returns a list of (mean,stderr) pairs
      instead of a single pair) -- much cheaper than one metts_vev call
      per operator.

      nsamples, nwarmup: the samples measured and the ones discarded
          before (default 200 and 20).
      basis_ops: the collapse bases, alternated between samples (default
          ("Sz", "Sx")).
      itime: how each sample is evolved to beta/2, "tdvp" (steps of
          dbeta_half_step, default 0.05 over the largest coefficient of
          H), "implicit" (implicit steps on a
          logarithmic grid) or None (default), whichever needs fewer
          steps.
      itime_options: a dict of the keywords of evolve_imaginary_time()
          for the implicit steps (nsteps, default 8 here, tau0, order,
          shift, nsweeps, tol, krylov, maxiter).
      njobs: the number of independent Markov chains run in parallel
          worker processes and pooled (default 1); itensor_version=
          "python" only, and each chain repeats the warmup."""
      from .vevtk.mettsvev import metts_vev as _metts_vev
      return _metts_vev(self,MO,T,**kwargs)
  def metts_dynamical_correlator(self,name,T,**kwargs):
      """Real-time finite-temperature dynamical correlator
      C_AB(t) = <A(t)B>_T via dynamical METTS sampling (Wang, McClarty,
      Dankova, Honecker & Wietek, arXiv:2405.18484, Sec. II) -- see
      vevtk/mettsdynamicalcorrelator.py. Implemented for
      itensor_version='python', 3 and 'julia_live' (not 2, which has no
      TDVP), with the same collapse basis check as metts_vev. Validate
      against self.get_dynamical_correlator(mode="ED", submode="ED", T=T,
      name=name) (edtk/dynamics.py's dynamical_correlator_finite_T), the
      exact Lehmann-sum reference for small systems."""
      from .vevtk.mettsdynamicalcorrelator import metts_dynamical_correlator as _mdc
      return _mdc(self,name,T,**kwargs)
  def test_ED(self):
      """Test the ED object"""
      self.get_ED_obj().test()
  def toMPO(self,H,**kwargs):
      """Transport an operator into a matrix-product operator"""
      return mpsalgebra.toMPO(self,H,**kwargs)
  def excited_vev_MB(self,MO,n=2,mode="DMRG"):
      """<n|MO|n> for each of the n lowest eigenstates, one entry per
      state as get_excited_states() returns them. It used to return the
      ground-state vev whatever n was, on both modes (2026-10-23 hole
      hunt, finding 2)."""
      (es,wfs) = self.get_excited_states(mode=mode,n=n)
      # the sandwich, contracted without compression as vev() does:
      # MO|n> truncated to maxm loses the part that <n| sees
      return np.array([wf.aMb(MO,wf)/wf.dot(wf) for wf in wfs])
  def excited_vev(self,MO,**kwargs):
      """Compute a vacuum expectation value using excited states"""
      return self.excited_vev_MB(MO,**kwargs)
  def generate_bilinear(self,fun,A,B):
      """The Hermitian part of sum_ij f(i,j) A_i B_j. The couplings fun
      are a function f(i,j) or a len(A) x len(B) matrix."""
      fun = funtk.obj2fun(fun,shape=(len(A),len(B))) # set function
      # Index by len(A)/len(B), not self.ns: for chain classes whose
      # per-site operator lists are indexed by logical location rather
      # than physical site (e.g. Spinful_Fermionic_Chain,
      # Mixed_Spin_Fermion_Chain), len(A)/len(B) < self.ns, and indexing
      # up to self.ns would raise IndexError. For every chain whose
      # lists are physical-site-indexed already, len(A)==len(B)==self.ns,
      # so this is unchanged there.
      h = multioperator.msum(fun(i,j)*A[i]*B[j]
              for i in range(len(A)) for j in range(len(B)))
      return 0.5*(h + h.get_dagger()) # Hermitian
  def get_dagger(self,m):
      """Return the Hermitian conjugate of an operator"""
      return m.get_dagger() # dummy method
  def overlap(self,wf1,wf2,**kwargs):
      """Compute the overlap"""
      return mpsalgebra.overlap(self,wf1,wf2,**kwargs)
  def aMb(self,wf1,M,wf2,**kwargs):
      """Compute the overlap <a|M|b>"""
      return mpsalgebra.overlap_aMb(self,wf1,M,wf2,**kwargs)
  def operator_norm(self,op,**kwargs):
      """Estimate the norm of an operator"""
      return mpsalgebra.operator_norm(self,op,**kwargs)
  def is_zero_operator(self,op,tol=1e-20,**kwargs):
      """Check if this is the zero operator.

      Decided on op/cmax, cmax the largest raw coefficient of op, the
      rescaling mpsalgebra.is_hermitian has made since the 2026-09-24c
      audit (finding 12): whether an operator vanishes does not depend on
      its units. This used to be operator_norm(op)<1e-4, absolute on a
      squared norm, and it is what decided A^dagger == B for
      cvm_solver="variational", so any pair of operators below about
      1e-2 in size passed as adjoint and the solver answered for another
      pair (2026-09-25b audit, finding 16). A MultiOperator whose canonical
      form is empty is zero without a witness; otherwise
      operator_norm(op/cmax), the mean of ||(op/cmax)|psi>||^2 over
      random states, is compared with tol, which resolves a nonzero part
      down to about 1e-10 of the largest coefficient. The zero operator
      (no terms, or every coefficient zero) returns True."""
      from .multioperator import MultiOperator
      from .multioperatortk.staticoperator import symbolic
      if multioperator.isnumber(op): return bool(op==0)
      op = symbolic(op) # the terms of an MPO
      from .edtk.edchain import EDOperator
      if isinstance(op,EDOperator): return op.is_zero()
      if not isinstance(op,MultiOperator): # e.g. an already built operator
          return self.operator_norm(op,**kwargs)<1e-4 # legacy, no terms to scale by
      cmax = max([abs(t[0]) for t in op.op]+[0.])
      if cmax==0.: return True # the zero operator
      op = op*(1./cmax)
      if kwargs.get("simplify",True):
          op = op.simplify()
          # zero term by term: simplify() leaves one term of coefficient 0
          if all(t[0]==0 for t in op.op): return True
          kwargs["simplify"] = False # done here already
      return self.operator_norm(op,**kwargs)<=tol
  def exponential(self,h,wf,**kwargs):
      """Compute the overlap"""
      return mpsalgebra.exponential(self,h,wf,**kwargs)
  def applyoperator(self,A,wf,mode=None):
      """Apply an operator"""
      return mpsalgebra.applyoperator(self,A,wf,mode=mode)
  def applyinverse(self,A,wf,**kwargs):
      """A^-1|wf>, the solution x of A x = wf (mpsalgebra.applyinverse).

      delta: the relative residual ||A x - wf||/||wf|| at which the solve
          stops (default cvm_tol).
      maxn: the largest number of BiCGSTAB iterations (default cvm_nit);
          the sweeps do not use it.
      mode: "DMRG" or "ED", by default the backend wf lives on.

      Two chain settings choose the solver on DMRG:
      inverse_solver: None (the default) takes two-site sweeps on
          itensor_version="python" and "julia_live" without a conserved
          sector when A is not proven Hermitian, such as the resolvent z-H
          off the real axis, and BiCGSTAB otherwise; "bicgstab" or "sweep"
          forces one ("sweep" on itensor_version=3, "python" and, without
          a conserved sector, "julia_live"). The sweeps warn when
          the residual stays above delta, as it can for an A with
          eigenvalues of both signs.
      inverse_nsweeps: the largest number of sweeps of "sweep" (default
          10); the sweeps stop earlier once the residual is below delta."""
      return mpsalgebra.applyinverse(self,A,wf,**kwargs)
  def summps(self,wf1,wf2,mode=None):
      """|wf1> + |wf2>, truncated at the chain's maxm and cutoff"""
      return mpsalgebra.summps(self,wf1,wf2,mode=mode)
  def mps_sum(self,states,coefs=None,tol=None):
      """The sum sum_a coefs[a] |states[a]> kept as a list of pairs and
      never contracted (mpssum.MPSSum): overlaps and matrix elements come
      from the pairs of states, so nothing is truncated to maxm, and
      contract() gives the one MPS. coefs defaults to all ones; tol is the
      relative tolerance of its norm and expectation values (default
      mpssum.TOL = 1e-8): above it they switch to the exact sum of the
      states and warn. norm(), expectation(), overlap() and
      matrix_element() of the sum take info=True to also return a dict
      with the error estimate and the fallback taken."""
      from . import mpssum
      states = list(states)
      if coefs is None: coefs = np.ones(len(states))
      return mpssum.MPSBasis(self,states).sum(coefs,tol=tol)
  def scale_mps(self,x,wf,**kwargs):
      """Multiply an MPS by a number (see mpsalgebra.scale_mps)"""
      return mpsalgebra.scale_mps(self,wf,x,**kwargs)
  def evolve_imaginary_time(self,wf,tau,**kwargs):
      """The normalized state e^{-tau H}|wf>, by implicit steps on a
      logarithmic time grid (arXiv:2606.02930, imaginarytime.py).

      nsteps: steps per panel (default 4). The default order is converged
          with it; with order=2 the error falls as 1/nsteps^2.
      tau0: end of the first panel (default 0.01 over the largest
          coefficient of H); the smallest step is tau0/nsteps.
      order: 2s for the s-stage Gauss-Legendre rule, s linear solves per
          step (default 8), and 2 for the implicit trapezoid rule.
      shift: "ground" (default, the ground-state energy, or the lowest
          level the state shows when the start has no weight on the
          ground state, A-stable),
          "energy" (the running energy of the state) or a number, which
          must be the ground-state energy too: a shift m below it stops
          the projection once the steps exceed about 1/m.
      nsweeps, tol, krylov, maxiter: sweeps per linear solve, and the
          local GMRES tolerance, restart length and matrix-vector cap.
      mode: "DMRG" (itensor_version=3, "python" or "julia_live") or
          "ED".

      For a non-Hermitian H on DMRG (3 and "python") the steps are those of
      exponential(), so only nsteps and tau0, which set the grid, are used,
      and the cost grows as tau."""
      from . import imaginarytime
      return imaginarytime.evolve(self,wf,tau,**kwargs)[2]
  def evolve_imaginary_time_and_measure(self,operators,wf,tau,**kwargs):
      """(taus, values): the logarithmic grid times and the expectation
      values of the operators (one or a list) in the normalized
      e^{-tau H}|wf> at each of them. Keywords as in
      evolve_imaginary_time."""
      from . import imaginarytime
      single = not isinstance(operators,(list,tuple))
      ops = [operators] if single else list(operators)
      taus,vals,_ = imaginarytime.evolve(self,wf,tau,operators=ops,**kwargs)
      return (taus,vals[:,0]) if single else (taus,vals)
  def save_state(self,wf,name):
      """Write the wavefunction wf of this chain to the file `name` (.npz
      is added when missing) and return the file name. An MPS is written
      as its site tensors and an ED state as its vector, with the norm
      they have (statefile.py)."""
      from . import statefile
      return statefile.save_state(wf,name,chain=self)
  def load_state(self,name):
      """The wavefunction of the file `name`, written by save_state() or
      wf.save(), as a state of this chain, norm included. Nothing on the
      chain changes: set_gs(wf) or gs_energy(wf0=wf) make it the chain's
      state. An MPS loads on any of itensor_version=3, "python" and
      "julia_live", on a chain with the same sites; on a chain with a
      conserved sector it loads as a dense state, which set_gs() takes
      into the sector (statefile.py)."""
      from . import statefile
      return statefile.load_state(self,name)
  def hadamard_product(self,*wfs,**kwargs):
      """Elementwise product of states in the computational basis
      (mpsalgebratk/hadamard.py)"""
      return mpsalgebra.hadamard_product(self,*wfs,**kwargs)
  def elementwise_map(self,wf,func,**kwargs):
      """State with amplitudes func(psi(s)) in the computational basis
      (mpsalgebratk/hadamard.py)"""
      return mpsalgebra.elementwise_map(self,wf,func,**kwargs)
  def get_participation_entropy(self,wf=None,q=2,**kwargs):
      """Renyi participation entropy in the computational basis
      (mpsalgebratk/hadamard.py)"""
      return mpsalgebra.participation_entropy(self,wf=wf,q=q,**kwargs)
  def trace(self,A,**kwargs):
      """Compute the trace of an operator"""
      return mpsalgebra.trace(self,A,**kwargs)
  def get_logdimension(self):
      """The logarithm of the dimension of the full Hilbert space, a
      conserved sector not counted"""
      def dimension(code): # of a site, from its type code
          code = int(code)
          if code<0: return 1-code # a parafermion, Z2, Z3 or Z4
          if code>100: return code-100 # a boson of code-100 levels
          return {0:2,1:4}.get(code,code) # fermions, or a spin (2S+1)
      return np.sum(np.log([dimension(s) for s in self.sites]))
  def inverse_trace(self,A,**kwargs):
      """The trace of the inverse of an operator over the dimension of the
      space (mpsalgebratk/trace.py)"""
      return mpsalgebra.inverse_trace(self,A,**kwargs)
  def run(self,**kwargs):
      """Run the calculation, dispatching through mode.py"""
      from .mode import run
      return run(self,**kwargs)
  def get_bond_entropy(self,wf=None,i=0,j=1,T=0.,mode="DMRG"):
      """Return the entanglement entropy at the bond of the adjacent sites i
      and j, in the state wf (default the ground state). With T>0 it is the
      entropy of all the sites left of the bond in the thermal state"""
      return entropy.bond_entropy(self,wf,i,j,T=T,mode=mode)
  def get_site_entropy(self,wf=None,b=0,T=0.,mode="DMRG"):
      """Return the entanglement entropy of a site, or of all the sites of a
      list b together, in the state wf (default the ground state), or its
      entropy in the thermal state with T>0"""
      return entropy.site_entropy(self,wf,b,T=T,mode=mode)
  def get_mutual_information(self,wf=None,i=0,j=1,T=0.,mode="DMRG"):
      """Return the mutual information of two sites, or of two lists of
      sites, in the state wf (default the ground state), or in the thermal
      state with T>0"""
      return entropy.mutual_information(self,wf,i,j,T=T,mode=mode)
  def get_pair_entropy(self,wf=None,i=0,j=1,T=0.,mode="DMRG"):
      """Return the entanglement entropy of two sites with the
      rest of the system in the state wf (default the ground state), or
      their entropy in the thermal state with T>0"""
      return entropy.pair_entropy(self,wf,i,j,T=T,mode=mode)
  def get_correlation_matrix(self,**kwargs):
      """Return the correlation matrix C_ij = <X_i^dagger X_j>, X the
      chain's C by default.

      operators: the list X_i (default the chain's C).
      basis: "electron" (default) or "Nambu", which adds the Cdag.
      wf: the state (default the ground state).
      T: the temperature (default 0). T>0 is the exact trace on ED, and
          with mode="DMRG" the average of the purified state.
      dmmode: how C_ij is computed, "fast", "full", "explicit" or
          "simple". The default (None) chooses the fastest one for the
          state and the operators. "full" computes the matrix of the
          chain's own C only, in one sweep; "explicit" builds each
          product X_i^dagger X_j and works on every backend and in a
          conserved sector; "fast" and "simple" apply each operator to
          the state, which a conserved sector refuses."""
      return entanglement.get_correlation_matrix(self,**kwargs)
  def get_correlation_eigenvalues(self,**kwargs):
      """Return the eigenvalues of the correlation matrix"""
      return entanglement.get_correlation_eigenvalues(self,**kwargs)
  def get_correlation_entropy(self,**kwargs):
      """Return the entanglement entropy computed from the correlation
      matrix"""
      return entanglement.get_correlation_entropy(self,**kwargs)
  def get_correlated_orbitals(self,**kwargs):
      """Return the correlated orbitals"""
      return entanglement.get_correlated_orbitals(self,**kwargs)
  def get_correlated_density(self,**kwargs):
      """Return the correlated density"""
      return entanglement.get_correlated_density(self,**kwargs)
  def get_dynamical_correlator_MB(self,**kwargs):
      """Return a dynamical correlator, computed with DMRG"""
      # The submodes take i=0, j=0 as defaults and cannot tell "not
      # passed" from "passed 0", so i=/j= next to a pair are refused here,
      # where the keywords are still visible, as on the public route. With
      # no name= a submode takes its own string default ("XX" on CVM), on
      # which i=/j= do act, so only a pair that was passed is checked
      if kwargs.get("name") is not None:
          _refuse_sites_next_to_a_pair(kwargs["name"],kwargs.get("i"),
                                       kwargs.get("j"))
      return dynamics.get_dynamical_correlator(self,**kwargs)
  def get_dynamical_correlator(self,mode="DMRG",name=None,i=None,j=None,
                               **kwargs):
      """Return a dynamical correlator, dispatching between DMRG and ED.

      name may also be a list of pairs [(A,B),(C,D),...] or of strings: the
      correlators then have the shape (number of frequencies, number of
      pairs). delta may be an array with one broadening per frequency of es.

      name is either a string ("ZZ", "cdc", ...), for which i and j are
      the two sites (both 0 when not given), or an explicit operator pair
      (A,B), which already names its sites; i= or j= next to a pair
      raises TypeError. The strings are two letters of X, Y, Z, + and -
      for the spin operators ("XX", "YY", "ZZ", "+-" for S+_i and S-_j,
      ...), and "cdc", "ccd", "cc" and "densitydensity" for the fermion
      operators C, Cdag and N of the chain. The pair may also be
      operators already built with toMPO(A): the DMRG submodes "EX",
      "CVM" and "ROOTN" apply them as they are, so that a scan does not
      build them again, and the others build them from their terms.
      mode="ED" takes toMPO(A, mode="ED") too.

      Three chain settings extrapolate the KPM moments (submode="KPM" on
      DMRG and ED, and get_distribution() on DMRG; real moments only):
      kpm_extrapolate: True computes the moments for a broadening
          kpm_extrapolate_factor*delta, so that fewer moments are
          computed, and continues the series to the moment count of delta with an autoregressive
          fit (needs statsmodels). Default False.
      kpm_extrapolate_factor: the ratio of moments predicted to moments
          computed (default 2).
      kpm_extrapolate_mode: how the moments are rescaled before the fit:
          "plain" (as they are, the default), "1/n" (times n+1) or
          "power" (divided by a power law fitted to them).

      T: the temperature (default 0). At T>0 the correlator is the thermal
      average, in a conserved sector the one over its states: on DMRG
      with the purified state (thermalmps.py, submodes "KPM", "TD", "TDZ",
      "CVM", "CVM_explicit", "CVMimag", "ROOTN" and "TASK"), on ED with all
      the states (edtk/thermaldynamics.py), as the exact sum (submode="ED",
      the default, and the resolvent names) or with the kernel of "KPM",
      "TD", "TDZ" or "ROOTN". "EX" takes the nex lowest states on both.

      manifold: True averages over a degenerate ground level, with the same
      weight for each member of get_gs_manifold(), on every submode but
      "SECTOR" (dynamicstk/groundlevel.py). The default (False) measures the
      state of the chain.

      dex: the average runs over all the states with an excitation energy
      below dex, with equal weights, each measured from its own energy, on
      the same submodes. The default is the state of the chain, and 1e-5 on
      mode="ED", submode="ED". It has no effect on a state given by hand."""
      if kwargs.get("es") is not None and np.ndim(kwargs["es"])==0:
          kwargs["es"] = np.array([kwargs["es"]]) # one frequency
      if dynamics.is_list_of_pairs(name) or np.ndim(kwargs.get("delta"))>0:
          return dynamics.several_correlators(self,name,mode=mode,i=i,j=j,
                                              **kwargs)
      from . import kpmwindow
      kpmwindow.clear_certificate(self) # never the one of an older call
      mode = self.get_mode(mode=mode) # overwrite mode
      # Resolve name= here, once, for every submode and both solvers. The
      # documented string form ("ZZ", "cdc", ... together with i=/j=) used
      # to be understood only by the TD/CVM/TDZ submodes under mode="DMRG"
      # -- the ones that happened to call str2MO themselves -- while the
      # default submode="KPM", submode="EX" and every mode="ED" path
      # crashed on it several frames deep. This chain object is also the
      # only thing that *can* resolve it: an EDchain has no Sx/Sz/C
      # attributes of its own.
      _refuse_sites_next_to_a_pair(name,i,j)
      if name is not None:
          name = operatornames.str2MO(self,name,i=0 if i is None else i,
                                      j=0 if j is None else j)
          kwargs["name"] = name
      T = kwargs.get("T",0.)
      if name is not None and (T>0. or kwargs.get("submode")=="SECTOR"
                               or getattr(self,"conserved_sector",None)):
          # the charge of an operator is read off its terms, and an MPO of
          # toMPO() has them in its recipe
          from .multioperatortk.staticoperator import symbolic
          name = kwargs["name"] = [symbolic(x) for x in name]
      if not T>=0.:
          raise ValueError("get_dynamical_correlator: T must be >= 0, got "
                           "T=%r" % (T,))
      if T==0.: kwargs.pop("T",None)
      elif kwargs.pop("wf0",None) is not None: raise ValueError(
          "get_dynamical_correlator: give a state wf0 or a temperature T")
      from .nonhermitian.dynamics import resolvent_route
      kwargs = resolvent_route(self,mode,kwargs) # of a non-Hermitian H
      if kwargs.pop("manifold",False):
          if T>0.: raise ValueError("get_dynamical_correlator: manifold=True "
                  "is the average at T=0; leave it out with T>0")
          from .dynamicstk import groundlevel
          if kwargs.get("dex") is not None: raise ValueError(
              "get_dynamical_correlator: manifold=True averages over the "
              "ground level and dex= over the states below it; give one")
          return groundlevel.dynamical_correlator(self,mode=mode,**kwargs)
      if kwargs.get("dex") is None: kwargs.pop("dex",None)
      # submode="ED" of ED reads dex= itself, off the full spectrum, for a
      # Hermitian H
      if T==0. and not (mode=="ED" and kwargs.get("submode")=="ED" and (
              "dex" not in kwargs or self.is_hermitian(self.hamiltonian))):
          dex = kwargs.pop("dex",None)
          # a state given by hand is the one measured, as submode="ED" does
          given = kwargs.get("wf0") is not None or (
                  self._ed_reader().state_given() if mode=="ED"
                  else groundstate.state_supplied(self))
          if dex is not None and not given:
              from .dynamicstk import groundlevel
              return groundlevel.dynamical_correlator(self,mode=mode,dex=dex,
                                                      **kwargs)
      if T==0.: pass
      elif mode=="DMRG":
          from . import thermalmps
          return thermalmps.thermal_correlator(self,**kwargs)
      else: kwargs.setdefault("submode","ED") # the exact sum
      if T>0. and name is not None:
          from . import sectorpair
          if sectorpair.changes_charge(self,name):
              return sectorpair.thermal_ed(self,**kwargs)
      # KPM in a conserved sector for a pair that changes the charge
      # (C/Cdag at fixed Nf, S+/S- or Sx at fixed Sz): one route for DMRG
      # and ED, kpmsector.py. A pair that keeps the charge goes on below.
      if name is not None and kwargs.get("submode","KPM")=="KPM":
          from . import kpmsector
          chans = kpmsector.channels(self,name)
          if chans is not None:
              kw = {k:v for k,v in kwargs.items()
                    if k not in ("name","submode")}
              return kpmsector.dynamical_correlator(self,mode,name,chans,
                                                    **kw)
      # the other submodes, on the same state without the sector
      from . import sectorpair
      submode = kwargs.get("submode","KPM")
      if (submode not in sectorpair.OWN_ROUTE
              and sectorpair.changes_charge(self,name)) \
              or sectorpair.dense_resolvent(self,mode,submode,name):
          return sectorpair.correlator(self,mode,**kwargs)
      if mode=="DMRG":
          return dynamics.get_dynamical_correlator(self,**kwargs)
      elif mode=="ED":
          if submode=="SECTOR" and T==0.:
              from . import sectordc # on a copy whose sectors ED solves
              kwargs.pop("submode")
              return sectordc.dynamical_correlator(
                      sectordc.on_mode(self,{"mode":mode}),**kwargs)
          if kwargs.get("submode")=="maxent" and T==0. \
                  and self.is_hermitian(self.hamiltonian):
              from . import distribution # the moments of the ED state
              kwargs.pop("submode")
              return distribution.dynamical_correlator_positive_defined(self,
                      mode="ED",**kwargs)
          # kpm_n_scale and kpm_energy_truncate are checked on the ED side,
          # in edtk/dynamics.py::get_dynamical_correlator, on the Hermitian
          # KPM branch that reads them (the non-Hermitian KPM reads
          # neither) and before any ground-state work, the counterpart of
          # kpmdmrg.dynamical_correlator_moments on the DMRG side
          return self._ed_kpm_reader().get_dynamical_correlator(**kwargs)
  def get_spectral_function(self,*args,**kwargs):
      """Single-particle spectral function A_ij(w) of a fermionic chain,
      assembled from the eigenstates of the N+1 and N-1 particle-number
      sectors (see sectordc.py). Frequencies are measured from the
      chemical potential by default. On v3, "python" and julia_live, and on
      ED (mode="ED") with every state of the two sectors.
      With T>0, with submode=, when H conserves no charge or is not
      Hermitian, it is the sum of two correlators of get_dynamical_correlator
      (thermalmps.py), whose w=0 is the chemical potential in H, so shift= is
      refused there. A non-Hermitian H takes the resolvent (submode="CVM"),
      with Lorentzian lines. For a Hermitian one the lines are Lorentzians of width
      delta, on DMRG by the KPM with kernel="hodc", hodc_order=1, to one
      to three per cent, and cuts the tails outside of its window, which
      shows on short chains; submode="KPM" gives its Jackson kernel."""
      from . import sectordc, thermalmps
      if thermalmps.spectral_route(self,kwargs,"get_spectral_function"):
          return thermalmps.spectral_function(self,*args,**kwargs)
      chain = sectordc.on_mode(self,kwargs)
      out = sectordc.spectral_function(chain,*args,**kwargs)
      self._spectral_function_info = chain._spectral_function_info
      return out
  def get_spin_spectral_function(self,*args,**kwargs):
      """Dynamical spin structure factor S_ij(w), resolved into its Sz
      channels: S^{+-} and S^{-+} from the Sz+/-2 sectors, S^{zz} from the
      ground state's own sector (see sectordc.py), on v3, "python",
      julia_live and ED (mode="ED"). With T>0, with submode=, when H
      conserves no charge or is not Hermitian, it is a sum of
      get_dynamical_correlator, with the lines of get_spectral_function."""
      from . import sectordc, thermalmps
      if thermalmps.spectral_route(self,kwargs,"get_spin_spectral_function"):
          return thermalmps.spin_spectral_function(self,*args,**kwargs)
      chain = sectordc.on_mode(self,kwargs)
      out = sectordc.spin_spectral_function(chain,*args,**kwargs)
      self._spin_spectral_function_info = chain._spin_spectral_function_info
      return out
  def get_dynamical_correlator_moments(self,mode="DMRG",T=0.,**kwargs):
      """Return the raw KPM Chebyshev moments of a dynamical correlator,
      together with the rescaling data needed to reconstruct a spectrum
      from them: (mus,emin,emax,scale,n,delta).

      This is the expensive half of submode="KPM"'s
      get_dynamical_correlator(); feeding the result to
      kpmdmrg.dynamical_correlator_from_moments() reconstructs a spectrum
      with any kernel ("jackson", "lorentz", "plain", "hodc") without
      repeating the DMRG work, which is what makes a kernel-vs-kernel
      comparison meaningful (same moments, no re-convergence in between).

      name, i, j, delta, T and mode as in get_dynamical_correlator. emin and
      emax are the edges of the band that is expanded: at T>0 the band
      [-W,W] of the energy differences, W the bandwidth of H. emin also
      carries the energy that frequencies are measured from
      (kpmdmrg.BandEdge), which the reconstruction reads."""
      from . import kpmdmrg, kpmwindow, thermalmps
      kpmwindow.clear_certificate(self) # never the one of an older call
      mode = self.get_mode(mode=mode)
      if not T>=0.: raise ValueError("get_dynamical_correlator_moments: T "
              "must be >= 0, got T=%r" % (T,))
      name = kwargs.pop("name",None)
      if name is None: raise ValueError("get_dynamical_correlator_moments: "
              "name (the two-operator tuple) must be given")
      name = operatornames.str2MO(self,name,i=kwargs.pop("i",0),
              j=kwargs.pop("j",0))
      from .multioperatortk.staticoperator import symbolic
      name = [symbolic(x) for x in name] # the terms of an MPO
      if T>0. and mode=="DMRG":
          return thermalmps.thermal_moments(self,name,T,**kwargs)
      if T>0.:
          from . import sectorpair
          if sectorpair.changes_charge(self,name):
              return sectorpair.thermal_moments_ed(self,name,T,**kwargs)
      else:
          from . import kpmsector
          chans = kpmsector.channels(self,name)
          if chans is not None:
              return kpmsector.moments(self,mode,chans,**kwargs)
      if mode=="ED":
          from .edtk import dynamics as eddynamics
          return eddynamics.dynamical_correlator_moments(
                  self._ed_kpm_reader(),name,T=T,**kwargs)
      if not self.is_hermitian(self.hamiltonian): # as on ED
          # its levels are complex, outside of the window of the expansion
          raise NotImplementedError(
              "get_dynamical_correlator_moments needs a Hermitian "
              "Hamiltonian: the moments of the non-Hermitian KPM are "
              "different at every frequency")
      out = kpmdmrg.dynamical_correlator_moments(self,name=name,**kwargs)
      # measured from the energy of the state, as get_dynamical_correlator
      return (out[0],kpmdmrg.BandEdge(out[1],np.real(self.e0)))+out[2:]
  def _ed_kpm_reader(self):
      """_ed_reader() with the KPM settings of the chain, which the KPM
      routes of ED read off the ED object. kpm_energy_truncate goes across
      only so that the correlator can refuse it."""
      edobj = self._ed_reader() # refuses a chain with no Hamiltonian
      for key in ("kpm_scale","kpm_n_scale","kpm_energy_truncate",
                  "kpm_extrapolate","kpm_extrapolate_factor",
                  "kpm_extrapolate_mode"):
          setattr(edobj,key,getattr(self,key))
      return edobj
  def get_distribution(self,mode="DMRG",**kwargs):
      """Return the distribution of an operator's spectrum, (x, p(x)) by
      the kernel polynomial method on DMRG.

      X: the operator (required), Hermitian.
      wf: the state (default the ground state).
      delta: the resolution, through the number of Chebyshev moments
          (default 0.1); it is not calibrated as a broadening, so compare
          distributions computed with the same delta.
      kernel: the KPM kernel (default "jackson").
      xs: the points at which p is returned (default the KPM grid).
      scale: the half width of the window of values around zero that the
          method expands on, by default taken from X. One too small for X
          raises ValueError, and it is never below 5 delta.
      T: the temperature (default 0). At T>0 it is the distribution in the
          thermal state, in a conserved sector over its states."""
      # get_mode(), like every neighbouring entry point: without it the
      # DMRG branch ran even when mode.py had routed everything else to ED
      # (mode="ED", or itensor_version=3 on a <3-site chain), handing
      # session-only code an ED State and failing with the opaque
      # "'State' object has no attribute 'cpp_handle'"
      return self._distribution("get_distribution",mode,**kwargs)
  def _distribution(self,caller,mode,T=0.,**kwargs):
      """get_distribution, or get_distribution_moments, by solver and T"""
      from . import distribution, kpmwindow, thermalmps
      from .edtk import distribution as eddistribution
      kpmwindow.clear_certificate(self) # never the one of an older call
      mode = self.get_mode(mode=mode) # overwrite mode
      if not T>=0.: raise ValueError(
          "%s: T must be >= 0, got T=%r" % (caller,T))
      if T>0. and kwargs.pop("wf",None) is not None: raise ValueError(
          "%s: give a state wf or a temperature T" % caller)
      if mode=="ED":
          f = {"get_distribution":eddistribution.get_distribution,
               "get_distribution_moments":
                        eddistribution.distribution_moments}[caller]
          return f(self._ed_kpm_reader(),T=T,**kwargs)
      if T>0.: return thermalmps.thermal_distribution(self,T=T,
              caller=caller,**kwargs)
      return getattr(distribution,caller)(self,**kwargs)
  def get_distribution_moments(self,mode="DMRG",**kwargs):
      """Return the moments of the distribution of an operator's spectrum,
      the raw Chebyshev moments of the rescaled operator, as the tuple
      (mus, shift, scale): a point x' of the rescaled axis is the value
      (x'+shift)*scale of X. It takes the keywords of get_distribution()
      but kernel= and xs= (X required, wf, delta, scale, T). The window
      is the band of X unless scale= is given, on every solver."""
      return self._distribution("get_distribution_moments",mode,**kwargs)
  @capabilities.experimental("spectrum.many_body_dos")
  def get_dos(self,**kwargs):
      """The many-body density of states (es, rho),
      rho(E) = (1/D) sum_n delta(E-E_n), by the kernel polynomial method
      averaged over random states, normalized so that rho integrates to
      1. Experimental. Keywords: es, delta (the broadening, default 0.5),
      nsamples (default 20), state_maxm (default 8), kernel, mode, info.
      Warns when the spread over the random states or the truncation of
      the Chebyshev vectors at kpmmaxm is too large. See
      manybodydos.py"""
      from .manybodydos import get_dos
      return get_dos(self,**kwargs)
  def get_excited(self,mode="DMRG",**kwargs):
      """Return excitation energies.

      Both modes return one entry per eigenSTATE, so a degenerate level
      appears once per member and the two agree index by index (up to
      DMRG convergence). `get_gap()` reads es[1]-es[0], which is therefore
      ~0 -- correctly -- whenever the ground level is degenerate; ask for
      enough levels that the multiplet AND the state you want both fit
      (with a three-fold degenerate ground state, the first genuine
      excitation is n=4).

      `mode="ED"` above `algebra.maxsize` used to drop members of
      degenerate levels, which made ED look like it returned distinct
      levels and made DMRG look like it duplicated states; that was an
      ARPACK defect, fixed in algebra._deflated_lowest_hermitian. See
      docs/ed_vs_dmrg_degenerate_multiplets.md.

      To tell apart states whose energies are too close to separate,
      identify them by a quantum number rather than by position: on a
      spin-rotation invariant model evaluate <S^2> per state (2 for a
      triplet member, 0 for a singlet).

      The keywords are those of get_excited_states()."""
      mode = self.get_mode(mode=mode) # overwrite mode
      if mode=="DMRG":
          return excited.get_excited(self,**kwargs) # return excitation energies
      elif mode=="ED": 
          return self._ed_reader().get_excited(**kwargs) # ED
  def get_full_matrix(self,name):
      """Return the full matrix of a named operator, via ED"""
      return self.get_ED_obj().get_operator(name) # get the full operator
  def get_excited_states(self,mode="DMRG",**kwargs):
      """Return the excited STATES themselves (not just their energies).

      Like `get_excited`, both modes return one entry per eigenstate, so a
      degenerate level appears once per member -- see its docstring and
      docs/ed_vs_dmrg_degenerate_multiplets.md.

      n: the number of states (default 2).
      purify: solve two more states and rediagonalize H in their span
          (default True).
      method: "penalty" (default), one DMRG per state with a penalty on
          the overlap with the states below, or "state_averaged", one
          DMRG for all of them, solved by the "python" backend also for
          a chain on v3, which takes nguard= and no other keyword.
      scale: the weight of the overlap penalty, in units of the bandwidth
          of H (default 10).
      For a non-Hermitian H the states come from the restarted Arnoldi
      method (excited.excited_states_non_hermitian), with two more
      keywords:
      recursive: False (default) is one search for n+6 levels;
          True is one search per state, each deflated against the ones
          before.
      ncv: the dimension of the Krylov space (default max(40, 2*(n+6)+1),
          and 10 with recursive=True), capped by the dimension of the
          space."""
      mode = self.get_mode(mode=mode) # overwrite mode
      if mode=="DMRG":
          return excited.get_excited_states(self,**kwargs) # return es and waves
      elif mode=="ED": 
          return self._ed_reader().get_excited_states(**kwargs) # ED
  def get_gap(self,**kwargs):
    """Return the gap"""
    es = self.get_excited(n=2,**kwargs)
    return es[1] -es[0]
  def get_hamiltonian(self):
      """Return the Hamiltonian as a multioperator"""
      # `self` used to be missing from this signature, so every call on
      # any chain that did not override it (every model but Spin_Chain)
      # raised "TypeError: get_hamiltonian() takes 0 positional arguments
      # but 1 was given" -- including the ones gs_energy_fluctuation()
      # makes internally.
      groundstate.require_hamiltonian(self) # ValueError naming the fix
      return self.hamiltonian
  def _ed_reader(self):
      """The ED object, for a reader of the ground state or the spectrum:
      a chain with no Hamiltonian is refused here, by name, as the DMRG
      route refuses it in is_hermitian(), rather than inside whichever ED
      builder first reads it ("No active exception to reraise" on
      Spin_Chain, 'NoneType' object has no attribute 'op' on the fermion
      chains, 'shape' or 'T' on the boson and parafermion chains;
      2026-09-25b hole hunt, finding 6). get_ED_obj() itself stays lazy,
      so ED operators and states can still be built before the
      Hamiltonian is set."""
      groundstate.require_hamiltonian(self)
      return self.get_ED_obj()
  def get_krylov_spectrum(self,G=None,nk=20,dt=None,alpha=None,
          gram_tol=1e-12,seed=0,exact_residuals=False,mode="DMRG"):
      """Slowest eigenvalues of a generator G (default -H, so the energies
      are -ev) from a Krylov space of time-evolved states; returns
      (ev,res,obs). See krylovspectrum.py

      nk: the snapshots per branch (default 20).
      dt: the imaginary-time step between snapshots (default None:
            0.5 over the typical coupling of G, checked on the levels
            found and changed once when it does not suit them; a
            StepWarning says when the step of the result does not, and
            self.krylov_certificate holds the check).
      alpha: the angle of the complex contour z = dt exp(-i alpha) of the
          second branch, which resolves modes with a large imaginary part
          (default None: pi/8 for a Hermitian G, otherwise a quarter of
          the largest useful angle, estimated by a short probe).
      gram_tol: the relative cutoff of the overlap matrix of the
          snapshots; directions below it are dropped, and it also bounds
          how accurate the eigenvalues can be (default 1e-12).
      seed: the seed of the random starts (default 0).
      exact_residuals: True gives ||G r - lambda r|| as res instead of
          the change of each eigenvalue when the last snapshot is dropped
          (default False)."""
      from .krylovspectrum import get_krylov_spectrum
      return get_krylov_spectrum(self,G=G,nk=nk,dt=dt,alpha=alpha,
              gram_tol=gram_tol,seed=seed,exact_residuals=exact_residuals,
              mode=mode)
  def nhdmrg(self,**kwargs):
      """Non-Hermitian DMRG (itensor_version 2, 3 or "python"): return
      (energy,psil,psir), the eigenvalue with smallest real part of the
      Hamiltonian (or of an operator passed as H=...) together with the
      biorthogonal left/right eigenvector MPS. See nhdmrg.py"""
      from .nhdmrg import nhdmrg
      return nhdmrg(self,**kwargs)
  def get_nh_levels(self,**kwargs):
      """The levels of smallest real part of a non-Hermitian Hamiltonian
      (itensor_version 3 or "python"): (energies, residuals), and their
      right eigenvectors with vectors=True, sorted by real part. Every
      level that shares the smallest real part comes out, which NH-DMRG,
      returning one, cannot give. Imaginary-time steps with H and a
      Rayleigh-Ritz on the last states; see nhlevels.py"""
      from .nhlevels import levels
      return levels(self,**kwargs)
  def evolve_and_measure_biorthogonal(self,operator,wf,**kwargs):
      """Biorthogonal observable after a quench from wf:
      <L(t)|O|R(t)>/<L(t)|R(t)>, with R evolved under H and the ket L
      under H^dagger. Returns (ts, values), and a dict with info=True;
      warns when the conserved <L|R> drifts above 1e-3. Equal to the
      normalized <psi(t)|O|psi(t)> for a Hermitian H. See
      biorthogonalevolution.py"""
      from .biorthogonalevolution import evolve_and_measure_biorthogonal
      return evolve_and_measure_biorthogonal(self,operator,wf,**kwargs)
  def gs_energy_fluctuation(self,**kwargs):
      """Compute the energy fluctuation sqrt(|<H^2>-<H>^2|), a measure of
      how sharply the computed state is an eigenstate of H (~0 when it
      is). This is the total, extensive; gs_energy(maxde=...) compares
      this number divided by the number of sites with maxde. With T= it
      is the fluctuation in the thermal state, and its square over T^2 the
      specific heat."""
      # Forward the kwargs. They used to be accepted and dropped on the
      # floor -- development.md 4.10's "**kwargs with no consumer" --
      # so gs_energy_fluctuation(mode="ED") returned the DMRG number
      # byte-for-byte while sc.mode="ED" on the same chain returned a
      # different one, i.e. the documented way to cross-check a
      # convergence diagnostic against the exact solver silently did not.
      if "npow" in kwargs:
          raise TypeError("gs_energy_fluctuation() does not take npow=: "
                  "it is defined in terms of <H> and <H^2> and sets the "
                  "power itself")
      h = self.get_hamiltonian()
      mode = self.get_mode(mode=kwargs.get("mode","DMRG"))
      if mode=="DMRG" and not kwargs.get("T") \
              and self.itensor_version in (2,3,"python","julia_live"):
          # <H^2>-<H>^2 through vev(npow=2) truncated H|psi> to maxm and
          # was set by that truncation rather than by the state (2026-09-24c
          # audit, finding 7); see vev.energy_variance. julia_live went
          # through vev(dh*dh), an O(L^2)-term square, before its vev took
          # npow= and wf=
          unknown = set(kwargs)-{"mode","wf","T"}
          if unknown:
              raise TypeError("gs_energy_fluctuation() got unexpected "
                      "keyword argument(s) "+", ".join(sorted(unknown)))
          return np.sqrt(np.abs(vev.energy_variance(self,h,wf=kwargs.get("wf"))))
      # the same quantity on ED and at T>0: <(H-<H>)^2> rather than <H^2>-<H>^2,
      # whose roundoff floor (about 1e-7 on an 8-site chain, where E0^2 is
      # 11) sits far above the fluctuation of a converged state
      from . import multioperator
      e = self.vev(h,**kwargs)
      dh = h - e*multioperator.identity()
      e2 = self.vev(dh,npow=2,**kwargs)
      return np.sqrt(np.abs(e2))
  def set_initial_wf_guess(self,wf):
      """Use `wf` as the starting state of the next ground-state solve.

      Nothing is computed here: the next gs_energy()/get_gs() (or anything
      that reads the ground state) sweeps from a copy of `wf` instead of
      from the session's previous state or a random one, and `wf` itself is
      left untouched. Same as set_initial_wf(wf,reconverge=True)."""
      self.set_initial_wf(wf,reconverge=True)
  def set_initial_wf(self,wf,reconverge=False):
      """Make `wf` this chain's state for the next ground-state read.

      With reconverge=False (the default) the next gs_energy()/get_gs()
      takes a normalized copy of `wf`, unswept, with energy <wf|H|wf>, on
      the Python side and on the DMRG session alike; with reconverge=True
      it sweeps from it (set_initial_wf_guess). Either way `wf` itself is
      left untouched, and a state with a zero or non-finite norm raises
      ValueError before anything on the chain changes. julia_live, which
      has no session, follows the same contract through its own solver
      (groundstate._gs_energy_julia); it used to store the state only, and
      the next read solved from a random start and replaced it. wf=None
      drops the state that was set, also when it was read already, so the
      next read solves from a fresh start. Nothing is
      computed here. See groundstate.mark_injected() for the mechanism.

      On a chain that answers by ED, `wf` is an ED state and goes to the ED
      object, as with set_gs() and gs_energy(wf0=wf): reconverge=True leaves
      the exact ground state, and an MPS raises TypeError. On a DMRG chain
      an ED state raises TypeError."""
      from .mode import resolve_mode
      if wf is not None and resolve_mode(self)=="ED":
        if reconverge: groundstate.unit_copy(wf) # refuse a zero state
        groundstate.ed_ground_state(self,wf0=wf,reconverge=bool(reconverge))
      elif wf is None:
        # a set state that was read, or swept from, is the session's too, and
        # an eigenstate of H does not leave the sweeps that start from it
        if hasattr(self._session,"clear_wavefunction"):
            self._session.clear_wavefunction()
            self.wf0 = None
            self.skip_dmrg_gs = False
        self._drop_ED_obj() # an ED state set by hand is kept there
        self._gs_supplied = False
        self.computed_gs = False
        self.gs_from_file = False # no stored state to start from
        self._gs_injected = None
      else:
        # first: mark_injected() is where a state that cannot be
        # normalized is refused, and the flags below used to be written
        # before it, leaving a half-set chain behind the ValueError
        groundstate.mark_injected(self,wf,reconverge=reconverge)
        self.gs_from_file = True # start from the stored state
        self.computed_gs = False # also where there is no session to mark
        if reconverge: self.skip_dmrg_gs = False # reconverge the calculation
        else: self.skip_dmrg_gs = True # take the state as it is
  def set_gs(self,wf):
      """Make `wf` this chain's state, unswept, for every later reader; see
      set_initial_wf(). On a chain that answers by ED it is an ED state (an
      MPS raises TypeError). An ED state given to a DMRG chain is the state
      of its calls with mode="ED" only."""
      from .groundstate import set_gs 
      groundstate.set_gs(self,wf) # set this as ground state
  def get_gs(self,best=False,n=1,mode="DMRG",**kwargs):
      """Return the ground state.

      Takes the keywords gs_energy() takes, read the same way on both
      solvers, and returns the stored state under the same condition. With
      best=True the lowest of n solves is kept (groundstate.best_gs), and
      every keyword but wf0= goes to each solve."""
      if mode=="DMRG" and self.mode!="ED":
          groundstate.check_dmrg_method(self) # see gs_energy()
      mode = self.get_mode(mode=mode) # overwrite mode
      if mode=="DMRG": # DMRG mode
        # stored and still valid, and the call asks nothing the stored
        # state does not answer: the one condition gs_energy() returns its
        # stored energy on (groundstate.stored_answer_holds). The wf0= half
        # was missing here once, so get_gs(wf0=x) on a solved chain
        # returned the stored state without reading x; and every other
        # keyword was read by neither, so a typo or maxde= went unread on a
        # solved chain (2026-09-25b hole hunt, finding 5)
        # best=True asks for n new solves, which no stored state answers
        if not best and groundstate.stored_answer_holds(self,kwargs):
            groundstate.warn_unconverged(self)
            return self.wf0
        if best: groundstate.best_gs(self,n=n,**kwargs) # best ground state
        else: self.gs_energy(**kwargs) # perform a ground state calculation
        return self.wf0 # return wavefunction
      elif mode=="ED":
          # the keywords, read as gs_energy() reads them on ED; they used
          # to go to EDchain.get_gs(), which raised TypeError on every one
          # (2026-09-25b hole hunt, finding 2)
          return groundstate.ed_ground_state(self,**kwargs).get_gs()
      # never fall off the end into an implicit None: a null wavefunction
      # propagates into overlap/vev/entropy calls and fails far from here
      else: raise ValueError("Unrecognized mode "+repr(mode))
  def get_gs_manifold(self,**kwargs):
      """Return the ground-state manifold: the eigenstates within the
      window of get_gs_degeneracy of E0, with tol (default 1e-3) relative
      to the energy scale per site of H and n (default 2) the first
      number of states searched (groundstate.get_gs_manifold)."""
      return groundstate.get_gs_manifold(self,**kwargs)
  def gs_energy(self,mode="DMRG",**kwargs):
      """Return the ground state energy.

      On a DMRG backend, wf0= names a state to sweep from (or to take as it
      is, with energy <wf0|H|wf0>, with reconverge=False), and maxde= a
      tolerance on the energy fluctuation per site, ||(H-<H>)|psi>||/ns:
      maxm is doubled, at most five times, while the state's fluctuation
      per site exceeds maxde, so it is gs_energy_fluctuation()/ns, not
      gs_energy_fluctuation() itself, that is compared with maxde. See
      groundstate.gs_energy_single. On a chain whose ground state is
      current the stored energy is returned only when the call asks nothing
      it does not answer (groundstate.stored_answer_holds): maxde=,
      reconverge=True and a keyword the solver does not take go to the
      solver, as on a chain that is not current.

      On a chain that answers by ED (mode="ED", or mode.py's fallbacks)
      the same keywords are read the way an exact solve honours them
      (groundstate.ed_ground_state): wf0=x with reconverge=False makes x
      the chain's state through set_gs(); a start state, maxde= and
      maxdepth= are met by the exact solve; any other keyword raises
      TypeError. The energy returned there is the lowest eigenvalue, also
      after wf0=x with reconverge=False, as after set_gs(x).

      Two chain settings choose the DMRG solver:
      dmrg_method: "TWO_SITE" (default, every backend) or "CBE", one-site
          DMRG with controlled bond expansion (itensor_version="python",
          3 and "julia_live").
      cbe_delta: for "CBE", each bond is expanded to (1+cbe_delta)*maxm
          states before a one-site update and trimmed back to maxm after
          it (default 0.1)."""
      if mode=="DMRG" and self.mode!="ED":
          # before the mode is resolved, so that a missing extension's ED
          # fallback cannot answer a "CBE" request either
          groundstate.check_dmrg_method(self)
      mode = self.get_mode(mode=mode) # overwrite mode
      if mode=="DMRG":
          # not just computed_gs: a stored energy is only an answer to
          # this call if it was computed under the solver parameters in
          # force now (groundstate.gs_is_current), and if the call asks
          # nothing it does not answer (groundstate.stored_answer_holds):
          # gs_energy(wf0=x), the explicit warm start, used to return the
          # stored energy without reading x whenever the state was current,
          # and so did gs_energy(maxde=...) without refining, and a
          # misspelled keyword that raises on a fresh chain
          if groundstate.stored_answer_holds(self,kwargs):
              groundstate.warn_unconverged(self)
              return self.e0
          return groundstate.gs_energy(self,**kwargs)
      elif mode=="ED":
          # the keywords, read as an exact solve honours them; they used to
          # be dropped, so gs_energy(wf0=x, reconverge=False) left the ED
          # ground state on the chain (2026-09-25b hole hunt, finding 2)
          return groundstate.ed_ground_state(self,**kwargs).gs_energy()
      else: raise ValueError("Unrecognized mode "+repr(mode))
  def gs_energy_generalized(self,A,**kwargs):
      """Smallest generalized eigenvalue lambda solving
      H|psi>=lambda*A|psi> (H the chain's own Hamiltonian, A a Hermitian
      positive-definite metric MultiOperator), solved from a random start
      and checked against the lowest eigenvalue of H-lambda*A, which must
      be zero (one more ground-state solve). mode="ED" solves the dense
      matrices, for a Hermitian H. See
      groundstate.gs_energy_generalized's docstring and its CAVEAT
      paragraph: afterward
      self.wf0 is an eigenstate of the shifted problem, not a plain
      eigenstate of self.hamiltonian, which other methods that read
      self.wf0 (get_excited_states, dynamical/KPM correlators, ...) have
      no way to detect. lambda is the return value, and is kept as
      self.lam_generalized; self.e0, the energy every reader measures the
      state's lines from, is <wg|H|wg> of that state, not lambda."""
      return groundstate.gs_energy_generalized(self,A,**kwargs)
  def get_correlator(self,pairs=[],**kwargs):
      """Return a correlator, default one"""
      print("Method get_correlator is deprecated, use vev instead")
      from . import spinchain
      from . import fermionchain
      # Each class has exactly one correlator here. A name= used to fall
      # into **kwargs and be swallowed by vev(), so name="SS" on a spin
      # chain returned <Sz Sz>, -0.236 for an exact <S.S> of -0.664
      # (2026-10-23 hole hunt, finding 3); it now raises.
      if "name" in kwargs:
          raise TypeError("get_correlator: name= is not supported, build "
                  "the operator and call vev(), e.g. vev(Sx[i]*Sx[j])")
      if type(self)==spinchain.Spin_Chain:
          ops = [self.Sz[i]*self.Sz[j] for (i,j) in pairs]
      elif type(self)==fermionchain.Fermionic_Chain:
          ops = [self.Cdag[i]*self.C[j] for (i,j) in pairs]
      else: raise NotImplementedError("get_correlator: not implemented for %s" % type(self).__name__)
      from . import correlator
      # one sweep on "python" and v3, exact zeros for a pair that changes
      # a conserved charge of the sector
      return correlator.profile_vevs(self,ops,**kwargs)
  # Many_Body_Chain.evolution() used to live here. It called
  # timedependent.evolution(), which does not exist and (per git history)
  # never did in this form, so every call raised AttributeError on every
  # backend and in every mode -- dead API, removed rather than
  # resurrected. The real entry points are evolution_ABA()/
  # evolve_and_measure() (timedependent.py) and
  # get_dynamical_correlator(submode="TD").
  def get_rdm(self,**kwargs):
      """
      Compute the reduced density matrix of the site i, or of a list of
      sites, in the ground state, in the state wf= or at a temperature T
      """
      return densitymatrix.reduced_dm(self,**kwargs) # return DM
  def get_kpm_scale(self):
      """
      Return an estimate of the bandwidth
      """
      return 3*self.ns # estimated bandwidth
  def random_state(self,mode="DMRG",orthogonal=None):
      """Generate a random state of norm one, an MPS or, on ED, a vector.

      orthogonal: a list of states the result is orthogonal to. They can
          have any norm and need not be orthogonal to each other; on an MPS
          the overlap left is that of the truncation at maxm and cutoff.
          RuntimeError when they span the whole space."""
      if mode=="MPS": mode = "DMRG" # historical alias for the MPS route
      # resolve_mode(), not `if self.mode is not None`: the latter honours
      # an explicit sc.mode="ED" but is blind to mode.py's automatic
      # fallbacks, so on a 2-site itensor_version=3 chain get_gs()
      # returned an ED State while random_state() returned an MPS -- two
      # public methods on the same chain disagreeing about what kind of
      # object it holds, and no overlap() between them possible. (Not
      # get_mode(): its conserved-sector guard is about which ground
      # state answers a solve, not about drawing a random vector.)
      from .mode import resolve_mode
      mode = resolve_mode(self,mode=mode)
      if mode=="DMRG":
         if self.itensor_version in (2,3,"python"): # C++ or pure-Python version
             from . import mps
             if orthogonal is None: return mps.random_mps(self)
             else: return mps.orthogonal_random_mps(self,orthogonal)
         elif self.itensor_version=="julia_live": # Julia version
             from .mpsjulialive import mps
             if orthogonal is None: return mps.random_mps(self)
             # Gram-Schmidt against the list, which needs only dot, sums
             # and scalars, all of them on a julia_live state
             from .randommps import orthogonal_random_mps
             return orthogonal_random_mps(self,orthogonal)
      elif mode=="ED":
          if orthogonal is None: return self.get_ED_obj().random_state()
          from .randommps import orthogonal_random_ed
          return orthogonal_random_ed(self,orthogonal)
      else: raise ValueError("Unrecognized mode "+repr(mode))
  def random_mps(self,**kwargs):
      """Generate a random MPS (alias for random_state)"""
      return self.random_state(**kwargs)
  def get_operator(self,name,i=None):
      """Return a certain multioperator"""
      from . import multioperator
      if name=="S2":
          # S(S+1) on a spin site: the spin-2 site headers of v3 and v2
          # have a wrong last entry
          s = getattr(self,"sites",[])
          if isinstance(i,(int,np.integer)) and 0<=i<len(s) and 2<=s[i]<=6:
              return (s[i]**2-1)/4.*multioperator.obj2MO([["Id",i]])
      return multioperator.obj2MO([[name,i]]) # return operator



#from fermionchain import Fermionic_Hamiltonian
#from spinchain import Spin_Hamiltonian






def _refuse_sites_next_to_a_pair(name,i,j):
    """i/j mean something only next to a string name ("ZZ", "cdc", ...).
    They used to default to 0, which cannot tell "not passed" from "passed
    0", so next to a pair they were dropped silently, on every solver and
    submode; a wrapper that builds its own pair and forwards **kwargs
    (get_kondo_spectrum(mode="DMRG", i=1, j=1)) returned the site-0
    spectrum bit for bit (2026-09-24b audit, finding 16). Shared by
    get_dynamical_correlator and get_dynamical_correlator_MB."""
    if isinstance(name,str) or (i is None and j is None): return
    raise TypeError(
        "get_dynamical_correlator: i=/j= select the sites of a "
        "string name= (\"ZZ\", \"cdc\", ...), and name= is %s here, "
        "so i=%r, j=%r would be ignored. Build the pair on the sites "
        "you want, or pass a string name. If this call came through "
        "a wrapper that builds its own operator pair (the Kondo "
        "spectrum, for instance), use that wrapper's own site "
        "argument." % ("not given" if name is None else "an "
                       "operator pair, which names its own sites",
                       i, j))


def setup_sweep(self,mode="default"):
  """Setup the sweep parameters"""
  sweep = dict() # dictionary
  sweep["cutoff"] = 1e-06
  if mode=="default": # default mode
    sweep["n"] = "20"
    sweep["maxm"] = "100" 
  elif mode=="fast": # default mode
    sweep["n"] = "3"
    sweep["maxm"] = "20" 
  elif mode=="accurate": # default mode
    sweep["n"] = "10"
    sweep["maxm"] = "50" 
  else: raise ValueError("setup_sweep: unknown mode %r" % mode)
  sweep["n"] = self.nsweeps
  sweep["maxm"] = self.maxm
  sweep["cutoff"] = self.cutoff
  self.sweep = sweep # initialize
#  write_sweeps(self) # write the sweeps




Many_Body_Hamiltonian = Many_Body_Chain # temporal workaround


import string
import random

def id_generator(size=20, chars=string.ascii_uppercase + string.digits):
   out = ''.join(random.choice(chars) for _ in range(size))
   return "/tmp/dmrgpy_tmp/"+out # temporal folder




