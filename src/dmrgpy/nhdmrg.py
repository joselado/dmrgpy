"""
Non-Hermitian DMRG (NH-DMRG) driver, shared by every DMRG backend that
implements the session-level Chain.nhdmrg method: the compiled ITensor
v3 backend (mpscpp3/chain_session.h's Chain::nhdmrg -- the annotated
original), the compiled ITensor v2 backend (mpscpp2's back-port), and
the pure-Python backend (pyitensor/nhdmrg.py). The live Julia backend
(itensor_version="julia_live") has no self._session at all, so it plugs
into the same drivers one level up instead, through
mpsjulialive/nhdmrg.py's per-attempt functions -- everything else here
(the retry loop, the two-sided eigen-residual certificate) is generic
MultiOperator*MPS algebra and is shared unchanged.

The algorithm is a port of ITensorNHDMRG.jl
(https://github.com/tipfom/ITensorNHDMRG.jl) in its default
configuration: "onesided" local Krylov-Schur solves of A|x> = lambda|x>
and A^T|y> = lambda|y> on each two-site block, combined with the
"fidelity" truncation of Yamamoto et al., Phys. Rev. B 105, 205125 (both
MPS truncated with the same isometry from the hermitian average
rho = (rho_l + rho_r)/2 of the left/right reduced density matrices).
Inside a sweep the left state is the reference's transposed one,
H^T|y> = lambda|y>, and every backend hands back the adjoint one,
psil = conj(y); pyitensor/nhdmrg.py's module docstring says why the sweep
needs the transposed one (2026-11-15 audit, finding 3).

The optimization targets the eigenvalue with the smallest real part --
the same "ground state" convention used by the pre-existing MPS Arnoldi
route for non-Hermitian Hamiltonians (mpsalgebra's mode="GS"), which is
now only a fallback for backends without NH-DMRG.
"""

import math

from . import mps
from .multioperatortk.staticoperator import symbolic


def _unit_scale_up(cmax):
    """The power of two mpscpp2/3's mo_terms.h unit_scale_up() returns:
    it brings a largest |coefficient| below 1 into [1,2), and is exactly
    1.0 when that coefficient is 1 or more (or not a positive number), so
    a caller that branches on it runs its unscaled code byte for byte
    there. Multiplying by it and dividing back is exact."""
    if not (cmax>0.0) or cmax>=1.0: return 1.0
    _,e = math.frexp(cmax) # cmax in [2^(e-1),2^e), and e <= 0
    return math.ldexp(1.0,min(1-e,1000)) # cmax*up in [1,2)


def _max_abs_coef(terms):
    """Largest |coefficient| of a to_terms() list, read the way mo_terms.h's
    max_abs_coef() reads the list a session receives (raw, unmerged)."""
    return max([abs(c) for c,_ in terms]+[0.0])


def _is_identity_term(ops):
    """Whether a to_terms() factor list is the identity (every factor Id)."""
    return all(name=="Id" for (name,_) in ops)


def _residual_scale(terms):
    """(c, e_id) for the eigen-residual certificate of an operator given
    by its to_terms() list: e_id the summed coefficient of its pure
    identity terms, and c = min(1, largest |coefficient| among the other
    terms), or 1 when there are none. See nhdmrg()'s docstring."""
    e_id = 0.0
    cnon = 0.0
    for coef,ops in terms:
        if _is_identity_term(ops): e_id = e_id + coef
        else: cnon = max(cnon,abs(coef))
    return (min(1.0,cnon) if cnon>0.0 else 1.0),e_id


# Lowest eigenvalue of a metric A over its scale, below which the search for the
# lowest level of (H, A) missed it: 20 of 24 solves at 0.001, none of 72 at 0.02
NEARLY_SINGULAR = 1e-2


def _generalized_residual_scale(terms_h,terms_a):
    """(c_H, shift, s_A) for nhdmrg_generalized()'s certificate, which
    divides by c_H + |lambda - shift|*s_A; see its docstring."""
    c_h,e_id = _residual_scale(terms_h)
    s_a = _max_abs_coef(terms_a)
    if not (s_a>0.0): s_a = 1.0 # A=0 has no eigenproblem; any scale will do
    a_id = _residual_scale(terms_a)[1]
    if abs(a_id)>1e-12*s_a: return c_h,e_id/a_id,s_a
    # A with no identity part: lambda cannot absorb H's constant, which
    # is then just one more of H's coefficients
    cnon = max([abs(c) for c,o in terms_h if not _is_identity_term(o)]+[0.0])
    cmax = max(cnon,abs(e_id))
    return (min(1.0,cmax) if cmax>0.0 else 1.0),0.0,s_a


def _certificate(Hc,Hcd,up,rscale,e_id,energy,psil,psir):
    """nhdmrg()'s eigen-residual certificate of a pair (see its
    docstring): max(||H psir - E psir||, ||H^dagger psil - E* psil||) over
    c + |E - e_id|, formed at the unit scale up (Hc = up*H, Hcd its
    adjoint). Shared with nhlevels.py's imaginary-time route. On MPS this
    is the truncated number that decides the retries and the route;
    measure_exact() is the certificate that is stored and warned on."""
    return _measure(Hc,Hcd,up,rscale,e_id,energy,psil,psir)[0]


# The default tolerance of the certificate, relative to c + |E - e_id|
# (nhdmrg()'s docstring). certificate_tol() raises it to
# NH_CERT_CUTOFF_FACTOR*sqrt(cutoff) for a large cutoff.
CERTIFICATE_TOL = 1e-4
# A pair that maxm does not limit keeps an exact residual of 0.7 to 1.6
# sqrt(cutoff) from the truncations of the sweep, growing slowly with the
# length (10 to 30 sites, cutoff 1e-11 to 1e-8, the Heisenberg chain with
# 0.3i Sz_0 and the interacting Hatano-Nelson chain; 1.3e-4 to 1.5e-4 at
# cutoff 1e-8 from 20 sites). The factor is the largest of these, 1.6,
# with a margin of three, as excited.NH_EXCITED_CUTOFF_FACTOR is for the
# Arnoldi route. That factor, 30, is ten times the floor here: it passed
# a pair that maxm limits, at 8.6 times tol on 8 sites at maxm=8, with no
# warning from a cutoff of 1e-9 (2026-12-18b hole hunt, finding 4).
NH_CERT_CUTOFF_FACTOR = 5.


def certificate_tol(self,tol=None):
    """The tolerance of the certificate: tol when the caller gives one,
    and otherwise CERTIFICATE_TOL, raised to
    NH_CERT_CUTOFF_FACTOR*sqrt(cutoff) when that is larger (a cutoff
    above 4e-10). A cutoff of the caller sets how good a pair that maxm
    does not limit can be, about sqrt(cutoff) (NH_CERT_CUTOFF_FACTOR's
    comment); a tol of the caller is kept as it is, so that a tol no
    pair can reach (tol=1e-30) still fails every pair."""
    if tol is not None: return float(tol)
    cut = getattr(self,"cutoff",0.0)
    floor = NH_CERT_CUTOFF_FACTOR*math.sqrt(cut) if cut>0.0 else 0.0
    return max(CERTIFICATE_TOL,floor)


def _residual_norms(Hc,Hcd,eu,psil,psir,chain=None):
    """(||Hc psir - eu psir||, ||Hcd psil - eu* psil||). With chain=None
    by the MPS algebra of the states, truncated at maxm and cutoff on MPS
    (exact on ED states); with the chain, by
    mpsalgebra.residual_norm_untruncated, nothing truncated."""
    if chain is None:
        r = Hc*psir - eu*psir
        l = Hcd*psil - eu.conjugate()*psil
        return abs(r.dot(r))**0.5,abs(l.dot(l))**0.5
    from .mpsalgebra import residual_norm_untruncated
    return (residual_norm_untruncated(chain,Hc,psir,eu*psir),
            residual_norm_untruncated(chain,Hcd,psil,eu.conjugate()*psil))


def _is_mps(x):
    """Whether x is an MPS of a session or of julia_live, the states whose
    products and sums are truncated"""
    return hasattr(x,"cpp_handle") or hasattr(x,"jlmps")


def measure_exact(self,Hc,Hcd,up,rscale,e_id,energy,psil,psir):
    """(certificate, backward error, kappa) of a pair, as _measure, with
    the residual vectors formed with nothing truncated
    (mpsalgebra.residual_norm_untruncated on the chain self, passed
    explicitly since a julia_live MPS carries a light copy of it). This
    is the number every verdict reads: the stored certificate
    (_nh_last_residual), the backward error and the warnings. Formed with
    MPS products and sums truncated at maxm, the residual read 2.5 to 21
    times low where maxm limits the pair, and pairs passed with no warning
    at a true residual of 1.6 to 14 times the tolerance (Heisenberg chain
    with 0.3i Sz_0, 8 to 24 sites; 2026-12-18b hole hunt, finding 4). On
    v3 and "python" the session forms it as the norm of a random sketch
    when compress_method takes one, low by less than 1%. States that are
    not MPS (ED) take _measure, which is exact there."""
    if not (_is_mps(psil) and _is_mps(psir)):
        return _measure(Hc,Hcd,up,rscale,e_id,energy,psil,psir)
    return _measure(Hc,Hcd,up,rscale,e_id,energy,psil,psir,chain=self)


# The least part of c + |E - e_id| that the certificate divides by
SCALE_FLOOR = 1e-4


def _certificate_scale(Hc,up,rscale,e_id,energy):
    """c + |E - e_id|, of which the diagonal terms count at most MOVING_SHARE
    times those that move something, as in groundstate.sweep_tolerance: with a
    penalty of 1e6 in H the energy itself is of that order, and an energy that
    was 3 off passed with a residual of 25."""
    from .groundstate import MOVING_SHARE,_moving_sum
    return _capped_scale(rscale+abs(energy-e_id),
                         MOVING_SHARE*_moving_sum(Hc)/up)


def _capped_scale(full,moving):
    return min(full,max(moving,SCALE_FLOOR*full)) if moving>0.0 else full


def _measure(Hc,Hcd,up,rscale,e_id,energy,psil,psir,chain=None):
    """(certificate, backward error, kappa) of a pair from one pair of
    residual norms (_certificate, backward_error), truncated on MPS
    unless the chain is given (_residual_norms, measure_exact)."""
    # at unit scale: up*(H psir - E psir), divided by up*(c + |E-e_id|)
    eu = energy*up
    rr,rl = _residual_norms(Hc,Hcd,eu,psil,psir,chain=chain)
    den = up*_certificate_scale(Hc,up,rscale,e_id,energy)
    cert = max(rr,rl)/den
    nr = abs(psir.dot(psir))**0.5
    nl = abs(psil.dot(psil))**0.5
    if not (nr>0. and nl>0.): return cert,float("inf"),float("inf")
    ov = abs(psil.dot(psir))
    kappa = nl*nr/ov if ov>0. else float("inf")
    return cert,max(rr/nr,rl/nl)/den,kappa


def backward_error(Hc,Hcd,up,rscale,e_id,energy,psil,psir):
    """(b, kappa) of a pair: b the residual per unit norm of each state,
    max(||H r - E r||/||r||, ||H^dag l - E* l||/||l||) over the same
    c + |E - e_id| as _certificate, which is the backward error of the
    pair, and kappa = ||l|| ||r|| / |<l|r>|, its condition number. On MPS
    it is formed with truncated products and sums here; the routes read
    it from measure_exact(), with nothing truncated.

    The certificate is formed on states with <l|r> = 1 and ||l|| = ||r||,
    so it is b times sqrt(kappa). That factor does not matter on a
    well-conditioned level (kappa 1 to 30 on the test chains), and it
    decides a comparison on an ill-conditioned one: on the open
    Hatano-Nelson chain at t_r/t_l = 0.05 with 10 sites (kappa 1.2e6) a
    pair 0.01 to 0.03 from the level has a certificate of 2 to 16 and a
    stalled NH-DMRG pair 0.43 to 0.71 below every level one of 0.36 to
    0.95, while b reads 1e-3 to 1.5e-2 against 0.18 to 0.25 (2026-12-06
    hole hunt, finding nh-3). It is the certificate of the block Davidson
    solver, with kappa next to it (the author's pick of 2026-11-30). The
    pass or fail test stays the certificate, which also refuses a left and
    a right state that are eigenvectors and pair badly."""
    return _measure(Hc,Hcd,up,rscale,e_id,energy,psil,psir)[1:]


def uncertified_message(self,who,resid,tol,truncated,ntries=None):
    """The text of the RuntimeWarning of a pair whose exact certificate
    resid is not below tol. truncated is the certificate of the same pair
    formed with truncated MPS arithmetic, which decided the retries: below
    tol, the truncation at maxm hid the residual, so the bond dimension is
    named as the cause; otherwise the solve did not converge. Both texts
    name maxm with its value. The cutoff is named too when the residual
    is below NH_CERT_CUTOFF_FACTOR sqrt(cutoff), the floor of
    certificate_tol(), which happens only with a tol the caller gave
    below that floor."""
    knobs = "maxm (now %d), nsweeps (now %d) or krylovdim"%(self.maxm,
            self.nsweeps)
    if truncated<tol:
        msg = (who+": the pair passes the residual check with MPS "
               "arithmetic truncated at maxm (relative residual %.3g), but "
               "its exact relative residual is %.3g, above tol %g: the bond "
               "dimension limits the pair; raise maxm (now %d)"
               %(truncated,resid,tol,self.maxm))
    else:
        tries = "" if ntries is None else " after %d tries"%int(ntries)
        msg = (who+" did not reach the residual tolerance"+tries+" (best "
               "relative residual %.3g, tol %g); consider raising %s"
               %(resid,tol,knobs))
    cut = getattr(self,"cutoff",0.0)
    if cut>0.0 and resid<NH_CERT_CUTOFF_FACTOR*math.sqrt(cut):
        msg += ("; the cutoff (now %g) alone leaves a residual of about "
                "sqrt(cutoff), so lower it too"%cut)
    return msg


def certificate_scales(H):
    """(Hc, Hcd, up, rscale, e_id) for _certificate, as nhdmrg() forms
    them from H (see its docstring)."""
    Hd = H.get_dagger()
    terms = H.to_terms()
    rscale,e_id = _residual_scale(terms)
    up = _unit_scale_up(_max_abs_coef(terms))
    Hc,Hcd = (H,Hd) if up==1.0 else (up*H,up*Hd)
    return Hc,Hcd,up,rscale,e_id


# Certified pairs drawn from fresh starts, in a sector whose H conserves a
# further charge, before the one of smallest real part is taken.
NH_BLOCK_STARTS = 4

# Solves of nhdmrg_generalized that go on from the lambda of a certified pair,
# per try of ntries. The first certified one that is not lower ends them, so
# there is usually one.
GENERALIZED_DESCENTS = 5


def _free_charge(self,H,Hd):
    """None, or a list of product states (1-based site states) when H
    conserves a charge that the conserved sector of the chain does not fix
    (qndmrg.extra_charge, also when it cannot tell): the one of smallest
    Re <p|H|p> in each of the blocks where that is smallest. Every second
    start has most of its weight on one of them, since a block with few
    product states, as a polarized one, is seldom among the drawn ones."""
    sector = getattr(self,"conserved_sector",None)
    if not sector or self.itensor_version not in (3,"python"): return None
    from .multioperatortk.charge import chain_sites
    from .pyitensor import sector as sectortk
    from .pyitensor.autompo import AutoMPO
    from .pyitensor.qndmrg import extra_charge
    sector = sorted((str(k),int(v)) for k,v in sector.items())
    sites = chain_sites(self)
    build = lambda h: AutoMPO.from_terms(sites,
            sectortk.sector_terms(sites,sector,h.to_terms()))
    ampo = build(H)
    if extra_charge(sites,sector,ampo) is None: return None
    from .groundstate import BLOCK_PROBES,PRODUCT_BOUND_STATES
    if not BLOCK_PROBES: return []
    low = sectortk.lowest_product_state(sites,sector,build(0.5*H+0.5*Hd),
            PRODUCT_BOUND_STATES)
    blocks = sectortk.lowest_product_states_by_block(sites,sector,ampo,
            PRODUCT_BOUND_STATES,BLOCK_PROBES,low=low[:2])
    return [[int(x)+1 for x in p] for _,p in blocks or [low[:2]]]


def nhdmrg(self,H=None,krylovdim=20,restarts=2,tol=None,ntries=5):
    """Run non-Hermitian DMRG on a session-backend chain. Returns
    (energy,psil,psir) with energy the (complex) eigenvalue of smallest
    real part and psil/psir the biorthogonal left/right eigenvector MPS,
    normalized so that <psil|psir> = 1 (each tensor pair shares its site
    and link indices, so both behave as ordinary MPS individually).

    - H: operator to diagonalize (defaults to self.hamiltonian)
    - krylovdim/restarts: per-bond local Krylov-Schur effort, krylovdim
      vectors per Krylov build and `restarts` thick restarts (restarts+1
      builds); the outer DMRG sweeps (self.nsweeps) do the actual
      converging, so these stay small.
      itensor_version="julia_live" delegates the sweep to the real
      ITensorNHDMRG.jl package rather than to one of this codebase's own
      ports, where these two knobs don't map one-to-one -- krylovdim is
      forwarded, restarts is ignored (see mpsjulialive/nhdmrg.py's
      nhdmrg_attempt for why)
    - tol/ntries: eigen-residual certificate. The non-Hermitian "energy"
      is not a variational bound, so a (rare) stalled sweep can report a
      spurious value below the true spectrum with nothing else looking
      wrong; the only reliable convergence certificate is the pair of
      residuals ||H|psir> - E|psir>|| and ||Hdag|psil> - E*|psil>||. Both
      are checked: the right residual alone would accept a run whose
      anchored adjoint solve locked psil onto a *different* eigenstate,
      since <psil|H|psir>/<psil|psir> equals E identically whenever psir
      alone is an eigenvector. Each run starts from its own random MPS,
      so runs are re-drawn (up to ntries times) until the worse of the
      two relative residuals drops below tol, and the best run is
      returned regardless (converged runs sit at ~1e-14 while stalls sit
      at ~1e-1, so tol's exact value is uncritical). An attempt that
      fails outright (RuntimeError) is redrawn the same way; only when
      *every* attempt fails does this raise.
      "Relative" is to c + |E - e_id|, with e_id the summed coefficient of
      H's pure identity terms and c = min(1, the largest |coefficient| of
      the others): scale-covariant (H -> s*H scales both the residual and
      the denominator by s) and blind to a constant offset (which moves E
      and e_id together and leaves the residual vector alone), and exactly
      the old 1 + |E| for any H with no identity term and a largest
      coefficient of 1 or more, the case the ~1e-14/~1e-1 calibration
      above was measured on. The old 1 + |E| certified every state below
      s = tol/(2||h||) (2e-5 on a 6-site Heisenberg chain) and every
      unconverged run next to an offset of ~1e4 (2026-09-25b audit,
      finding 26). The warning prints this relative number.
      The residuals that decide the retries are formed with the MPS
      products and sums of the chain, truncated at maxm and cutoff, which
      is cheap and still tells a stall (~1e-1) from a converged run. The
      certificate of the pair returned is formed once more with nothing
      truncated (measure_exact): that one is stored as
      self._nh_last_residual = (residual, tol), with the backward error in
      self._nh_last_backward and the truncated number in
      self._nh_last_truncated, and it decides the warning. Where maxm
      limits the pair the truncated residual reads low, and the warning
      then names maxm as the cause (2026-12-18b hole hunt, finding 4).
      tol=None is CERTIFICATE_TOL (1e-4), or 5*sqrt(cutoff) when that is
      larger (certificate_tol); a tol given is used as it is.

    On itensor_version 2, 3 and "python" the session solves 2^k*H, the
    power of two mo_terms.h's unit_scale_up() takes from the largest
    |coefficient| of H's terms (exactly 1, i.e. the unscaled call, at a
    largest coefficient of 1 or more), and the energy is divided back
    exactly; psil/psir are the same eigenvectors either way. The local
    Krylov solver's thresholds (its 1e-13 breakdown, its 1e-10*(1+|lambda|)
    restart test) are absolute, calibrated at unit scale, and so were
    unconverged below s ~ 1e-13 on v3 (E0/s 0.24 to 2.7 off ED on a
    6-site chain) and in small units generally (finding 27); every other
    dmrg() already ran at that scale since the 2026-09-25 record, item 2.
    The session stores nothing of H: the energy handed back, e0 and every
    later reader (send_hamiltonian, NH-KPM) see H in the caller's units.
    The certificate's residuals are formed at the same 2^k on every
    backend (julia_live's solve itself is left in the caller's units).
    """
    if self.itensor_version not in (2,3,"python","julia_live"):
        raise NotImplementedError("nhdmrg requires itensor_version 2, 3, "
                "\"python\" or \"julia_live\" (got "
                +str(self.itensor_version)+"); use the Arnoldi route "
                "(get_excited_states) for the other backends")
    if self._session is None and self.itensor_version!="julia_live":
        # itensor_version 2/3 requested but the matching extension was
        # never compiled (sites.py's initialize() leaves _session None).
        # The two sibling entry points in this file and
        # groundstate.gs_energy_generalized all raise here; without this,
        # nhdmrg() alone died with an AttributeError on the
        # set_sweep_params call below. (julia_live legitimately has no
        # _session -- its state lives in the live Julia session.)
        raise RuntimeError(
            "nhdmrg needs a compiled ITensor extension for "
            "itensor_version="+str(self.itensor_version)+" but none is "
            "available for this chain -- run `python install.py "
            "--itensor-version=3`, or call chain.setup_python() / "
            "chain.setup_julia() to use a backend that needs no compiler")
    H = symbolic(self.hamiltonian if H is None else H)
    tol = certificate_tol(self,tol)
    Hd = H.get_dagger()
    terms = H.to_terms()
    rscale,e_id = _residual_scale(terms) # the certificate's, see docstring
    # H's unit scale, see the docstring (H's adjoint has the same
    # magnitudes, so one factor serves both); exactly 1.0 at a largest
    # coefficient of 1 or more
    up = _unit_scale_up(_max_abs_coef(terms))
    # the certificate's MPS algebra runs at that scale too, since it is
    # not free of units either: in the caller's units "python"'s own
    # H*psir is off in small units (||H psir||/s 2.662 and 3.195 against
    # 2.604 at s=1e-14 and 1e-16 on a 6-site chain, a residual floor of
    # 6e-9*s already at 1e-8), which read a pair whose energy is exact to
    # 5e-15 as a relative residual of 0.16 at s=1e-14 and 0.54 at 1e-16
    Hc,Hcd = (H,Hd) if up==1.0 else (up*H,up*Hd)
    if self.itensor_version=="julia_live":
        from .mpsjulialive.nhdmrg import nhdmrg_attempt
        attempt = lambda: nhdmrg_attempt(self,H,krylovdim=krylovdim,
                restarts=restarts)
    else:
        from .groundstate import sweep_cutoff
        self._session.set_sweep_params(self.maxm,self.nsweeps,sweep_cutoff(self),
                self.noise)
        self._session.set_verbose(self.verbose)
        self._session.set_mpomaxm(max(self.maxm,self.mpomaxm))
        terms_dag = Hd.to_terms()
        # the solve at unit scale, see the docstring
        if up!=1.0:
            terms = [(c*up,o) for c,o in terms]
            terms_dag = [(c*up,o) for c,o in terms_dag]
        def attempt():
            # the starts 0, 2, ... from the lowest blocks, the others random
            k = i//2 if i%2==0 else len(plans or [])
            more = ([plans[k]],) if k<len(plans or []) else ()
            energy,hl,hr = self._session.nhdmrg(terms,terms_dag,
                    int(krylovdim),int(restarts),*more)
            if up!=1.0: energy = energy/up # exact, a power of two
            return (energy,mps.MPS(self,cpp_handle=hl).copy(),
                    mps.MPS(self,cpp_handle=hr).copy())
    best = None
    last_error = None
    # A pair in a wrong block of a further charge has a residual of zero, so
    # with such a charge several certified pairs are compared.
    plans = _free_charge(self,H,Hd)
    want = 1 if plans is None else NH_BLOCK_STARTS
    certified = []
    for i in range(max(1,int(ntries))+want-1):
        # A failed attempt is treated as a bad random draw and redrawn,
        # the same way nhdmrg_generalized()'s own loop below does (see its
        # comment): an unlucky start can leave the two vectors
        # (near-)biorthogonally degenerate, which mpsjulialive/nhdmrg.jl's
        # nh_biorthogonal_pair rejects rather than dividing by ~0 --
        # exactly the class of failure ntries>1 exists for. Observed for
        # real on itensor_version="julia_live" with an asymmetric-hopping
        # chain (tests/test_nh_dmrg.py's nh_asymmetric_hopping_chain);
        # before this, one such draw aborted the whole call even though
        # the very next draw would have converged to ~1e-15.
        try:
            energy,psil,psir = attempt()
        except RuntimeError as e:
            last_error = e
            if self.verbose>0:
                print("nhdmrg attempt",i,"raised",repr(e),
                      "-- retrying with a fresh random start")
            continue
        # truncated, see the docstring: it decides the retries only
        resid = _certificate(Hc,Hcd,up,rscale,e_id,energy,psil,psir)
        if resid<tol:
            certified.append((resid,energy,psil,psir))
            if len(certified)>=want: break
            continue
        if best is None or resid<best[0]:
            best = (resid,energy,psil,psir)
        if self.verbose>0:
            print("nhdmrg attempt",i,"did not converge, relative residual",
                  resid)
    if certified: best = min(certified,key=lambda p: complex(p[1]).real)
    if best is None:
        # Carry the last attempt's own message and traceback through
        # (`from last_error`). Every backend raises RuntimeError for its
        # own reasons -- an ITensor Error() surfaces as one through
        # pybind11, pyitensor raises one for its guards -- so a
        # deterministic, non-retryable failure also lands here after
        # ntries identical tries. Stating only this driver's guess at the
        # cause would send the user tuning nsweeps/maxm/krylovdim for a
        # problem none of them affect.
        raise RuntimeError(
            "nhdmrg: every attempt (of "+str(ntries)+") failed. If the "
            "error below is a left/right pair that never became "
            "biorthogonalizable, raising nsweeps, maxm or krylovdim may "
            "help; otherwise it is not a convergence problem. Last "
            "attempt's error: "+repr(last_error)) from last_error
    truncated,energy,psil,psir = best
    # the verdict: the certificate with nothing truncated, see the docstring
    resid,b,kappa = measure_exact(self,Hc,Hcd,up,rscale,e_id,energy,psil,psir)
    self._nh_last_residual = (resid,tol) # read by gs_energy_nhdmrg
    # (backward error, kappa) of the same pair, backward_error(); read by
    # nhlevels.gs_energy_imaginary_time to choose between two failing pairs
    self._nh_last_backward = (b,kappa)
    # the number that decided the retries, which routes nhlevels
    self._nh_last_truncated = truncated
    if not (resid<tol):
        # a RuntimeWarning that names the certificate, the author's pick of
        # 2026-12-01 for every uncertified result (it was a print, which a
        # caller that filters or escalates warnings did not see)
        import warnings
        warnings.warn(uncertified_message(self,"nhdmrg",resid,tol,truncated,
                      ntries),RuntimeWarning,stacklevel=2)
    return energy,psil,psir


def nhdmrg_generalized(self,A,H=None,krylovdim=20,restarts=2,tol=None,
        ntries=5,lam0=None):
    """Non-Hermitian generalized-eigenvalue NH-DMRG: solves
    H|psi_R>=lambda*A|psi_R> for a possibly non-Hermitian H (defaults to
    self.hamiltonian) and a Hermitian positive-definite metric operator A
    (a MultiOperator, same calling convention as vev()/
    gs_energy_generalized()). Returns (lambda,psil,psir), the complex
    generalized eigenvalue of smallest real part and the biorthogonal
    left/right eigenvector MPS (<psil|psir>=1) -- same return convention
    as nhdmrg() above, generalizing it exactly the way
    gs_energy_generalized() generalizes gs_energy() (see
    pyitensor/nhdmrg.py's nhdmrg_generalized() for the self-consistent
    Lagrange-multiplier algorithm, now with a complex lambda and
    biorthogonal expectation values).

    Implemented for itensor_version="python" (pyitensor/nhdmrg.py's
    nhdmrg_generalized()), itensor_version=3 (mpscpp3/chain_session.h's
    Chain::nhdmrg_generalized, a line-for-line port of the same algorithm
    against this file's own nhdmrg_one_sweep instead of the hand-rolled
    Python one) and itensor_version="julia_live"
    (mpsjulialive/generalized.jl's get_gs_generalized_nhdmrg, the same
    outer loop wrapped around real ITensorNHDMRG.jl sweeps) -- mpscpp2 has
    no analogous session method yet.

    - krylovdim/restarts: per-bond local Krylov-Schur effort (same as nhdmrg(),
      including julia_live's own caveat about restarts being ignored there)
    - tol/ntries: eigen-residual certificate, same rationale as nhdmrg():
      the non-Hermitian generalized "eigenvalue" is not a variational
      bound, so both residuals ||H|psi_R>-lambda*A|psi_R>|| and
      ||H^dagger|psi_L>-conj(lambda)*A|psi_L>|| are checked (the right
      residual alone would accept a run whose anchored adjoint solve
      locked psi_L onto a *different* eigenstate, since
      <psi_L|H|psi_R>/<psi_L|A|psi_R> equals lambda identically whenever
      psi_R alone is a genuine eigenvector). Each attempt starts from its
      own fresh random MPS (same rationale as nhdmrg()); the best of up
      to ntries attempts is returned regardless of whether tol was met.
      The residuals carry the units of H and lambda those of H over A, so
      they are divided by c_H + |lambda - e_id/a_id|*s_A: c_H and e_id as
      in nhdmrg() (min(1, H's largest non-identity |coefficient|), and
      H's summed identity coefficient), a_id A's summed identity
      coefficient and s_A its largest |coefficient|. That is covariant
      under H -> s*H and invariant under A -> t*A (lambda -> lambda/t)
      and, for A = a_id*Id, under an offset of H; it is exactly nhdmrg()'s
      certificate at A = Id, and exactly the old 1 + |lambda| for an H
      with no identity term and a largest coefficient of 1 or more
      against an A whose largest coefficient is 1 (A = 1 + 0.2*Sz0, say).
      s_A is not capped at 1 the way c_H is: lambda*A has to come out in
      H's units whatever A's own. An A with no identity part cannot
      absorb H's constant, which then just counts towards c_H.
      As in nhdmrg(), the truncated residuals decide the retries, and the
      pair returned is measured once more with nothing truncated
      (_generalized_exact), which decides the warning and is kept as
      self._nh_last_generalized = (residual, tol); tol=None is
      certificate_tol()'s default.
    - After a certified pair the problem is solved again from a cold start at
      its lambda, until no lower real part comes out (not on julia_live).
      So a call takes at least two solves, also with ntries=1. Where A does
      not commute with H a lower level is looked for by imaginary time too
      (nhpencil.py, not on julia_live).
    - lam0: starting lambda estimate passed through unchanged to every
      attempt of the first pair (defaults to a data-driven guess seeded from each attempt's
      own fresh random state -- see pyitensor/nhdmrg.py's own default).

    On itensor_version 3 and "python" the session solves 2^k*H against
    the same A, the unit scale of nhdmrg() read from H's terms, with lam0
    carried into and lambda back out of those units exactly (see
    nhdmrg()'s docstring).
    """
    if self.itensor_version not in (3,"python","julia_live"):
        raise NotImplementedError(
            "nhdmrg_generalized is only implemented for "
            "itensor_version=3, 'python' or 'julia_live' so far -- call "
            "chain.setup_cpp(version=3), chain.setup_python() or "
            "chain.setup_julia() first")
    if self._session is None and self.itensor_version!="julia_live":
        # same "itensor_version==3 but no compiled extension" gap
        # gs_energy_generalized() guards against -- see its own comment.
        # (julia_live legitimately has no _session at all: its state lives
        # in the live Julia session instead.)
        raise RuntimeError(
            "nhdmrg_generalized needs a compiled ITensor v3 extension "
            "(itensor_version=3) but none is available for this chain -- "
            "run `python install.py --itensor-version=3`, or call "
            "chain.setup_python() to use the pure-Python backend instead")
    H = symbolic(self.hamiltonian if H is None else H)
    if H is None:
        raise RuntimeError("nhdmrg_generalized called before set_hamiltonian")
    tol = certificate_tol(self,tol)
    from . import multioperator
    A = multioperator.obj2MO(symbolic(A))
    Hd = H.get_dagger()
    terms = H.to_terms()
    terms_a = A.to_terms()
    # the certificate's scale, see the docstring
    rscale,shift,a_scale = _generalized_residual_scale(terms,terms_a)
    # H (not A) at unit scale, see nhdmrg(); lambda scales with H, and the
    # certificate's algebra runs at that scale too
    up = _unit_scale_up(_max_abs_coef(terms))
    Hc,Hcd = (H,Hd) if up==1.0 else (up*H,up*Hd)
    if self.itensor_version=="julia_live":
        from .mpsjulialive.nhdmrg import nhdmrg_generalized_attempt
        attempt = lambda lam0=lam0: nhdmrg_generalized_attempt(self,H,A,
                krylovdim=krylovdim,restarts=restarts,lam0=lam0)
    else:
        from .groundstate import sweep_cutoff
        self._session.set_sweep_params(self.maxm,self.nsweeps,sweep_cutoff(self),
                self.noise)
        self._session.set_verbose(self.verbose)
        self._session.set_mpomaxm(max(self.maxm,self.mpomaxm))
        terms_dag = Hd.to_terms()
        if up!=1.0:
            terms = [(c*up,o) for c,o in terms]
            terms_dag = [(c*up,o) for c,o in terms_dag]
        def attempt(lam0=lam0):
            if self.itensor_version=="python": # pyitensor accepts lam0=None directly
                # (a NaN stays NaN, i.e. unset, under the scaling)
                session_lam0 = None if lam0 is None else lam0*up
            else: # the compiled v3 binding takes a plain complex, NaN meaning "unset"
                session_lam0 = complex(float('nan'),0.0) if lam0 is None else lam0*up
            lam,hl,hr = self._session.nhdmrg_generalized(terms,terms_dag,
                    terms_a,int(krylovdim),int(restarts),lam0=session_lam0)
            if up!=1.0: lam = lam/up # exact, a power of two
            return (lam,mps.MPS(self,cpp_handle=hl).copy(),
                    mps.MPS(self,cpp_handle=hr).copy())
    def certificate(lam,psil,psir):
        # truncated, as in nhdmrg(): it decides the retries only
        lu = lam*up # the certificate at unit scale, as in nhdmrg()
        r = Hc*psir - lu*(A*psir)
        l = Hcd*psil - lu.conjugate()*(A*psil)
        return max(abs(r.dot(r))**0.5,abs(l.dot(l))**0.5)/(
                up*(rscale+abs(lam-shift)*a_scale))
    # Every A, also one that commutes with H: the sweeps see <psi|A|psi> of the
    # charge that they end in only, and meet a vector in the kernel of A only by
    # chance (2026-12-27 hole hunt, finding 14)
    a_min = complex(self.lowest_eigenvalue(A)).real
    if not a_min>1e-6*a_scale:
        raise RuntimeError("nhdmrg_generalized: the lowest eigenvalue "
                "of A is %g, so A is not positive definite"%a_min)
    if a_min<NEARLY_SINGULAR*a_scale:
        import warnings
        warnings.warn("nhdmrg_generalized: A is nearly singular, its "
                "lowest eigenvalue is %g, so a lower level can be "
                "missed; compare with mode='ED' on a small chain"%a_min,
                RuntimeWarning,stacklevel=2)
    best = None
    last_error = None
    for i in range(max(1,int(ntries))):
        # Each attempt's fresh random start (see docstring) can, on rare
        # unlucky draws, drive the biorthogonal pair into the metric A's
        # near-null-space -- nhdmrg_generalized()'s own guard against that
        # (both backends) raises RuntimeError rather than returning a
        # meaningless lambda. Treated the same as an ordinary
        # resid>=tol failure below (redraw and retry) rather than letting
        # it abort every remaining attempt -- exactly the class of "bad
        # random draw" ntries>1 exists to route around in the first
        # place; found via code review.
        try:
            lam,psil,psir = attempt()
        except RuntimeError as e:
            last_error = e
            if self.verbose>0:
                print("nhdmrg_generalized attempt",i,"raised",repr(e),
                      "-- retrying with a fresh random start")
            continue
        resid = certificate(lam,psil,psir)
        if best is None or resid<best[0]:
            best = (resid,lam,psil,psir)
        if resid<tol: break
        if self.verbose>0:
            print("nhdmrg_generalized attempt",i,"did not converge, "
                  "relative residual",resid)
    def by_imaginary_time(below): # nhpencil.py, from a random state
        from . import nhpencil
        a_mean = abs(_residual_scale(terms_a)[1])
        if not a_mean>1e-6*a_scale: a_mean = a_scale
        low = nhpencil.lower_pair(self,H,A,below,
                lambda l: rscale+abs(l-shift)*a_scale,
                _max_abs_coef(H.to_terms()),a_mean)
        if low is None: return None
        resid = certificate(*low)
        return (resid,)+tuple(low) if resid<tol else None
    searched = False
    if best is None and self.itensor_version!="julia_live":
        best = by_imaginary_time(float("inf"))
        searched = best is not None
    if best is None:
        # Same reasoning as nhdmrg()'s own all-attempts-failed message:
        # report the last attempt's actual error rather than asserting a
        # cause. The near-null-space guard (A not positive definite) is
        # only one of the ways an attempt can fail -- on julia_live the
        # left/right pair failing to biorthogonalize raises here too, and
        # has nothing to do with A -- so naming A unconditionally sent
        # users off to debug a perfectly good metric operator.
        raise RuntimeError(
            "nhdmrg_generalized: every attempt (of "+str(ntries)+") "
            "failed. If the error below is the near-null-space guard, A "
            "is likely not positive definite for this problem; if it is "
            "a left/right pair that never became biorthogonalizable, the "
            "metric is not the issue. Last attempt's error: "
            +repr(last_error)) from last_error
    # A pair of another charge has a residual of zero too, and no sweep
    # leaves the charge that the first one chose, at the lambda of a random
    # start. Where A commutes with H, a cold solve at the lambda found goes to
    # a lower one if there is; for another A it is only one more try.
    lowest = (not best[0]<tol or self.itensor_version=="julia_live"
              or searched)
    draws = 0
    while not lowest and draws<GENERALIZED_DESCENTS*max(1,int(ntries)):
        draws += 1
        try: lam,psil,psir = attempt(complex(best[1]))
        except RuntimeError: continue # a bad draw, as above
        resid = certificate(lam,psil,psir)
        if not resid<tol: continue
        lowest = not lam.real<best[1].real-tol*(rscale/a_scale
                +min(abs(lam-shift),abs(lam)))
        if not lowest and _generalized_exact(self,Hc,Hcd,A,lam*up,psil,psir
                )<tol*up*(rscale+abs(lam-shift)*a_scale):
            best = (resid,lam,psil,psir)
    if not lowest:
        import warnings
        warnings.warn("nhdmrg_generalized: whether another charge has a "
                "lower lambda than %s was not settled in %d more solves; "
                "raise ntries, nsweeps or maxm" % (best[1],draws),
                RuntimeWarning,stacklevel=2)
    if self.itensor_version!="julia_live" and not searched:
        # Where A does not commute with H the pair can be a higher one of the
        # same charge, which no solve at its lambda leaves (nhpencil.py)
        from . import nhpencil
        if not nhpencil.commutes(self,H,A):
            # any level is better than a pair that is none
            low = by_imaginary_time(best[1].real-tol*(rscale/a_scale
                     +min(abs(best[1]-shift),abs(best[1])))
                     if best[0]<tol else float("inf"))
            if low is not None: best = low
    truncated,lam,psil,psir = best
    resid = _generalized_exact(self,Hc,Hcd,A,lam*up,psil,psir)/(
            up*(rscale+abs(lam-shift)*a_scale))
    self._nh_last_generalized = (resid,tol)
    if not (resid<tol):
        import warnings # a RuntimeWarning, as nhdmrg()'s
        warnings.warn(uncertified_message(self,"nhdmrg_generalized",resid,
                      tol,truncated,ntries),RuntimeWarning,stacklevel=2)
    return lam,psil,psir


def _generalized_exact(self,Hc,Hcd,A,lu,psil,psir):
    """max(||(Hc - lu A) psir||, ||(Hcd - lu* A) psil||) with nothing
    truncated: the operator applied once, against b = 0, by
    mpsalgebra.residual_norm_untruncated (a zero b measured equal to the
    dense ||M x|| on v2, v3 and "python", the sketch of "python" 3e-5
    low). The three truncated operations of the retries read 6.6 to 12
    times low where maxm limits the pair (12 sites, A = 1 + 0.2 Sz_0,
    2026-12-18b hole hunt, finding 4). States that are not MPS take the
    MPS algebra, exact there."""
    if not (_is_mps(psil) and _is_mps(psir)):
        r = Hc*psir - lu*(A*psir)
        l = Hcd*psil - lu.conjugate()*(A*psil)
        return max(abs(r.dot(r))**0.5,abs(l.dot(l))**0.5)
    from .mpsalgebra import residual_norm_untruncated
    return max(residual_norm_untruncated(self,Hc - lu*A,psir,psir*0.0),
               residual_norm_untruncated(self,Hcd - lu.conjugate()*A,psil,
                                         psil*0.0))


def gs_energy_generalized_nhdmrg(self,A,**kwargs):
    """gs_energy_generalized-style entry point for a non-Hermitian
    self.hamiltonian: run nhdmrg_generalized() and store the right
    eigenvector as the chain's ground state wavefunction, mirroring
    gs_energy_nhdmrg()'s own wf0/nh_left_wf handling (including its unit
    normalization of wf0 -- nhdmrg_generalized()'s own psir carries
    <psil|psir>=1 biorthogonal normalization instead).

    Returns lambda, kept as self.lam_generalized; self.e0 is the pair's own
    biorthogonal energy <psil|H|psir>/<psil|psir>, which NH-KPM measures
    from, as on the Hermitian route (groundstate.gs_energy_generalized's
    docstring, and 2026-09-25b hole hunt, finding 8): e0 used to be lambda,
    which is not an energy of the state."""
    lam,psil,psir = nhdmrg_generalized(self,A,**kwargs)
    from .groundstate import _state_energy
    self.e0 = _state_energy(self,psir,left=psil)
    self.lam_generalized = lam
    wf0 = psir.normalize()
    if wf0 is None: wf0 = psir.copy()
    self.nh_left_wf = psil.copy() # left eigenvector, for biorthogonal use
    # the solve's own result: assigned, not injected (groundstate.
    # mark_injected() is for the public setters, and would make the next
    # gs_energy() hand this state to the session as the caller's)
    self.wf0 = wf0.copy()
    self._nh_left_for = self.wf0 # the right state psil pairs with, see gs_energy_nhdmrg
    self._gs_injected = None
    self._gs_supplied = False
    self.computed_gs = True
    from .groundstate import solver_key
    self._gs_solver_key = solver_key(self) # see groundstate.gs_is_current
    _record_hamiltonian_sent(self)
    return lam


def _record_hamiltonian_sent(self):
    """Put H on the session through groundstate's send-cache after an NH
    solve, so that ground_state_on_session() finds the solve's state
    current. NH-DMRG hands the session its terms per call and never set
    them as the session's Hamiltonian, so the next correlator found H
    missing, reset computed_gs and re-solved plain NH-DMRG over the state:
    a generalized one was discarded even on a chain solved first
    (|<wg|wf0>|^2 = 0.6877, e0 from lambda to the plain -1.596396 on a
    4-site chain), and a plain one cost a second solve. No NH reader needs
    more than this: NH-KPM hands the session its own terms and states, and
    CVM_explicit reads self.wf0, so the session holds no NH state to lose.
    julia_live has no session and no send-cache."""
    if getattr(self,"_session",None) is None: return
    from .groundstate import send_hamiltonian
    send_hamiltonian(self)


def gs_energy_nhdmrg(self,**kwargs):
    """gs_energy-style entry point: run NH-DMRG and store the right
    eigenvector as the chain's ground state wavefunction (the state
    observables like vev() act on), mirroring what the Arnoldi
    non-Hermitian branch of groundstate.gs_energy stores -- including its
    unit normalization of wf0 (nhdmrg()'s own psir carries <psil|psir>=1
    biorthogonal normalization instead, so it is renormalized here; the
    biorthogonal pair as such stays available through nhdmrg()).

    Unknown keywords are refused by groundstate.gs_energy before this call.

    H= is the exception, refused rather than ignored: the result is stored
    as the chain's state, and a pair solved for another operator is not
    the chain's ground state. It used to be accepted and stored with e0,
    the pair and the solver key, so the chain's own Hamiltonian's NH-KPM,
    finding H on the session, read the other operator's pair and energy
    (-1.836506+0.072051j against -1.596396 on a 4-site chain, 0.587 of the
    peak off; 2026-09-25b hole hunt, finding 9), and the Hermitian route
    already raised TypeError on the same keyword. nhdmrg(H=...) returns
    that pair without storing it."""
    if "H" in kwargs:
        raise TypeError("gs_energy(H=...): the ground state of an operator "
                "other than the chain's own Hamiltonian is not the chain's "
                "ground state, so it is not stored as one; nhdmrg(H=...) "
                "returns its (energy, psil, psir) without touching the "
                "chain, or set_hamiltonian(H) makes it the chain's own")
    known = ("krylovdim","restarts","tol","ntries")
    passed = {k:v for k,v in kwargs.items() if k in known}
    ignored = [k for k in kwargs if k not in known]
    if ignored and self.verbose>0:
        print("nhdmrg: ignoring keyword arguments",ignored,
              "(not NH-DMRG parameters)")
    e0,psil,psir = nhdmrg(self,**passed)
    return store_nh_pair(self,e0,psil,psir)


def store_nh_pair(self,e0,psil,psir):
    """Store a solved biorthogonal pair as the chain's ground state, the
    way every non-Hermitian gs_energy() route does (gs_energy_nhdmrg above,
    nhlevels.gs_energy_imaginary_time): e0, the unit-norm right state as
    wf0, the left one as nh_left_wf paired with it, and the residual of
    self._nh_last_residual, the exact certificate (measure_exact), as the
    unconverged mark. Returns e0."""
    self.computed_gs = True
    from .groundstate import solver_key
    self._gs_solver_key = solver_key(self) # see groundstate.gs_is_current
    self.e0 = e0
    # unit norm, matching the Arnoldi route's convention (MPS.normalize
    # returns a fresh normalized copy, or None for a degenerate state)
    wf0 = psir.normalize()
    self.wf0 = wf0 if wf0 is not None else psir.copy()
    self.nh_left_wf = psil.copy() # left eigenvector, for biorthogonal use
    # ...of this right state, the object itself, as groundstate.
    # mark_injected() does: anything that replaces self.wf0 (set_gs(), a
    # take of gs_energy(wf0=x, reconverge=False), restart()) unpairs the
    # two, and nonhermitian/kpm.py refuses an unpaired right state instead
    # of pairing it with a left state solved for another one
    self._nh_left_for = self.wf0
    resid,tol = self._nh_last_residual
    self._gs_unconverged = (self.wf0,resid,tol) if resid>=tol else None
    self._gs_injected = None
    self._gs_supplied = False # a solve's state, not the caller's
    _record_hamiltonian_sent(self)
    return self.e0
