import warnings

import numpy as np
from .excited import gram_smith
from .groundstate import ground_state_clone

# The largest penalty sector_gap tries, in units of the energy scale of H
# (_penalty_scale, the sum of the magnitudes of its coefficients, which
# bounds its spectral range by twice itself). For a charge A with
# integer spectrum that commutes with H, a penalty above twice the scale
# already makes the target sector the lowest; this leaves one doubling of
# margin.
PENALTY_SCALE_LIMIT = 4.0


# Numbers of particles, whose products have integer eigenvalues too, and the
# smallest part of its largest coefficient that the spacing of a charge is.
_NUMBERS = frozenset(("N","density","Nup","Ndn","Ntot","Nupdn"))
SPACING_TOL = 1e-3


def charge_spacing(A):
    """(g,cmax) of a charge A = sum_i c_i Q_i + const, Q_i the Sz of a site
    or a product of numbers of particles: the spacing g of its eigenvalues,
    the largest number of which every c_i is a multiple, and cmax the largest
    |c_i|. None for another A, and for coefficients with no common divisor
    above SPACING_TOL of the largest."""
    from .multioperatortk.canonical import canonical_dict
    from .multioperatortk.staticoperator import symbolic
    A = symbolic(A)
    if not hasattr(A,"op"): return None
    cs = []
    for fs,c in canonical_dict(A).items():
        fs = [f for f in fs if f[0]!="Id"]
        if not fs: continue # a constant moves no spacing
        pair = (len(fs)==2 and fs[0][1]==fs[1][1] and (fs[0][0],fs[1][0]) in
                (("Cdag","C"),("Cdagup","Cup"),("Cdagdn","Cdn")))
        if not (pair or (len(fs)==1 and fs[0][0]=="Sz")
                or all(f[0] in _NUMBERS for f in fs)): return None
        if abs(complex(c).imag)>1e-12*abs(c): return None
        cs.append(abs(complex(c)))
    if not cs: return None
    g,cmax = cs[0],max(cs)
    for c in cs[1:]: # Euclid, on real numbers
        while c>1e-8*cmax: g,c = c,abs(g-c*round(g/c))
    return (g,cmax) if g>SPACING_TOL*cmax else None


# Solves of one Hamiltonian, each from the state of the one before, that a
# gap makes until the energy settles (_solve).
GAP_SOLVES = 8


def _solve(mbo,mode,warn=True):
    """The ground-state energy of mbo, swept on from its state while the
    sweeps still move the energy. A gap compares particle numbers whose
    energies differ by little next to the top of a spectrum of bosons, and
    one schedule of v3 can leave a mixture of them."""
    from contextlib import nullcontext
    from . import groundstate
    # a solve that is followed by another one does not warn; in a sector the
    # checks of its blocks do
    sector = getattr(mbo,"conserved_sector",None)
    with nullcontext() if sector else groundstate.seed_solve(mbo):
        e = mbo.gs_energy(mode=mode)
        for _ in range(GAP_SOLVES-1):
            if _settled(mbo): break
            e = mbo.gs_energy(mode=mode,reconverge=True)
    if warn and not sector: _warn_unsettled(mbo)
    return e


def _settled(mbo):
    """Whether more sweeps are of no use: the energy converged, or the bond
    dimension limits it, or the solve has no certificate"""
    c = getattr(mbo,"gs_certificate",None)
    return (c is None or c["converged"] is not False
            or bool(c["truncation_limits"]))


def _warn_unsettled(mbo):
    from . import groundstate
    if getattr(mbo,"gs_certificate",None) is not None:
        groundstate.check_gs_convergence(mbo)


def sector_gap(self,A,d=1.,lagrange=None,info=False,mode="DMRG"):
    """Compute a gap in a sector that commutes with the Hamiltonian:
    E0(<A>+d) - E0(<A>), the lowest energy of h0 + lagrange*(A-<A>-d)^2
    minus the ground-state energy of h0. mode="DMRG"|"ED" picks the solver
    of both solves.

    A degenerate ground level can hold several eigenvalues of A, and <A>
    of the state returned is then no eigenvalue. The call warns, and the
    gap is the lowest energy of the sector reached minus E0.

    lagrange, by default the median coefficient of h0 (_penalty_start),
    is doubled while <A> misses the target, up to
    PENALTY_SCALE_LIMIT times the energy scale of h0, where the target
    sector of a conserved charge with integer spectrum is already the
    lowest; past it a RuntimeError names the <A> reached.

    The spacing of the eigenvalues of A is read from A when it is a sum of
    Sz and of numbers of particles (charge_spacing), so a density N/L with
    d = k/L gives the gap of N with d = k. For another A it is taken as 1,
    or as |d| when d is below 1, and a spacing much below that is not
    resolved."""
    # in units of the spacing, where every tolerance below is meant
    unit,cmax = charge_spacing(A) or 2*(abs(d) if 0<abs(d)<1 else 1.0,)
    if unit!=1.0:
        A = (1.0/unit)*A
        if lagrange is not None: lagrange = lagrange*unit**2
        d = d/unit
        if abs(d-np.round(d))<1e-6: d = np.round(d)
    mbo = ground_state_clone(self) # copy the object
    e0 = _solve(mbo,mode) # ground state energy
    n0 = mbo.vev(A,mode=mode).real # expectation value in the ground state
    var = mbo.vev(A*A,mode=mode).real-n0**2 # zero for an eigenstate of A
    if var>MIXED_N_TOL:
        warnings.warn("sector_gap: the ground state is not an eigenstate of "
                "A (<A> = %.6g, variance %.3g), so its sector is ambiguous: "
                "the ground level is degenerate between sectors, A does not "
                "commute with H, or the solve did not converge"
                % (n0*unit,var*unit**2),stacklevel=2)
    if lagrange is None:
        # per particle and not per spacing: the penalty of N_a + 1.05 N_b is
        # 400 times larger for one particle than for one spacing, which spoils
        # the solve on v3. A target that needs more takes the doublings
        lagrange = _penalty_start(mbo,e0)*(unit/cmax)**2
    return _penalty_gap(mbo,A,n0,e0,d,lagrange,info,mode,unit)


def _penalty_start(mbo,e0):
    """The first weight of the penalty, from the terms that move something
    (a hopping, a spin flip): the median over the sites of the largest of
    them on the site. A weight of 1 next to couplings of 1e-3 spoiled the gap
    on v3 (0.403 for 0.271 in units of the hopping), and next to couplings of
    1e3 it took ten more doublings. Neither a high barrier nor a long tail of
    small hoppings moves this value. A weight that is too small only costs
    doublings."""
    from . import groundstate
    from .multioperatortk.canonical import is_diagonal
    from .multioperatortk.staticoperator import symbolic
    h = symbolic(mbo.hamiltonian)
    if not hasattr(h,"to_terms"):
        return groundstate.energy_scale(mbo,e0)/max(len(mbo.sites),1)
    terms = h.to_terms()
    site = dict()
    for c,fs in terms:
        if all(is_diagonal(f[0]) for f in fs): continue
        for f in fs:
            if f[0]!="Id": site[f[1]] = max(site.get(f[1],0.0),abs(complex(c)))
    c = [x for x in site.values() if x>0]
    if not c: # fields and densities only
        c = [x for x in groundstate._moving_coefficients(terms) if x>0]
    return float(np.median(c)) if c else 1.0


def _penalty_gap(mbo,A,n0,e0,d,lagrange,info,mode,unit=1.0):
    """The penalty loop of sector_gap, on the copy mbo whose ground state
    has energy e0 and <A> = n0. unit*A is the charge of the caller."""
    from .multioperatortk.staticoperator import symbolic
    h0 = symbolic(mbo.hamiltonian) # get the Hamiltonian
    if lagrange is None: lagrange = _penalty_start(mbo,e0)
    # the scale of h0, read before the penalty is added to it
    lam_max = PENALTY_SCALE_LIMIT*_penalty_scale(mbo,e0)
    _penalty_energy(mbo,h0,A,n0+d,lagrange,lam_max,info,mode,unit)
    # <h0> and not the energy of the penalized H, which holds the penalty
    # when n0+d is not exactly an eigenvalue of A
    e1 = mbo.vev(h0,mode=mode).real
    return float(np.real(e1-e0)) # return the energy difference


def _penalty_scale(mbo,e0):
    """The scale of H that bounds the penalty: groundstate.energy_scale, and
    on bosons the sum of the norms of the terms, since N, A and Adag of a
    site of many levels have a norm above one"""
    from . import groundstate
    from .multioperatortk.staticoperator import symbolic
    scale = groundstate.energy_scale(mbo,e0)
    h = symbolic(mbo.hamiltonian)
    if getattr(mbo,"maxnb",None) is None or not hasattr(h,"op"): return scale
    from .pyboson.boson import SpinBosonChain # its sites are spins or bosons
    ed = SpinBosonChain(mbo.sites)
    def norm(f):
        M = ed._local(f[0],int(f[1]))
        return 1.0 if M is None else np.linalg.norm(M,2)
    return max(scale,sum(abs(complex(t[0]))*np.prod([norm(f) for f in t[1:]])
                         for t in h.op if any(f[0]!="Id" for f in t[1:])))


def _is_mixture(mbo,h1,A,e1,n1,tol,mode):
    """Whether the lowest state of h1, of energy e1 and <A> = n1, mixes
    sectors of an A that H conserves: A has a variance in it, and (A-n1)|psi>
    has the energy e1 too. Where H does not conserve A, as in a
    superconductor, that second state is higher."""
    if mbo.vev(A*A,mode=mode).real-n1**2<MIXED_N_TOL: return False
    phi = mbo.applyoperator(A-n1,mbo.get_gs(mode=mode),mode=mode)
    return mbo.vev(h1,wf=phi,mode=mode).real<float(np.real(e1))+tol


def _penalty_energy(mbo,h0,A,target,lagrange,lam_max,info,mode,unit=1.0):
    """The lowest energy of h0 + lagrange*(A-target)^2 once its lowest
    state has <A> within 0.1 of target, lagrange doubled up to lam_max.
    Leaves the penalized Hamiltonian on mbo. With pairing the sectors
    target-1 and target+1 can lie below the target one, and a mixture of
    them has <A> = target too (_is_mixture), and is refused below lam_max.
    unit*A is the charge of the caller, for the message."""
    B = A - target # operator for the Lagrange multiplier
    while True:
      h1 = h0 + lagrange*B*B # define a Hamiltonian that has a minimum at +d VEV
      mbo.set_hamiltonian(h1) # set the new Hamiltonian
      e1 = _solve(mbo,mode,warn=False) # lowest energy with the penalty
      n1 = mbo.vev(A,mode=mode).real # expectation value in that state
      if abs(n1-target)<1e-1:
          # a mixture of sectors that the sweeps do not separate has an
          # energy of neither, and a larger penalty separates them
          stuck = (not _settled(mbo) and
                   mbo.vev(A*A,mode=mode).real-n1**2>MIXED_N_TOL)
          if lagrange>=lam_max or not (stuck or _is_mixture(mbo,h1,A,e1,n1,
                  1e-3*lam_max/PENALTY_SCALE_LIMIT,mode)):
              if not getattr(mbo,"conserved_sector",None): _warn_unsettled(mbo)
              return e1
      if info: print("Not found yet, recomputing",target,n1)
      if lagrange>=lam_max:
          raise RuntimeError("sector_gap: the target <A> = %.6g was not "
                  "reached: with the penalty lambda = %.3g, %g times the "
                  "energy scale of H, the lowest state has <A> = %.6g. "
                  "Either the target is not an eigenvalue of A, A does not "
                  "commute with H, or the solve did not converge (raise "
                  "nsweeps or maxm)."
                  % (target*unit,lagrange/unit**2,PENALTY_SCALE_LIMIT/unit**2,
                     n1*unit))
      lagrange = min(2*lagrange,lam_max) # twice as big, up to the bound


# Two particle numbers belong to the ground level of charge_gap when their
# lowest energies differ by at most this fraction of the energy scale of H.
DEGENERACY_TOL = 1e-6
# <N> of the ground state farther than this from an integer (charge_gap), or
# a variance of A above it (sector_gap), means that the state mixes sectors.
MIXED_N_TOL = 1e-3


def _ground_particle_number(n0,mixed,d,nmax,in_level):
    """(N,members) of a ground level with <N> = n0 in the state solved: N the
    particle number of the level farthest from N+d, and members the ones
    found. in_level(m) says whether E0(m) is the ground energy. The scan goes
    from round(n0) to the side opposite to d, and one empty place does not
    end it: with an attraction the level can hold N-1 and N+1 and not N. When
    the state mixes sectors, round(n0) is itself checked."""
    nint = int(round(n0))
    step = -1 if d>0 else 1
    members = [] if mixed else [nint]
    m,last = (nint if mixed else nint+step),nint
    while 0<=m<=nmax and abs(m-last)<=2:
        if in_level(m):
            members.append(m)
            last = m
        m += step
    if not members: # the level is on the side of d only
        for m in (nint-step,nint-2*step):
            if 0<=m<=nmax and in_level(m): return m,[m]
        return nint,[nint]
    return members[-1],members


def _mixes_particle_numbers(mbo,Q,e0,n0,mode):
    """Whether the ground state of mbo mixes particle numbers of one level"""
    from . import groundstate
    return bool(_is_mixture(mbo,mbo.hamiltonian,Q,e0,n0,
                            1e-3*groundstate.energy_scale(mbo,e0),mode))


def _warn_ambiguous(n0,members,ref,d,tol):
    held = sorted(set(members))
    warnings.warn("get_charge_gap: the particle number of the ground "
            "level is ambiguous (<N> = %.6g, and N = %s within %.2g of its "
            "energy); the gap is E0(%d) - E0(%d), from N = %d, the "
            "particle number of the level farthest from the target"
            % (n0,", ".join(map(str,held)),tol,ref+d,ref,ref),stacklevel=4)


def _penalty_charge_gap(mbo,Q,n0,e0,d,nmax,lagrange,info,mode):
    """The penalty route of charge_gap: E0(N+d) - e0 with N an integer of
    the ground level (_ground_particle_number), whose lowest energy is within
    DEGENERACY_TOL of e0. A level that holds N and N+1 then gives 0 for
    d = +1 and for d = -1, whatever superposition the solver returned."""
    from . import groundstate
    from .multioperatortk.staticoperator import symbolic
    h0 = symbolic(mbo.hamiltonian)
    if lagrange is None: lagrange = _penalty_start(mbo,e0)
    # both read before any penalty; the norms of the boson operators bound
    # the penalty and would make the window of a degenerate level too wide
    lam_max = PENALTY_SCALE_LIMIT*_penalty_scale(mbo,e0)
    tol = DEGENERACY_TOL*groundstate.energy_scale(mbo,e0)
    def energy(m):
        return _penalty_energy(mbo,h0,Q,m,lagrange,lam_max,info,mode)
    def in_level(m): return float(np.real(energy(m)-e0))<=tol
    ref,members = int(round(n0)),[int(round(n0))]
    if d!=0:
        mixed = _mixes_particle_numbers(mbo,Q,e0,n0,mode)
        ref,members = _ground_particle_number(n0,mixed,d,nmax,in_level)
    _check_target(ref,d,nmax)
    e1 = energy(ref+d)
    # the level may also hold the particle number next to N on the side of
    # d, which leaves the reference as it is but makes N ambiguous; for
    # |d| = 1 that is the target itself
    if d!=0 and members==[ref]:
        nd = ref+(1 if d>0 else -1)
        if float(np.real((e1 if abs(d)==1 else energy(nd))-e0))<=tol:
            members = members+[nd]
    if len(members)>1 or abs(n0-ref)>MIXED_N_TOL:
        _warn_ambiguous(n0,members,ref,d,tol)
    return float(np.real(e1-e0))


def _sector_particle_number(self,sector,n0,mixed,d,nmax,e0,mode,
                            charge="Nf"):
    """The N of charge_gap in a sector that does not fix it (Sz alone, a
    parity), solved at each N in the sector."""
    from . import groundstate
    from .multioperatortk.charge import sector_dimension
    tol = DEGENERACY_TOL*groundstate.energy_scale(self,e0)
    def in_level(m):
        t = dict(sector,**{charge:m})
        if not 0<=m<=nmax or sector_dimension(self,t)==0: return False
        c = self.clone()
        c.set_conserved_sector(**t)
        return float(np.real(_solve(c,mode)-e0))<=tol
    ref,members = _ground_particle_number(n0,mixed,d,nmax,in_level)
    if members==[ref]:
        for k in (1,2): # N and N+1 share an Sz next to a local moment
            nd = ref+(k if d>0 else -k)
            if in_level(nd):
                members = members+[nd]
                break
    if len(members)>1 or abs(n0-ref)>MIXED_N_TOL:
        _warn_ambiguous(n0,members,ref,d,tol)
    return ref


def charge_gap(self,Q,nmax,d=1,lagrange=None,info=False,mode="DMRG",
               charge="Nf"):
    """E0(N+d) - E0(N) for the particle number Q = sum of the densities of
    a chain that holds up to nmax particles, N the particle number of its
    ground state and charge its name as a conserved sector ("Nb" on
    bosons). When the ground level holds several particle numbers
    (a zero mode, N and N+1 at one energy, or an attraction, N and N+2), N
    is the one of them farthest from N+d, so that E0(N+d) - E0(N) is the
    energy to add d particles to the ground level: 0 for d = +1 or -1 when
    the level holds N and N+1. The call then warns that N is ambiguous.
    Unless the sector fixes N, this takes one more solve per particle number
    checked, two of them where the level holds one.

    d must be an integer, since N has integer eigenvalues, and N+d must lie
    in 0..nmax; anything else raises ValueError before any solve of N+d.
    Without a conserved sector this is sector_gap's penalty route, with its
    lagrange and info. With one, the penalty cannot move the charge, so the
    chain is solved directly in the shifted sector: Nf+d, and when the
    sector fixes other charges too, every value of them that d particles can
    reach (Sz+d-2k in 2*Sz units, k = 0..|d|, for electrons), keeping the
    lowest energy. A sector that does not fix N (Sz alone, a parity) takes N
    from its ground level and adds Nf = N+d, so H must conserve N there."""
    if not _is_integer(d):
        raise ValueError("get_charge_gap: d=%r is not an integer; the "
                "particle number has integer eigenvalues, so N+d is never "
                "reached" % (d,))
    d = int(round(float(np.real(d))))
    sector = dict(getattr(self,"conserved_sector",None) or {})
    if charge in sector:
        n0 = sector[charge]
        _check_target(n0,d,nmax)
        e0 = _solve(ground_state_clone(self),mode)
        return _shifted_sector_gap(self,sector,n0,d,nmax,e0,mode,charge)
    mbo = ground_state_clone(self)
    e0 = _solve(mbo,mode)
    n0 = mbo.vev(Q,mode=mode).real
    if not sector: # the penalty route
        return _penalty_charge_gap(mbo,Q,n0,e0,d,nmax,lagrange,info,mode)
    ref = int(round(n0))
    if d!=0:
        mixed = _mixes_particle_numbers(mbo,Q,e0,n0,mode)
        ref = _sector_particle_number(self,sector,n0,mixed,d,nmax,e0,mode,
                                      charge)
    _check_target(ref,d,nmax)
    return _shifted_sector_gap(self,sector,ref,d,nmax,e0,mode,charge)


def _is_integer(d):
    try: x = complex(d)
    except (TypeError,ValueError): return False
    return x.imag==0.0 and np.isfinite(x.real) and x.real==round(x.real)


def _check_target(n0,d,nmax):
    if not 0<=n0+d<=nmax:
        raise ValueError("get_charge_gap: the ground state has N = %d, and "
                "N+d = %d is outside 0..%d, the particle numbers this "
                "chain can hold" % (n0,n0+d,nmax))


def _added_charges(self,sector,d,charge):
    """What d particles add to the charges of the sector, as {name: change}:
    one entry per combination of the changes that one particle makes on the
    sites (up and down electrons), in every charge that the sector fixes"""
    from .multioperatortk.charge import chain_sites
    names = tuple(sorted(sector))
    k,sites = names.index(charge),chain_sites(self)
    one = set()
    for i in range(1,sites.length()+1):
        qs = [sites.state_charge(i,st,names) for st in range(1,sites.dim(i)+1)]
        one |= {tuple(y-x for x,y in zip(a,b)) for a in qs for b in qs
                if b[k]-a[k]==1}
    out = {(0,)*len(names)}
    for _ in range(abs(d)):
        out = {tuple(x+y for x,y in zip(a,b)) for a in out for b in one}
    return [{n:x if d>0 else -x for n,x in zip(names,q)} for q in sorted(out)]


def _shifted_sector_gap(self,sector,n0,d,nmax,e0,mode,charge="Nf"):
    """The lowest energy over the sectors d particles reach from the
    sector with n0 of them, minus e0, each solved on a copy."""
    from .multioperatortk.charge import sector_dimension, shifted
    sector = dict(sector,**{charge:n0})
    names,targets = tuple(sorted(sector)),[]
    for dq in _added_charges(self,sector,d,charge):
        t = shifted(self,sector,names,[dq[k] for k in names])
        if t not in targets and sector_dimension(self,t)>0: targets.append(t)
    if not targets:
        raise ValueError("get_charge_gap: no sector with N = %d that %d "
                "particles reach from %s exists on this chain"
                % (n0+d,d,sector))
    energies = []
    for t in targets:
        c = ground_state_clone(self)
        c.set_conserved_sector(**t)
        energies.append(_solve(c,mode))
    return float(np.real(min(energies,key=np.real)-e0))
