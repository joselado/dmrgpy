import numpy as np
from .excited import gram_smith

# The largest penalty sector_gap tries, in units of the energy scale of H
# (groundstate.energy_scale, the sum of the magnitudes of its coefficients,
# which bounds its spectral range by twice itself). For a charge A with
# integer spectrum that commutes with H, a penalty above twice the scale
# already makes the target sector the lowest; this leaves one doubling of
# margin.
PENALTY_SCALE_LIMIT = 4.0


def sector_gap(self,A,d=1.,lagrange=1.0,info=False,mode="DMRG"):
    """Compute a gap in a sector that commutes with the Hamiltonian:
    E0(<A>+d) - E0(<A>), the lowest energy of h0 + lagrange*(A-<A>-d)^2
    minus the ground-state energy of h0. mode="DMRG"|"ED" picks the solver
    of both solves.

    lagrange is doubled while <A> misses the target, up to
    PENALTY_SCALE_LIMIT times the energy scale of h0, where the target
    sector of a conserved charge with integer spectrum is already the
    lowest; past it a RuntimeError names the <A> reached."""
    mbo = self.copy() # copy the object
    e0 = mbo.gs_energy(mode=mode) # ground state energy
    n0 = mbo.vev(A,mode=mode).real # expectation value in the ground state
    return _penalty_gap(mbo,A,n0,e0,d,lagrange,info,mode)


def _penalty_gap(mbo,A,n0,e0,d,lagrange,info,mode):
    """The penalty loop of sector_gap, on the copy mbo whose ground state
    has energy e0 and <A> = n0."""
    from . import groundstate
    h0 = mbo.hamiltonian # get the Hamiltonian
    # the scale of h0, read before the penalty is added to it
    lam_max = PENALTY_SCALE_LIMIT*groundstate.energy_scale(mbo,e0)
    B = A - n0 - d # operator for the Lagrange multiplier
    while True:
      h1 = h0 + lagrange*B*B # define a Hamiltonian that has a minimum at +d VEV
      mbo.set_hamiltonian(h1) # set the new Hamiltonian
      e1 = mbo.gs_energy(mode=mode) # lowest energy with the penalty
      n1 = mbo.vev(A,mode=mode).real # expectation value in that state
      if abs(n1-n0-d)<1e-1: break # break the loop
      if info: print("Not found yet, recomputing",n0,n1,d)
      if lagrange>=lam_max:
          raise RuntimeError("sector_gap: the target <A> = %.6g was not "
                  "reached: with the penalty lambda = %.3g, %g times the "
                  "energy scale of H, the lowest state has <A> = %.6g. "
                  "Either the target is not an eigenvalue of A, A does not "
                  "commute with H, or the solve did not converge (raise "
                  "nsweeps or maxm)."
                  % (n0+d,lagrange,PENALTY_SCALE_LIMIT,n1))
      lagrange = min(2*lagrange,lam_max) # twice as big, up to the bound
    return float(np.real(e1-e0)) # return the energy difference


def charge_gap(self,Q,nmax,d=1,lagrange=1.0,info=False,mode="DMRG"):
    """E0(N+d) - E0(N) for the particle number Q = sum of the densities of
    a fermionic chain with nmax modes, N the particle number of its
    ground state.

    d must be an integer, since N has integer eigenvalues, and N+d must lie
    in 0..nmax; anything else raises ValueError before any solve of the
    gap. Without a conserved sector this is sector_gap's penalty route,
    with its lagrange and info. With one, the penalty cannot
    move the charge, so the chain is solved directly in the shifted
    sector: Nf+d, and when the sector also fixes Sz (in 2*Sz units, each
    electron adds +1 or -1) every Sz' = Sz+d-2k, k = 0..|d|, that d
    electrons can reach, keeping the lowest energy. A sector that fixes Sz
    alone takes N from its ground state and adds Nf = N+d, so H must
    conserve N there."""
    if not _is_integer(d):
        raise ValueError("get_charge_gap: d=%r is not an integer; the "
                "particle number has integer eigenvalues, so N+d is never "
                "reached" % (d,))
    d = int(round(float(np.real(d))))
    sector = dict(getattr(self,"conserved_sector",None) or {})
    if "Nf" in sector:
        n0 = sector["Nf"]
        _check_target(n0,d,nmax)
        e0 = self.copy().gs_energy(mode=mode)
        return _shifted_sector_gap(self,sector,n0,d,nmax,e0,mode)
    mbo = self.copy()
    e0 = mbo.gs_energy(mode=mode)
    n0 = mbo.vev(Q,mode=mode).real
    _check_target(int(round(n0)),d,nmax)
    if not sector: # the penalty route
        return _penalty_gap(mbo,Q,n0,e0,d,lagrange,info,mode)
    return _shifted_sector_gap(self,sector,int(round(n0)),d,nmax,e0,mode)


def _is_integer(d):
    try: x = complex(d)
    except (TypeError,ValueError): return False
    return x.imag==0.0 and np.isfinite(x.real) and x.real==round(x.real)


def _check_target(n0,d,nmax):
    if not 0<=n0+d<=nmax:
        raise ValueError("get_charge_gap: the ground state has N = %d, and "
                "N+d = %d is outside 0..%d, the particle numbers this "
                "chain can hold" % (n0,n0+d,nmax))


def _shifted_sector_gap(self,sector,n0,d,nmax,e0,mode):
    """The lowest energy over the sectors d electrons reach from the
    sector (n0, sector["Sz"]), minus e0, each solved on a copy."""
    targets = []
    n1 = n0+d
    if "Sz" in sector:
        norb = nmax//2 # spinful: two modes per orbital
        for k in range(abs(d)+1):
            sz = sector["Sz"]-abs(d)+2*k
            nup,ndn = (n1+sz)//2,(n1-sz)//2
            if (n1+sz)%2==0 and 0<=nup<=norb and 0<=ndn<=norb:
                targets.append(dict(Nf=n1,Sz=sz))
    else:
        targets.append(dict(Nf=n1))
    if not targets:
        raise ValueError("get_charge_gap: no sector with N = %d and an Sz "
                "that %d electrons reach from Sz = %d exists on this chain"
                % (n1,d,sector["Sz"]))
    energies = []
    for t in targets:
        c = self.copy()
        c.set_conserved_sector(**t)
        energies.append(c.gs_energy(mode=mode))
    return float(np.real(min(energies)-e0))
