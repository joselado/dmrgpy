"""The correction vector by a direct solve of the resolvent: y solving

    (z - H) y = b,    z = E0 + omega + i eta,   b = B|GS>,

by two-site sweeps on a complex MPS y, and the resolvent element
G = <a|y> with a = A^dagger|GS>. This is the solve of submode="CVM_explicit"
on "python" (cvmexplicit.py, through the session's resolvent_correlator), and
mpscpp3/chain_session.h's Chain::resolvent_correlator is its port.

At bond (i,i+1) the two-site tensor theta of y solves the projected problem
z theta - H_eff theta = P[b], with H_eff from the environments of H alone
and P[b] from the overlap environments <y|b> (implicit._galerkin_sweep with
a0 = z, c0 = -1). Nothing builds an MPO of z - H, and b enters only through
P[b], so b is used as it is, exactly applied and never compressed. For a
Hermitian H the local problem is solved by Lanczos (implicit.lanczos_fom),
and GMRES stays for a non-Hermitian H, in cycles of GMRES_CYCLE vectors that
get longer when they gain little (implicit.gmres). Measured on 12 sites of a Kondo
chain at cvm_maxm 32 and 48, at equal weights: near a pole (omega 0.3)
Lanczos took 190 products with H_eff per local solve and 23 s and 28 s,
GMRES(30) 252 products and 34 s and 40 s; away from it (omega 0) Lanczos
took 4.4 s and 7.7 s and GMRES 2.7 s and 4.2 s, since Lanczos then paid
two passes; it now keeps its Krylov basis (implicit.FOM_BASIS_BYTES) and
pays one, which halves its products. Im
z != 0 keeps every local problem regular, |z - E| >= eta for every Ritz
value E.

The solve is not variational: at a bond dimension too small for y the
weight can come out too high (3.5 times the exact one at 12 sites and
chi=8) as well as too low. Two numbers say how far it is from converged.
The change of the requested quantity between the last two sweeps
measures the sweeps, and 100 times the sum of the discarded weights of
the two-site splits of the last sweep estimates the relative error from
the bond dimension (measured against ED on a Kondo chain: 1.1 to 49
times the true error on 8 to 14 sites, 330 to 2000 times on 16 sites).
The change between sweeps says nothing about the bond dimension.

Every array goes through the backend namespace (backend.xp), so this runs
on the GPU as well; only the Lanczos tridiagonal and scalars come back to
the host.
"""

import time

import numpy as np

from . import backend as bk
from .implicit import _fresh_copy, _galerkin_sweep
from .mpsalgebra import inner
from .mpscontainer import _link_at

# The relative change of the monitored quantity that ends the sweeps is
# this fraction of the tolerance of the method, and the same fraction
# decides the warning on the sweeps.
SWEEP_FRACTION = 0.1
# 100 times the sum of the discarded weights of the last sweep is the
# estimate of the relative error from the bond dimension.
DISCARDED_FACTOR = 100.0
# The relative residual of the local solves of a sweep, the default of
# resolvent_solve's local_tol (local_tolerance). For the Lanczos solves of
# a Hermitian H it is LOCAL_TOL_RATIO times the tolerance tol of the
# sweeps, within [LOCAL_TOL_GMRES, LOCAL_TOL]: 1e-8 at the default
# cvm_weight_tol of 1e-2. The sweeps stop on a change of 0.1*tol, so the
# old fixed 1e-10 was far below what they read: 1e-8 moved the weight by
# 1e-9 to 2e-6 relative at 20 sites and saved 15% to 30%, 1e-7 still kept
# the same sweeps, and 1e-6 doubled the sweeps at a hard frequency
# (2026-12-06). The ratio keeps that margin of 1e5 below the sweep stop
# at a smaller tol. GMRES, for a non-Hermitian H, was not measured and
# keeps 1e-10.
LOCAL_TOL = 1e-8
LOCAL_TOL_RATIO = 1e-6
LOCAL_TOL_GMRES = 1e-10
# The vectors of one cycle of that GMRES. On the thermal correlator of 4 sites
# with loss cycles of 100 took 5760 products for a frequency, and cycles of 30
# took 8424, for the same value to 1e-11.
GMRES_CYCLE = 100


def local_tolerance(tol, hermitian):
    """The residual of the local solves of a sweep of tolerance tol."""
    if not hermitian:
        return LOCAL_TOL_GMRES
    return min(LOCAL_TOL, max(LOCAL_TOL_GMRES, LOCAL_TOL_RATIO * tol))
# The sweeps after which an unconverged solve expands its bonds before each
# further one (resolvent_solve's widen).
WIDEN_AFTER = 3
# Whether resolvent_correlator starts the solve at z from the solution at
# the z before it, when the two are neighbours (warm_neighbour).
WARM_START = True


def warm_neighbour(z_prev, z):
    """Whether the solution at z_prev is a start for the solve at z: Im z
    of the same sign, and |z - z_prev| at most |Im z|, the broadening, so
    the two resolvents differ by less than the width of a line."""
    if z_prev is None or not WARM_START:
        return False
    z_prev, z = complex(z_prev), complex(z)
    return (np.sign(z.imag) == np.sign(z_prev.imag) and
            abs(z - z_prev) <= abs(z.imag))


def certified(rec, tol):
    """Whether a record of resolvent_solve passes its own certificate, the
    test cvmexplicit.py reads: DISCARDED_FACTOR times the discarded weight
    of the last sweep at most tol, and the last change at most
    SWEEP_FRACTION*tol. A record with no sweep is not certified."""
    if not rec["discarded"] or rec["change"] is None:
        return False
    return (DISCARDED_FACTOR * rec["discarded"][-1] <= tol and
            rec["change"] <= SWEEP_FRACTION * tol)


def _norm(mps):
    return float(np.sqrt(abs(complex(inner(mps, mps)))))


def resolvent_solve(H, b, a, z, maxdim, cutoff, nsweeps, tol, hermitian,
                    monitor="imag", local_tol=None, maxiter=None,
                    krylov=GMRES_CYCLE, min_sweeps=2, y0=None, expand=None,
                    charges=None, cache=None, widen=None):
    """y solving (z - H) y = b by two-site sweeps, and the record of the
    solve. b and a are MPS on the sites of the MPO H; a may be b itself.

    The start is b made canonical and truncated to maxdim, or y0 when it
    is given (the solution at a neighbouring z). expand, when given, is a
    function applied to the cold start after that canonicalization (the
    start rule of a site-skipping H, Chain.resolvent_correlator): a
    global subspace expansion before it was removed again by the
    truncation, and the sweeps stayed where b left them. A sweep is a
    right and a left half sweep. After each sweep G = <a|y> is formed; the
    sweeps stop after at least `min_sweeps` once the relative change of
    the monitored quantity, Im G for monitor="imag" and G for "complex",
    is at most SWEEP_FRACTION*tol, or after nsweeps. The change is
    relative to |q| with a floor of 1e-10 |a||b|/|Im z|, the largest |G|
    can be, so a quantity that is zero by symmetry does not keep the
    sweeps going.

    charges, a blocks.PlainCharges, lets the sweeps run on charge blocks
    when b has one value of a conserved charge (blockresolvent.py); cache is a dict the caller keeps while H and b
    are the same. The first sweep after an expansion stays dense, since the
    block form would cut the directions that carry no weight yet.

    widen, a function that returns y with more bond directions, is applied
    before every sweep from WIDEN_AFTER on while the bonds of y are below
    maxdim. Each split cuts y to its own rank, and where that is small (a
    state of one particle has rank 2) the next bond sees one mode of its
    surroundings only. The problem is indefinite for z inside the spectrum,
    and the sweeps then wander: 5e-2 off after 10 of them on 6 sites, 4e-13
    after one with the expansion.

    Returns (y, record), y with its orthogonality centre on site 1 and
    record a dict: "G" (the final <a|y>), "G_sweeps" (per sweep),
    "change" (the last relative change, None after one sweep),
    "discarded" (sum of the discarded weights of each sweep's two-site
    splits, per sweep), "solves", "at_cap", "matvecs" and "seconds" (per
    sweep), "sweeps", "bnorm" and "anorm", and "redo_solves",
    "redo_at_cap", "redo_matvecs" and "redo_seconds", the cost of a warm
    solve that resolvent_correlator dropped before this one (0 here)."""
    if maxiter is None:
        maxiter = 2000 if hermitian else 1000
    if local_tol is None:
        local_tol = local_tolerance(tol, hermitian)
    z = complex(z)
    bnorm = _norm(b)
    anorm = bnorm if a is b else _norm(a)
    rec = dict(G=0j, G_sweeps=[], change=None, discarded=[], solves=[],
               at_cap=[], matvecs=[], seconds=[], sweeps=0, bnorm=bnorm,
               anorm=anorm, redo_solves=0, redo_at_cap=0, redo_matvecs=0,
               redo_seconds=0.0)
    if bnorm == 0.0 or anorm == 0.0:  # (z - H)^-1 0 = 0, and <0|y> = 0
        return b.copy(), rec
    floor = 1e-10 * anorm * bnorm / max(abs(z.imag), 1e-300)
    y = _fresh_copy(b if y0 is None else y0)
    n = y.length()
    y.position(n)
    y.position(1, cutoff=cutoff, maxdim=maxdim)
    blocky = None
    on_blocks = (charges is not None and not bk.is_device()
                 and bk.pad_bonds() is None)
    gm = None if hermitian else krylov
    if on_blocks:
        from . import blockresolvent
        cache = {} if cache is None else cache
        blocky = blockresolvent.start(y, b, H, z, cutoff, maxdim, charges,
                                      cache, bra=a, strict=True, krylov=gm)
    if expand is not None and y0 is None and blocky is None:
        start = y
        y = expand(y)
        expanded = y is not start
    else:
        expanded = False
    prev = None
    for k in range(int(nsweeps)):
        t0 = time.time()
        stats = dict(solves=0, matvecs=0, at_cap=0, discarded=0.0)
        if (widen is not None and k >= WIDEN_AFTER and
                max(_link_at(y, i, i + 1).dim for i in range(1, n)) < maxdim):
            # a dense sweep: the block form would drop the new directions
            y, blocky, on_blocks = widen(y), None, False
        if on_blocks and blocky is None and k == int(expanded):
            blocky = blockresolvent.start(y, b, H, z, cutoff, maxdim, charges,
                                          cache, bra=a, krylov=gm)
        if blocky is not None:
            blocky.sweep(y, cutoff, maxdim, local_tol, maxiter, stats)
        else:
            _galerkin_sweep(y, b, H, z, -1.0, 1.0, 0.0, cutoff, maxdim,
                            local_tol, krylov, maxiter, stats=stats,
                            hermitian=hermitian)
        G = complex(inner(a, y))
        rec["G_sweeps"].append(G)
        rec["discarded"].append(stats["discarded"])
        rec["solves"].append(stats["solves"])
        rec["at_cap"].append(stats["at_cap"])
        rec["matvecs"].append(stats["matvecs"])
        rec["seconds"].append(time.time() - t0)
        rec["sweeps"] = k + 1
        rec["G"] = G
        q = G.imag if monitor == "imag" else G
        if prev is not None:
            rec["change"] = abs(q - prev) / max(abs(q), floor)
            if k + 1 >= min_sweeps and rec["change"] <= SWEEP_FRACTION * tol:
                break
        prev = q
    return y, rec
