"""The levels of smallest real part of H|x> = lambda A|x> for a non-Hermitian
H and a Hermitian positive metric A that does not commute with it, by
imaginary time.

nhdmrg.nhdmrg_generalized() takes the lowest level of H - lambda A at its
running lambda. When A commutes with H the two problems share their
eigenvectors, and a second solve at the lambda found settles the lowest
charge. Otherwise the eigenvalue mu(lambda) of H - lambda A is no monotonic
function of lambda for a non-Hermitian H, and the iteration can rest at a
higher pair of the pencil, whose residual is zero.

e^{-tau K} with K = A^-1 H has no such trap: the level of smallest real part
grows fastest whatever the start. K is no MPO, but the Cayley step of
nhlevels.py needs none,

    x -> (1 + b(K-s))^-1 (1 - b(K-s)) x = 2 (A + b(H - sA))^-1 A x - x,

one linear solve (applyinverse) per step. A Rayleigh-Ritz of the pencil in the
last states names the levels, with the residual of each, and the lowest ones
are followed one by one with resolvents at their own lambda, as
nhlevels._resolve_low does.
"""

import warnings

import numpy as np

from . import mps
from .algebra import smalleig
from .nhlevels import GRAM_FLOOR, LOW_DTS, LOW_NSNAP, _combine, _gram

STEPS = 12    # of the growing grid, by factors of 1.7
B0 = 0.02     # its first b, in units of the mean of A over the unit of H
B_MAX = 3.0   # the largest b there; above it a level far in Im gains nothing
LONG = 14     # further steps at B_MAX
NSNAP = 12    # states of the Rayleigh-Ritz
LOWEST = 2      # Ritz values followed by their real part
CANDIDATES = 4  # and by how far below it their level can lie
SOLVE_TOL = 1e-7  # relative residual of the linear solves
COMMUTE_TOL = 1e-9  # ||[H,A]x|| of a random x over the coefficients of [H,A]
CONVERGED = 1e-6  # relative residual of a level that is taken
NEGATIVE = 1e-5  # an eigenvalue of A in the span, over the largest one, that is
                 # not the rounding of the Gram matrices


class _NotPositive(Exception):
    """A has a negative average, so it is no metric"""


def commutes(self, H, A):
    """Whether H and A commute: from the terms, or on a random state, since
    canonical.py does not see that a total charge commutes with a hopping"""
    from .mpsalgebra import residual_norm_untruncated
    C = (H*A - A*H).simplify()
    if C.is_zero(): return True
    x = _unit_state(mps.random_mps(self))
    size = sum(abs(c) for c, _ in C.to_terms())
    return residual_norm_untruncated(self, C, x, x*0.0) < COMMUTE_TOL*size


class _Solver():
    """The linear solves of the pencil (H, A) on the chain"""
    def __init__(self, chain, H, A):
        self.chain, self.H, self.A = chain, H, A

    def resolvent(self, x, b, s):
        """(A + b(H - sA))^-1 A x, the resolvent (1 + b(K-s))^-1 x"""
        op = self.A*(1.0 - b*s) + b*self.H
        return self.chain.applyinverse(op, self.A*x, delta=SOLVE_TOL)

    def quotient(self, x):
        return x.dot(self.H*x)/x.dot(self.A*x).real


def _unit_state(x):
    return x*(1.0/np.sqrt(x.dot(x).real))


def _rayleigh_ritz(snaps, H, A):
    """[(theta, residual, c)]: the Ritz pairs of the pencil in the span of the
    states, with y = sum_i c_i snaps[i] of unit norm and residual
    ||H y - theta A y||, all from Gram matrices"""
    Hs, As = [H*x for x in snaps], [A*x for x in snaps]
    S, M, N = _gram(snaps, snaps), _gram(snaps, Hs), _gram(snaps, As)
    hh, ha, aa = _gram(Hs, Hs), _gram(Hs, As), _gram(As, As)
    w, U = smalleig.eigh((N + N.conj().T)/2)
    if w.min() < -NEGATIVE*abs(w).max(): raise _NotPositive()
    keep = w > GRAM_FLOOR*w.max()
    X = U[:, keep]/np.sqrt(w[keep])
    th, Y = smalleig.eig(X.conj().T @ M @ X)
    out = []
    for t, c in zip(th, (X @ Y).T):
        t = complex(t)
        nrm = float((c.conj() @ S @ c).real)
        cross = np.conj(c.conj() @ ha @ c)*np.conj(t)
        r2 = ((c.conj() @ hh @ c).real - 2.*cross.real
              + abs(t)**2*(c.conj() @ aa @ c).real)
        out.append((t, np.sqrt(max(r2, 0.0)/nrm), c/np.sqrt(nrm)))
    return out


def _follow(solver, x, theta, unit, scale, rounds=2):
    """(theta, relative residual, state) of the level next to theta, by
    resolvents at theta from the state x"""
    self = solver.chain
    for _ in range(rounds):
        snaps = []
        for dt in LOW_DTS:
            x = _unit_state(solver.resolvent(x, dt/unit, theta))
            snaps.append(x)
        snaps = snaps[-LOW_NSNAP:]
        pairs = _rayleigh_ritz(snaps, solver.H, solver.A)
        # the level next to theta, not the best converged one of all: a
        # neighbour can converge first
        theta, res, c = min(pairs, key=lambda p: p[1] + abs(p[0] - theta))
        x = _combine(self, snaps, c)
        if res < 0.1*CONVERGED*scale(theta): break
    return theta, res/scale(theta), x


def lower_pair(self, H, A, *args):
    """_lower_pair() with the two-site sweeps as the linear solver, where the
    chain has no solver set and can take them, and without the warnings of the
    solves: the certificate of nhdmrg_generalized() judges the pair"""
    old = self.inverse_solver
    if old is None and not getattr(self, "conserved_sector", None):
        self.inverse_solver = "sweep"
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return _lower_pair(self, H, A, *args)
    except _NotPositive:
        return None
    finally:
        self.inverse_solver = old


def _lower_pair(self, H, A, below, scale, unit, a_mean):
    """(lambda, psil, psir) of the pencil with a real part below `below`, the
    lowest one that the evolution of a random state finds, or None. scale(l)
    is the scale of the residual ||H x - l A x|| at l, unit the largest
    coefficient of H and a_mean the mean of A."""
    unit = unit/a_mean
    solver = _Solver(self, H, A)
    x = _unit_state(mps.random_mps(self))
    snaps = []
    bs = [min(B_MAX, B0*1.7**k)/unit for k in range(STEPS)] + [B_MAX/unit]*LONG
    for b in bs:
        x = _unit_state(solver.resolvent(x, b, solver.quotient(x))*2.0 - x)
        snaps = (snaps + [x])[-NSNAP:]
    # a level can lie below its Ritz value by about the residual, in the units
    # of lambda
    def reach(p): return p[0].real - min(p[1]/a_mean, 0.3*unit)
    ritz = [p for p in _rayleigh_ritz(snaps, H, A)
            if reach(p) < below and p[1] < 0.3*scale(p[0])]
    # the lowest values first: the high ones that have not converged have the
    # longest reach, and would take every place
    order = sorted(ritz, key=lambda p: p[0].real)[:LOWEST]
    order += [p for p in sorted(ritz, key=reach)[:CANDIDATES]
              if not any(p is q for q in order)]
    found = None
    for p in order:
        if not reach(p) < below: continue # of the level found before
        theta, res, y = _follow(solver, _combine(self, snaps, p[2]), p[0],
                                unit, scale)
        if res < 100*CONVERGED and theta.real < below:
            below, found = theta.real, (theta, y)
    if found is None: return None
    theta, psir = found
    # the left state from the right one, whose overlap with it cannot vanish
    # (nhlevels._left_state)
    Hd = H.get_dagger()
    psil = _follow(_Solver(self, Hd, A), psir, np.conj(theta), unit, scale)[2]
    ov = complex(psil.dot(psir))
    if not abs(ov) > 1e-10: return None
    psil, psir = psil*(1.0/np.conj(np.sqrt(ov))), psir*(1.0/np.sqrt(ov))
    return complex(psil.dot(H*psir)/psil.dot(A*psir)), psil, psir
