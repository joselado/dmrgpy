"""Block-sparse two-site TDVP, from a dense H and a dense state.

When H conserves a charge (the S^z of a spin chain, the particle number of
a fermionic or bosonic one) and the state has one value of it, every
tensor of the evolution is zero outside its charge blocks. The dense step
of tdvp.py multiplies those zeros. This module makes the same step on the
blocks only: the same half-sweeps, the same Krylov exponential, the same
truncation rule. It is a route of tdvp.tdvp_step, which takes it by itself
and hands back an ordinary dense MPS, so nothing changes for a caller, and
the chain needs no conserved sector.

The charges are read off the tensors (blocks.py). The state is taken in
block form only when the weight outside its heaviest charge is at most
LEAK_BLIND, whose amplitude of 1e-8 is all that an observable can lose. A
dense DMRG ground state of 20 to 40 sites has 1e-20 to 1e-10 there, so up
to LEAK_CUTOFFS times the cutoff, and never above LEAK_MAX, is dropped too
when the caller says what is measured and that cannot see it to first order
(blocks.blind; "bras" and "observable" of env_cache). A state with more of
it (Sx|GS>, a product state along x) is evolved by the dense route.

The block form, the environments and the split are those of qndmrg.py.
With LW and RW the block operators of the two sites of a bond, the forward
step uses LW and RW and the backward one-site step uses the new left
environment with RW (or LW with the new right environment). The operators
LW of the left-to-right half-sweep are those of the right-to-left one, and
RW of a step those of the next, so each is built once per step.

A non-Hermitian H takes the same step, with the Arnoldi exponential of the
dense one. The steps of clik.py on a Lindbladian pass no charges and stay
dense, since it cancels to 1e-8 of its terms (tdvp.IN_PLACE_HERMITIAN).

Not served, and dense as before: METTS (small bonds, and every second
sample has no definite charge), one-site steps, padded bonds, and a device
backend, where many small kernels cost more than one large one.
"""

import numpy as np

from . import blocks as _blocks
from . import qndmrg as _qn
from . import tdvp
from .mpscontainer import _link_at
from .qndmrg import _heff
from .tdvp import _shifted

# False sends every step to the dense route, the reference of
# tests/test_block_tdvp.py; "always" skips the cost estimate.
ENABLED = True
# The largest weight outside its charge that a state may lose here.
LEAK_MAX = 1e-9
LEAK_BLIND = 1e-16
# The same under a non-Hermitian H. A ground state has 1e-15 (6 to 20 sites),
# and a part of amplitude 1e-5 that somebody added 1e-10.
LEAK_GROWING = 1e-13
# The share of the cutoff at which a state is read to find so little of it.
BLIND_CUT = 1e-4
LEAK_CUTOFFS = 100
# The same for cutoff=0: rounding of a state of definite charge.
LEAK_ROUND = 1e-18
# Below this largest bond the dense step is taken without an estimate.
MIN_BOND = 16


# -- the step ---------------------------------------------------------------

def _evolve(left, right, space, mats, coeff, niter, shift, expm):
    """exp(coeff*(H_eff - shift)) on the blocks mats."""
    matvec, offs, dim = _heff(left, right, space)
    x = np.zeros(dim, dtype=complex)
    for Q, (o, r, c) in offs.items():
        if Q in mats:
            x[o:o + r*c] = mats[Q].reshape(-1)
    x = expm(_shifted(matvec, shift), x, coeff, niter=niter)
    return {Q: x[o:o + r*c].reshape(r, c) for Q, (o, r, c) in offs.items()}


class Evolver:
    """The block form of one evolved state under one H, with the
    environments and the block operators one half-sweep hands the next."""

    def __init__(self, st, H, hermitian=True):
        self.st, self.H = st, H
        self.expm = tdvp._krylov_expm(hermitian)
        self.sw = _qn._Sweeper(st, H)
        for j in range(st.n, 1, -1):
            self.sw.extend_right(j)

    @staticmethod
    def _full(near, far, bond, maxdim):
        """Whether the block on the side the sweep comes from is square
        with the bond ahead in every charge, so that the two exponentials
        of the site cancel (tdvp.SKIP_FULL_ENDS)."""
        qs = [Q for Q in near if Q in far]
        return (set(qs) == set(bond)
                and all(bond[Q] == near[Q][1] <= far[Q][1] for Q in qs)
                and (maxdim is None or sum(bond.values()) <= maxdim))

    def step(self, dt, cutoff, maxdim, niter, shift):
        n = self.st.n
        for i in range(1, n):
            self._bond(i, 1, dt/2.0, cutoff, maxdim, niter, shift)
        for i in range(n - 1, 0, -1):
            self._bond(i, -1, dt/2.0, cutoff, maxdim, niter, shift)

    def _bond(self, i, way, tau, cutoff, maxdim, niter, shift):
        """One bond of a half-sweep to the right (way=1) or to the left
        (-1)."""
        st, sw = self.st, self.sw
        layL = _qn._left_layout(st.bonds[i - 1], st.qs[i])
        layR = _qn._right_layout(st.bonds[i + 1], st.qs[i + 1])
        LW, RW = sw.operators(i, layL, layR)
        sw.keep(i, LW, RW, "right" if way == 1 else "left")
        last = i == (st.n - 1 if way == 1 else 1)
        near, far = (layL, layR) if way == 1 else (layR, layL)
        # a cut at a neighbouring bond can leave a charge of this one with
        # no partner on one side, which then carries no weight
        kept = [Q for Q in st.bonds[i] if Q in layL and Q in layR]
        left = {Q: st.left_fused(i, Q, layL) for Q in kept}
        right = {Q: st.right_fused(i + 1, Q, layR) for Q in kept}
        if (tdvp.SKIP_FULL_ENDS and not last
                and self._full(near, far, st.bonds[i], maxdim)):
            if way == 1:
                fac = {Q: np.linalg.qr(M) for Q, M in left.items()}
                U = {Q: f[0] for Q, f in fac.items()}
                st.set_left_fused(i, U, layL)
                st.set_right_fused(i + 1, {Q: fac[Q][1] @ right[Q]
                                           for Q in fac}, layR)
                sw.L[i] = sw._project_left(LW, U)
            else:
                fac = {Q: np.linalg.qr(M.conj().T) for Q, M in right.items()}
                V = {Q: f[0].conj().T for Q, f in fac.items()}
                st.set_right_fused(i + 1, V, layR)
                st.set_left_fused(i, {Q: left[Q] @ fac[Q][1].conj().T
                                      for Q in fac}, layL)
                sw.R[i] = sw._project_right(RW, V)
            return
        space = [(Q, layL[Q][1], layR[Q][1]) for Q in sorted(layL)
                 if Q in layR]
        theta = _evolve(LW, RW, space,
                        {Q: left[Q] @ right[Q] for Q in left},
                        -1j*tau, niter, shift, self.expm)
        parts, _ = _blocks.split(theta, cutoff, maxdim)
        bond = st.bonds[i] = {Q: len(S) for Q, _, S, _ in parts}
        U = {Q: u for Q, u, _, _ in parts}
        V = {Q: v for Q, _, _, v in parts}
        if way == 1:
            C = {Q: s[:, None]*v for Q, _, s, v in parts}
            st.set_left_fused(i, U, layL)
            sw.L[i] = sw._project_left(LW, U)
            if not last:
                C = _evolve(sw.L[i], RW, [(Q, bond[Q], layR[Q][1])
                                          for Q in sorted(bond)], C,
                            1j*tau, niter, shift, self.expm)
            st.set_right_fused(i + 1, C, layR)
        else:
            C = {Q: u*s[None, :] for Q, u, s, _ in parts}
            st.set_right_fused(i + 1, V, layR)
            sw.R[i] = sw._project_right(RW, V)
            if not last:
                C = _evolve(LW, sw.R[i], [(Q, layL[Q][1], bond[Q])
                                          for Q in sorted(bond)], C,
                            1j*tau, niter, shift, self.expm)
            st.set_left_fused(i, C, layL)


# -- the route of tdvp_step -------------------------------------------------

def _stored(psi, plans, cache):
    """(Evolver, site indices) the last step left in cache, when psi is
    still its state up to a factor on site 1, else None."""
    got = cache.get("block")
    if (got is None or got[0] is not plans or any(
            psi.A(k) is not got[1][k - 1] for k in range(2, len(got[1]) + 1))):
        return None
    if psi.A(1) is not got[1][0]:
        _blocks.read_site_one(got[2].st, psi)
        got[1][0] = psi.A(1)
    return got[2], got[3]


def try_step(psi, H, dt, cutoff, maxdim, niter, shift, tables, cache,
             hermitian=True):
    """The step of tdvp.tdvp_step on the charge blocks, writing the result
    into psi, whose centre is on site 1. Returns False, psi untouched, when
    the dense route has to make it: no charge is conserved, the state
    mixes charges, or the blocks are estimated to cost more. tables are
    the candidate_charges of the chain, cache the env_cache of the
    trajectory."""
    n = psi.length()
    if not ENABLED or not tables or n < 2:
        return False
    plans = _blocks.operator_plans(H, tables, cache)
    if not plans or cache.get("mixed_under") is plans:
        return False # H conserves the charge, so a mixed state stays mixed
    dims = [_link_at(psi, k, k + 1).dim for k in range(1, n)]
    if ENABLED != "always" and (max(dims) < MIN_BOND
                                or sum(dims) < cache.get("block_from", 0)):
        return False
    ev, phys = _stored(psi, plans, cache) or (None, None)
    cache.pop("block", None)
    if ev is None:
        tol = max(LEAK_ROUND, min(LEAK_MAX, LEAK_CUTOFFS*float(cutoff)))
        for keys, op in plans:
            made = None
            # under a non-Hermitian H the weight that is left out can grow
            # against the rest, so only what is at rounding is left out
            if tol > LEAK_BLIND or not hermitian:
                made = _blocks.block_state(psi, keys, LEAK_BLIND if hermitian
                                           else min(tol, LEAK_GROWING),
                                           BLIND_CUT*float(cutoff),
                                           dtype=complex)
            if made is None and hermitian:
                made = _blocks.block_state(psi, keys, tol, float(cutoff),
                                           dtype=complex)
                if (made is not None and tol > LEAK_BLIND
                        and not _blocks.blind(
                            keys, next(iter(made[0].bonds[n])), tol,
                            float(cutoff), cache.get("bras"),
                            cache.get("observable"))):
                    made = None
            if made is not None:
                st, phys = made
                break
        else:
            cache["mixed_under"] = plans
            return False
        ev = st, op
    st, op = (ev.st, ev.H) if isinstance(ev, Evolver) else ev
    if ENABLED != "always":
        w = [1] + [_link_at(H, k, k + 1).dim for k in range(1, n)] + [1]
        block, dense = _blocks.matvec_costs(st, op, w)
        if block > dense:
            # asked again once the bonds have grown
            cache["block_from"] = 1.2*sum(dims)
            return False
    if not isinstance(ev, Evolver):
        ev = Evolver(st, op, hermitian)
    ev.step(dt, cutoff, maxdim, niter, shift)
    _blocks.write_dense(ev.st, phys, psi)
    cache["block"] = (plans, [psi.A(k) for k in range(1, n + 1)], ev, phys)
    cache.pop("right", None)
    return True
