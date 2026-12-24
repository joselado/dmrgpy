"""The sweeps of the resolvent solve (z - H) y = b on charge blocks.

When H conserves a charge and b = B|GS> has one value of it, so
has the correction vector y. A sweep of implicit._galerkin_sweep with
a0 = z, c0 = -1, b0 = 1, d0 = 0 then runs on the nonzero blocks of every
tensor (blocks.py reads them off, no conserved sector is needed), with the
block sweeper and the block operators of qndmrg.py, the same solve of every
bond (implicit.lanczos_fom for a Hermitian H, implicit.gmres for another one)
and the cut of the dense sweep.
resolvent.resolvent_solve takes it by itself and keeps a dense y.
"""

import numpy as np

from . import blocks as _blocks
from . import qndmrg as _qn
from .mpscontainer import _link_at
from .qntdvp import _heff

# False keeps the dense sweeps, "always" skips the estimate of the cost.
ENABLED = True
MIN_BOND = 16
# The blocks are taken up to this ratio of the estimated costs
# (blocks.matvec_costs). A local solve takes tens of products, and the measured
# times are 0.5 to 0.65 of the estimate on spins, and at most equal at 0.8 to
# 1.1 on spinful fermions.
COST_RATIO = 1.5
# The largest weight of b outside its charge. H does not couple the two parts,
# so what is left out changes G = <a|y> by at most this share of |b|^2/|Im z|
# for a = b, and by its root for a pair whose a has as much outside. A dense
# ground state of 14 spins at maxm=40 has more than 1e-10 there.
SOURCE_LEAK = 1e-9
# The same for y, which is only the start of the sweeps.
START_LEAK = 1e-4
# The share of the cutoff at which b is cut when it is read: the dense sweep
# takes b as it is.
SOURCE_CUT = 1e-3


def _read(psi, keys, leak, cutoff):
    from .tdvp import _gauge_center
    psi = psi.copy()
    _gauge_center(psi, 1)
    return _blocks.block_state(psi, keys, leak, float(cutoff), dtype=complex)


class Solver:
    """y and b in block form between the sweeps of one solve. start() makes
    it, or returns None when the dense sweep has to run."""

    def __init__(self, y, phys, b, H, z, krylov=None):
        self.y, self.phys, self.z, self.krylov = y, phys, z, krylov
        _qn._right_canonicalize(y)
        self.sw = _qn._Sweeper(y, H, degenerate=False)
        for j in range(y.n, 1, -1):
            self.sw.extend_right(j)
        self.ov = _qn._Overlap(b, y)

    def _local(self, i, local_tol, maxiter):
        from .implicit import gmres, lanczos_fom
        st, sw = self.y, self.sw
        layL = _qn._left_layout(st.bonds[i - 1], st.qs[i])
        layR = _qn._right_layout(st.bonds[i + 1], st.qs[i + 1])
        LW, RW = sw.operators(i, layL, layR)
        matvec, offs, dim = _heff(LW, RW, [(Q, layL[Q][1], layR[Q][1])
                                           for Q in sorted(layL) if Q in layR])
        rhs, x0 = np.zeros(dim, dtype=complex), np.zeros(dim, dtype=complex)
        source = self.ov.direction(i, layL, layR)
        for Q, (o, r, c) in offs.items():
            if Q in source:
                rhs[o:o + r*c] = source[Q].reshape(-1)
            if Q in st.bonds[i]:
                x0[o:o + r*c] = (st.left_fused(i, Q, layL)
                                 @ st.right_fused(i + 1, Q, layR)).reshape(-1)
        if self.krylov is None:
            x, res, nmv = lanczos_fom(matvec, self.z, rhs, x0, tol=local_tol,
                                      maxiter=maxiter)
        else:
            count = [0]

            def shifted(v):
                count[0] += 1
                return self.z*v - matvec(v)
            x, res = gmres(shifted, rhs, x0, tol=local_tol,
                           krylov=self.krylov, maxiter=maxiter)
            nmv = count[0]
        mats = {Q: x[o:o + r*c].reshape(r, c) for Q, (o, r, c) in offs.items()}
        return mats, res, nmv, layL, layR, LW, RW

    def sweep(self, psi, cutoff, maxdim, local_tol, maxiter, stats):
        """One sweep, written into the dense MPS psi."""
        n = self.y.n
        for way, bonds in (("right", range(1, n)),
                           ("left", range(n - 1, 0, -1))):
            for i in bonds:
                mats, res, nmv, layL, layR, LW, RW = self._local(
                    i, local_tol, maxiter)
                lost = self.sw.update(i, mats, layL, layR, LW, RW, cutoff,
                                      maxdim, way)
                if way == "right":
                    self.ov.extend_left(i)
                else:
                    self.ov.extend_right(i + 1)
                stats["solves"] += 1
                stats["matvecs"] += nmv
                stats["at_cap"] += int(res > local_tol)
                stats["discarded"] += float(lost)
        _blocks.write_dense(self.y, self.phys, psi)


def start(y, b, H, z, cutoff, maxdim, charges, cache, bra=None,
          strict=False, krylov=None):
    """The Solver of (z - H) y = b from the dense y, or None. charges is a
    blocks.PlainCharges, cache a dict kept over the solves with one H, one b
    and one bra, the <a| of G = <a|y>, which has to lie in the charge of b:
    G is linear in the part of b left out otherwise. strict asks that no
    term of H skips a site: such an H needs no expansion of the start. The
    charge that a term moves does not tell, since it can act on a site
    without moving a charge that H conserves (S^- of a spin coupled to an
    electron, 0.7 of the peak off when H conserves N_f only). krylov is
    None for a Hermitian H (Lanczos), else the length of a GMRES cycle."""
    n = y.length()
    if (not ENABLED or charges is None or not charges.tables or n < 3
            or (ENABLED != "always" and maxdim < MIN_BOND)):
        return None
    if strict and charges.skips():
        return None
    for keys, op in _blocks.operator_plans(H, charges.tables, cache):
        if not charges.opened(keys, strict):
            continue
        # b by its charges, or None for one that mixes them
        source = cache.setdefault("source", {})
        name = tuple(int(q) for k in keys for q in k)
        if name not in source:
            made = _read(b, keys, SOURCE_LEAK, SOURCE_CUT*float(cutoff))
            if made and bra is not None and bra is not b:
                other = _read(bra, keys, SOURCE_LEAK, float(cutoff))
                if not other or other[0].bonds[n] != made[0].bonds[n]:
                    made = None
            source[name] = made
        made = source[name] and _read(y, keys, START_LEAK, cutoff)
        if not made or made[0].bonds[n] != source[name][0].bonds[n]:
            continue
        st, phys = made
        if ENABLED != "always":
            w = [1] + [_link_at(H, k, k + 1).dim for k in range(1, n)] + [1]
            block, dense = _blocks.matvec_costs(st, op, w)
            if block > COST_RATIO*dense:
                return None
        return Solver(st, phys, source[name][0], op, z, krylov)
    return None
