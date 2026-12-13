"""The two costs of the NRG tail of the 2026-12-13 hunt (tailcost).

(1) The pole binning: _lean_poles and the discarded-discarded binning of
_Lean.trim computed the bins of w = e[lo] - e[li] once per operator,
although they depend on the shell and the block pair only, and binned
every pole a second time into the sum of all operators. They now take
one index per block pair and shell (_Collector.index), one bincount per
operator (add_indexed), and the sum as the sum of the operator bins.
The reference is the old code, kept below verbatim (its host branches),
patched into the module: the same bins to 1e-12 of the largest weight,
at T = 0, at T > 0 with the bins of the forward pass, at T > 0 with the
stop rule of the fixed point (the discarded pairs wait for the backward
pass), with raw poles and with the disk store, on two operators of
different shifts.

(2) The curves of several tips: nrgspectral.curves broadens the tips
that share their omega0 with one kernel on the union of their poles, and
the kernel of ysrtk.zaverage is formed by column class (h == 1, h == 0,
the rest). The kernel is the old one bit for bit, and curves is curve of
each tip to 1e-12 of its peak, at T = 0 (with and without omega_N, where
each tip has its own omega0) and at T > 0, with lines off the bins,
duplicate poles, a pole at w = 0, a bias at 0 and biases beyond
THERMAL_FAR*T; nrgclustermps._curves, which now calls it, too."""

import numpy as np
import pytest

from dmrgpy import nrgclustermps, nrgspectral, wilsonchain
from dmrgpy.ysrtk import zaverage


# ---------------------------------------------------------------------------
# the old code, verbatim but for the module prefix (host branches only)
# ---------------------------------------------------------------------------

class _OldCollector(object):
    def __init__(self, bins_per_decade, w_min, w_max):
        self.raw = bins_per_decade is None
        self.w, self.W = [], []
        if not self.raw:
            self.lw0 = np.log10(w_min)
            self.nper = float(bins_per_decade)
            self.nb = (None if w_max is None else
                       int(np.ceil((np.log10(w_max) - self.lw0)*self.nper)) + 1)
            self.pos = np.zeros(self.nb or 0)
            self.neg = np.zeros(self.nb or 0)
            self.zero = 0.0
            self.w_min = w_min

    def add(self, w, W):
        sel = W != 0.0
        w, W = w[sel], W[sel]
        if self.raw:
            self.w.append(w)
            self.W.append(W)
            return
        a = np.abs(w)
        z = a < self.w_min
        self.zero += float(np.sum(W[z]))
        w, W, a = w[~z], W[~z], a[~z]
        i = np.clip(((np.log10(a) - self.lw0)*self.nper).astype(int), 0,
                    None if self.nb is None else self.nb - 1)
        p = w > 0
        if self.nb is not None:
            self.pos += np.bincount(i[p], weights=W[p], minlength=self.nb)
            self.neg += np.bincount(i[~p], weights=W[~p], minlength=self.nb)
            return
        for side, sel in (("pos", p), ("neg", ~p)):
            b = np.bincount(i[sel], weights=W[sel])
            acc = getattr(self, side)
            if len(b) > len(acc):
                acc = np.concatenate([acc, np.zeros(len(b) - len(acc))])
            acc[:len(b)] += b
            setattr(self, side, acc)

    def absorb(self, other, scale):
        for side in ("pos", "neg"):
            mine, b = getattr(self, side), scale*getattr(other, side)
            m = min(len(b), self.nb)
            mine[:m] += b[:m]
            if len(b) > self.nb:
                mine[-1] += np.sum(b[self.nb:])
        self.zero += scale*other.zero

    def poles(self):
        if self.raw:
            if not self.w:
                return np.zeros(0), np.zeros(0)
            return np.concatenate(self.w), np.concatenate(self.W)
        c = 10.0**(self.lw0 + (np.arange(self.nb) + 0.5)/self.nper)
        om = np.concatenate([-c[::-1], [0.0], c])
        wt = np.concatenate([self.neg[::-1], [self.zero], self.pos])
        sel = wt != 0.0
        return om[sel], wt[sel]


def _old_trim(self, sh, n, Ud=None):
    T, nk, e = self.T, sh.nk, sh.e
    x, emin = None, None
    if T > 0.0:
        ed = [v[nk[lab]:] for lab, v in e.items() if len(v) > nk[lab]]
        if ed:
            emin = min(float(np.min(v)) for v in ed)
            x = {lab: np.exp(-(v[nk[lab]:] - emin)/T)
                 for lab, v in e.items()}
    UK, Z = None, None
    if sh.U is not None:
        UK = {lab: np.array(U[:, :nk[lab]]) for lab, U in sh.U.items()}
        if x is not None:
            Z = {}
            for lab, (cl, d) in sh.comps.items():
                UD = sh.U[lab][:, nk[lab]:]
                if UD.shape[1] == 0:
                    continue
                A = UD*x[lab][None, :]
                for l, a, o, k in cl:
                    if k == 0:
                        continue
                    blk = A[o:o+k] @ UD[o:o+k].T
                    Z[l] = Z[l] + blk if l in Z else blk
    kk, lean = {}, {}
    for name, blocks in sh.ops.items():
        kk[name], lean[name] = {}, {}
        for (lo, li), M in blocks.items():
            ko, ki = nk[lo], nk[li]
            if ko and ki:
                kk[name][(lo, li)] = np.array(M[:ko, :ki])
            DD = None
            if x is not None and M.shape[0] > ko and M.shape[1] > ki:
                D = M[ko:, ki:]
                if self.mesh is None:
                    DD = np.array(D)
                else:
                    W = D*(D*x[li][None, :] + x[lo][:, None]*D)
                    w = e[lo][ko:, None] - e[li][None, ki:]
                    col = self.bins.get((n, name))
                    if col is None:
                        col = self.bins[(n, name)] = _OldCollector(
                            self.mesh[0], self.mesh[1], None)
                    col.add(w.ravel(), W.ravel())
            lean[name][(lo, li)] = (np.array(M[:ko, ki:]),
                                    np.array(M[ko:, :ki]), DD)
    store = dict(UK=UK, Z=Z, ops=lean)
    self.bytes += nrgspectral._nbytes(store)
    if self.spill is not None:
        store = nrgspectral._Spilled(self.spill or None, store)
        self.files.append(store)
    return nrgspectral._Shell(e=e, e0=sh.e0, de=sh.de, nk=nk,
                              comps=sh.comps, omega=sh.omega, ops=kk, U=None,
                              emin=emin, store=store)


def _old_lean_poles(shells, start, lean, T, deg_tol, bins_per_decade, w_min,
                    w_max, dev=None):
    assert dev is None
    N = len(shells) - 1
    RK, RD, RN, logC = nrgspectral._lean_density(shells, T, deg_tol)
    by_op = {}
    allc = _OldCollector(bins_per_decade, w_min, w_max)
    for name in start.ops:
        col = _OldCollector(bins_per_decade, w_min, w_max)
        for n, sh in enumerate(shells):
            if n == N:
                for (lo, li), M in sh.ops[name].items():
                    W = M*(M @ RN[li] + RN[lo] @ M)
                    w = sh.e[lo][:, None] - sh.e[li][None, :]
                    col.add(w.ravel(), W.ravel())
                    allc.add(w.ravel(), W.ravel())
                continue
            st = nrgspectral._stored(sh)
            for (lo, li), (KD, DK, DD) in st["ops"][name].items():
                ko, ki = sh.nk[lo], sh.nk[li]
                elo, eli = sh.e[lo], sh.e[li]
                rlo, rli = RD[n][lo], RD[n][li]
                W1 = KD*(KD*rli[None, :] + RK[n][lo] @ KD)
                w1 = elo[:ko, None] - eli[None, ki:]
                W2 = DK*(DK @ RK[n][li] + rlo[:, None]*DK)
                w2 = elo[ko:, None] - eli[None, :ki]
                if DD is not None: # the rows of the full block, in order
                    W2 = np.hstack([W2, DD*(DD*rli[None, :]
                                            + rlo[:, None]*DD)])
                    w2 = elo[ko:, None] - eli[None, :]
                W = np.concatenate([W1.ravel(), W2.ravel()])
                w = np.concatenate([w1.ravel(), w2.ravel()])
                col.add(w, W)
                allc.add(w, W)
            del st
            dd = lean.bins.get((n, name))
            if dd is not None:
                c = np.exp(logC[n] - sh.emin/T)
                col.absorb(dd, c)
                allc.absorb(dd, c)
        by_op[name] = col
    if N == 0:
        R0 = RN
    else:
        R0 = {}
        for lab, e in shells[0].e.items():
            k = shells[0].nk[lab]
            M = np.zeros((len(e), len(e)))
            M[:k, :k] = RK[0][lab]
            M[k:, k:] = np.diag(RD[0][lab])
            R0[lab] = M
    return by_op, allc, R0, RD


def _old_half_line_density(x, xp, wp, b, omega0):
    x = np.asarray(x, dtype=float)
    out = np.zeros(len(x))
    if len(xp) == 0:
        return out
    xp = np.asarray(xp, dtype=float)
    wp = np.asarray(wp, dtype=float)
    with np.errstate(divide="ignore"):
        h = np.where(xp >= omega0, 1.0,
                     np.exp(-(np.log(np.maximum(xp, 1e-300)/omega0)/b)**2))
    good = x > 0.0
    xg = x[good][:, None]
    gauss = (np.exp(-((xg - xp)/omega0)**2) + np.exp(-((xg + xp)/omega0)**2))
    gauss = gauss/(omega0*np.sqrt(np.pi))
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        lg = np.where(xp > 0.0, zaverage.log_gaussian(
            xg, np.maximum(xp, 1e-300), b), 0.0)
    K = h*lg + (1.0 - h)*gauss
    out[good] = K @ wp
    return out


# ---------------------------------------------------------------------------
# (1) the pole binning
# ---------------------------------------------------------------------------

NCHAIN = 14
EPS, HOP = wilsonchain.wilson_chain(NCHAIN, Lambda=3.0, band=(-1.0, 1.0),
                                    z=0.0, mesh="mean")
STOP = float(abs(HOP[8])) # stop_omega: the chain stops at its tenth shell


def _start():
    """Two spins and the first Wilson site, with four operators: three of
    shift (1, 1) on the same block pairs (the tip vertex at U = 0 and
    U = 0.5, and the local density of states of the Wilson site), which
    share their bins, and the tip vertex of shift (1, -1)."""
    kw = dict(ns=2, Js=0.3, JK=0.25, eps0=float(EPS[0]),
              omega=float(np.sqrt(3.0)*abs(HOP[0])))
    parts = (("u0", "tip", 0.0), ("u5", "tip", 0.5), ("ld", "ldos", 0.0))
    ops, shift, anti, base = {}, {}, {}, None
    for tag, oper, U in parts:
        sh = nrgspectral.spin_cluster_shell(operators=oper, U=U, **kw)
        base = sh if base is None else base
        for lab in base.E:
            assert np.array_equal(base.E[lab], sh.E[lab])
        sides = ("up", "dn") if tag == "u0" else ("up",)
        for s in sides:
            ops[tag + "_" + s] = sh.ops[s]
            shift[tag + "_" + s] = sh.shift[s]
            anti[tag + "_" + s] = sh.anti[s]
    assert shift["u0_up"] != shift["u0_dn"]
    return nrgspectral.StartShell(base.E, base.F, ops, shift, anti=anti,
                                  omega=base.omega, info=dict(base.info))


def _poles(store, T, kw):
    """The poles of _start on the Wilson chain, keep 120."""
    return nrgspectral.spectral_poles(_start(), EPS[1:], HOP, keep=120, T=T,
                                      store=store, **kw)


def _as_map(om, wt):
    return dict(zip(om.tolist(), wt.tolist()))


def _same_bins(a, b, tol):
    """The binned poles a and b (omega, weight) as maps from the bin to
    its weight, a bin missing on one side counted as 0."""
    da, db = _as_map(*a), _as_map(*b)
    top = max(np.max(np.abs(a[1])), np.max(np.abs(b[1])))
    for key in set(da) | set(db):
        assert abs(da.get(key, 0.0) - db.get(key, 0.0)) <= tol*top, key


@pytest.mark.parametrize("T,kw,store", [
    (0.0, {}, "lean"),
    (2e-3, {"stop_omega": STOP}, "lean"),
    (2e-3, {"stop_omega": STOP}, "disk"),
    (2e-3, {"stop_tol": 0.05, "stop_extra": 2}, "lean"),
    (2e-3, {"bins_per_decade": None}, "lean"),
    (0.0, {"bins_per_decade": None}, "lean")])
def test_shared_bins_give_the_poles_of_the_old_binning(monkeypatch, T, kw,
                                                       store):
    """The poles of every operator and of their sum, with the bins
    shared by the operators, are those of the old binning (patched in) to
    1e-12 of the largest weight, and those of the full store; raw poles
    come in the old order."""
    new = _poles(store, T, kw)
    full = _poles("full", T, kw)
    with monkeypatch.context() as m:
        m.setattr(nrgspectral._Lean, "trim", _old_trim)
        m.setattr(nrgspectral, "_lean_poles", _old_lean_poles)
        old = _poles(store, T, kw)
    assert list(new.by_operator) == ["u0_up", "u0_dn", "u5_up", "ld_up"]
    if "stop_omega" in kw: # the stop fires, and the mesh of the forward
        assert new.nshells < NCHAIN # pass is that of the shells
    else:
        assert new.nshells == NCHAIN or "stop_tol" in kw
    assert list(new.by_operator) == list(old.by_operator)
    raw = kw.get("bins_per_decade", 200) is None
    for ref in (old, full):
        pairs = [(new.by_operator[k], ref.by_operator[k])
                 for k in new.by_operator]
        pairs.append(((new.omega, new.weight), (ref.omega, ref.weight)))
        for a, b in pairs:
            if raw and ref is old:
                assert np.array_equal(a[0], b[0])
                top = np.max(np.abs(b[1]))
                assert np.max(np.abs(a[1] - b[1])) <= 1e-12*top
            elif not raw:
                _same_bins(a, b, 1e-12)
        assert new.total == pytest.approx(ref.total, abs=1e-12)
        assert new.trace == pytest.approx(ref.trace, abs=1e-12)
    if raw: # against the full store as resolvents (other order of poles)
        z = np.array([0.3+0.05j, -0.02+0.01j, 0.001+0.002j])
        for k in new.by_operator:
            ga = [np.sum(new.by_operator[k][1]/(x - new.by_operator[k][0]))
                  for x in z]
            gb = [np.sum(full.by_operator[k][1]/(x - full.by_operator[k][0]))
                  for x in z]
            assert np.max(np.abs(np.array(ga) - gb)) <= 1e-10*np.max(
                np.abs(gb))


def test_index_is_the_bin_of_add():
    """_Collector.index with add_indexed gives the bins of add, on a fixed
    and on a growing mesh, poles at w = 0, below w_min, past the top and
    with zero weight included."""
    rng = np.random.default_rng(3)
    w = np.concatenate([10.0**rng.uniform(-9, 1, 400)*rng.choice([-1, 1],
                                                                  400),
                        [0.0, 1e-12, -1e-12, 5.0, -7.0]])
    W = rng.normal(size=len(w))
    W[::7] = 0.0
    for w_max in (2.0, None):
        a = nrgspectral._Collector(50, 1e-6, w_max)
        b = nrgspectral._Collector(50, 1e-6, w_max)
        a.add(w, W)
        b.add_indexed(b.index(w), W)
        assert b.zero == pytest.approx(a.zero, abs=1e-14)
        for side in ("pos", "neg"):
            x, y = getattr(a, side), getattr(b, side)
            n = max(len(x), len(y))
            x = np.concatenate([x, np.zeros(n - len(x))])
            y = np.concatenate([y, np.zeros(n - len(y))])
            assert np.max(np.abs(x - y)) <= 1e-14


# ---------------------------------------------------------------------------
# (2) the curves of several tips
# ---------------------------------------------------------------------------

def test_kernel_by_column_class_is_the_old_kernel_bit_for_bit():
    """Poles far below, near and above omega0, and at 0: the kernel
    formed by column class is the old one bit for bit (all three classes
    present), its density that of the old code, and a matrix of weights
    gives the columns of the vector form."""
    rng = np.random.default_rng(1)
    omega0, b = 1e-3, 0.5
    xp = np.concatenate([[0.0, 1e-9, omega0], 10.0**rng.uniform(-8, 0, 300)])
    wp = rng.random(len(xp))
    x = np.concatenate([[0.0, -1.0], 10.0**np.linspace(-7, 0.5, 200)])
    xg = x[x > 0.0][:, None]
    with np.errstate(divide="ignore"):
        h = np.where(xp >= omega0, 1.0,
                     np.exp(-(np.log(np.maximum(xp, 1e-300)/omega0)/b)**2))
    assert np.any(h == 1.0) and np.any(h == 0.0)
    assert np.any((h > 0.0) & (h < 1.0))
    gauss = (np.exp(-((xg - xp)/omega0)**2) + np.exp(-((xg + xp)/omega0)**2))
    gauss = gauss/(omega0*np.sqrt(np.pi))
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        lg = np.where(xp > 0.0, zaverage.log_gaussian(
            xg, np.maximum(xp, 1e-300), b), 0.0)
    K_old = h*lg + (1.0 - h)*gauss # the old kernel, verbatim
    assert np.array_equal(zaverage._half_line_kernel(xg, xp, b, omega0),
                          K_old)
    a = zaverage._half_line_density(x, xp, wp, b, omega0)
    ref = _old_half_line_density(x, xp, wp, b, omega0)
    assert np.max(np.abs(a - ref)) <= 1e-13*np.max(ref)
    Wm = np.stack([wp, rng.random(len(xp))], axis=1)
    A = zaverage._half_line_density(x, xp, Wm, b, omega0)
    for j in range(2):
        ref = _old_half_line_density(x, xp, Wm[:, j], b, omega0)
        assert np.max(np.abs(A[:, j] - ref)) <= 1e-13*np.max(ref)


def _tips(seed=7):
    """Four tips on the bins of one log mesh (as the tips of one NRG
    tail), with weights of their own (some exactly zero), a pole at w = 0,
    and TASK-like lines of each tip off the bins, with a duplicate. The
    tips have no pole on the 0, 1, 2 and 0 lowest bins of each sign, so at
    T = 0 with no omega_N the first and the last share their omega0 (one
    kernel for the two) and the other two have their own."""
    rng = np.random.default_rng(seed)
    c = 10.0**((np.arange(240) + 0.5)/40.0 - 6.0)
    om = np.concatenate([-c[::-1], [0.0], c])
    out = {}
    for j, (name, drop) in enumerate((("a_up", 0), ("b_up", 1), ("c_up", 2),
                                      ("d_up", 0))):
        wt = rng.random(len(om))*np.exp(-np.abs(np.log(np.abs(om) + 1e-7)))
        wt[(rng.random(len(om)) < 0.1) & (np.abs(om) > c[5])] = 0.0
        wt[(np.abs(om) > 0.0) & (np.abs(om) < c[drop])] = 0.0
        sel = wt != 0.0
        xo = 10.0**rng.uniform(-4.5, -0.5, 30)*rng.choice([-1.0, 1.0], 30)
        xo[1] = xo[0] # a duplicate line
        xw = 1e-2*rng.random(30)
        oo = np.concatenate([om[sel], xo, [om[sel][3 + j]]])
        ww = np.concatenate([wt[sel], xw, [0.1]]) # and one on a bin twice
        out[name] = (oo, ww)
    return out


def _es(T):
    x = np.concatenate([10.0**np.linspace(-6, 0, 60), [0.5*T, 30*T, 61*T]])
    return np.concatenate([-x[::-1], [0.0], x])


@pytest.mark.parametrize("T,kw", [
    (0.0, {}), # each tip with its own omega0
    (0.0, {"omega_N": 3e-6}), # the floor of curve, one omega0
    (0.0, {"omega0": 2e-5}),
    (1e-4, {}), # thermal_didv
    (1e-4, {"tip_fermi": False})])
def test_curves_of_all_tips_equal_curve_of_each(T, kw):
    """curves is curve of each tip to 1e-12 of its peak, with the keys in
    order, and nrgclustermps._curves is curves."""
    tips = _tips()
    es = _es(T if T > 0 else 1e-4)
    got = nrgspectral.curves(es, tips, T=T, b=0.5, **kw)
    assert list(got) == list(tips)
    for name, (om, wt) in tips.items():
        ref = nrgspectral.curve(es, om, wt, T=T, b=0.5, **kw)
        peak = np.max(np.abs(ref))
        assert peak > 0.0
        assert np.max(np.abs(got[name] - ref)) <= 1e-12*peak, name
    if not kw:
        cl = nrgclustermps._curves(tips, es, T, 0.5)
        assert list(cl) == list(tips)
        for name in tips:
            assert np.max(np.abs(cl[name] - got[name])) <= 1e-14*np.max(
                np.abs(got[name]))


def test_curves_edge_cases():
    """No tips gives no curves, a tip with no poles a zero curve, a tip
    with a weight that is not a number its own curve (the others stay
    finite), and energies and weights of different lengths raise."""
    es = _es(1e-4)
    assert nrgspectral.curves(es, {}, T=1e-4) == {}
    tips = dict(_tips())
    tips["empty"] = (np.zeros(0), np.zeros(0))
    om, wt = tips["a_up"]
    wt = wt.copy()
    wt[5] = np.nan
    tips["bad"] = (om, wt)
    with np.errstate(invalid="ignore"):
        got = nrgspectral.curves(es, tips, T=1e-4, b=0.5)
        ref = nrgspectral.curve(es, om, wt, T=1e-4, b=0.5)
    assert np.array_equal(got["empty"], np.zeros(len(es)))
    assert np.array_equal(got["bad"], ref, equal_nan=True)
    for name in ("a_up", "b_up", "c_up", "d_up"):
        assert np.all(np.isfinite(got[name])), name
    with pytest.raises(ValueError, match="energies"):
        nrgspectral.curves(es, {"x": (np.ones(3), np.ones(2))}, T=1e-4)
