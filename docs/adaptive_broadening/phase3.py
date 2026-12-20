"""Phase 3 of docs/adaptive_broadening_plan.md: adaptive broadening through
the stores, with two and three baths, and on spin multiplets. Each part
prints its numbers; run one part with

    python phase3.py stores|baths|multiplets|curves|cost|memory|extra

with BLAS pinned to one thread. The log of each part is phase3_<part>.log
next to this script."""
import sys
import time
import warnings

import numpy as np

from dmrgpy import nrgspectral as ns
from dmrgpy import nrgsu2
from dmrgpy import wilsonchain as wc

warnings.simplefilter("ignore")
ZS = np.array([0.3 + 0.05j, -0.02 + 0.01j, 0.003 + 0.002j, 0.1 + 0.3j,
               -0.4 + 0.2j, 1e-4 + 1e-4j, -1e-3 + 5e-4j])


def modes(m):
    a, Z, I = np.array([[0.0, 1.0], [0.0, 0.0]]), np.diag([1.0, -1.0]), np.eye(2)
    out = []
    for k in range(m):
        M = np.ones((1, 1))
        for o in [Z]*k + [a] + [I]*(m - k - 1):
            M = np.kron(M, o)
        out.append(M)
    return out


def cluster(no, H=None, **v):
    """no orbitals, away from particle-hole symmetry, with the baths v."""
    c = modes(2*no)
    cu, cd = c[0::2], c[1::2]
    if H is None:
        eps = (-0.2, 0.1, 0.05)[:no]
        H = sum(e*(a.T @ a + b.T @ b) for e, a, b in zip(eps, cu, cd))
        H = H + 0.3*(cu[0].T @ cu[0]) @ (cd[0].T @ cd[0])
        for i in range(no - 1):
            H = H + 0.15*sum(a[i].T @ a[i + 1] + a[i + 1].T @ a[i]
                             for a in (cu, cd))
    return ns.fermion_impurity_shell(*ns.dense_cluster_blocks(H, cu, cd,
                                                              **v))


def siam(ed=-0.079, U=0.1):
    c = modes(2)
    cu, cd = c[0], c[1]
    nu, nd = cu.T @ cu, cd.T @ cd
    return ns.fermion_impurity_shell(*ns.dense_cluster_blocks(
        ed*(nu + nd) + U*nu @ nd, [cu], [cd]))


def resolvents(r, name):
    (w, W), s = r.by_operator[name], r.sens_by_operator[name]
    return np.array([[np.sum(W/(z - w)), np.sum(W*s/(z - w))] for z in ZS])


def rel(a, b):
    return float(np.max(np.abs(a - b))/np.max(np.abs(b)))


def stores():
    for baths, T, bins in [(1, 0.0, None), (1, 0.0, 200), (1, 2e-3, None),
                           (1, 2e-3, 200), (2, 0.0, 200), (2, 2e-3, 200),
                           (2, 2e-3, None)]:
        if baths == 1:
            st, G, kw = siam(-0.05, 0.1), 0.01, dict(n=12, keep=60)
        else:
            st, G, kw = cluster(2, v=0, v2=1), (0.05, 0.03), dict(n=6,
                                                                  keep=80)
        out = {}
        for store in ("full", "lean", "disk"):
            r = ns.impurity_poles(st, G, Lambda=2.5, D=1.0, z=0.3, T=T,
                                  bins_per_decade=bins, su2=False,
                                  store=store, adaptive=True, **kw)
            out[store] = np.array([resolvents(r, n) for n in st.ops])
        print("baths %d T %g bins %s: lean %.2g, disk %.2g of full"
              % (baths, T, bins, rel(out["lean"], out["full"]),
                 rel(out["disk"], out["full"])))


def baths():
    from test_nrg_adaptive_slopes import _raw_poles, _sens_error, tilted

    class Patch(object): # monkeypatch of pytest, for _raw_poles
        def setattr(self, obj, name, value):
            setattr(obj, name, value)
    old_add = ns._Collector.add
    _raw_poles(Patch()) # keep the poles of zero weight, in order
    L, h = 2.0, 1e-4

    def three(zz, **kw):
        return ns.impurity_poles(cluster(1, v=0, v2=0, v3=0),
                                 (0.05, 0.03, 0.04), n=(2, 2, 1), Lambda=L,
                                 D=1.0, z=zz, keep=None,
                                 dos=(None, tilted, None), su2=False,
                                 bins_per_decade=None, **kw)
    z = 5/6.
    r = three(z, adaptive=True)
    print("three baths, z = 5/6, keep None: |r - r_fd| %.2g"
          % _sens_error(r, three(z - h), three(z - 2*h), h, L,
                        backward=True))
    sz, sp = np.diag([0.5, -0.5]), np.array([[0.0, 1.0], [0.0, 0.0]])

    def spins(zz, **kw):
        return ns.channel_poles(np.zeros((2, 2)), [1, -1], [(sz, sp)]*2,
                                [0.3, 0.2], n=3, Lambda=L, z=zz, mesh="zp",
                                keep=None, step="pair", bins_per_decade=None,
                                **kw)
    r = spins(0.4, adaptive=True)
    print("two spin channels, pair step, keep None: |r - r_fd| %.2g"
          % _sens_error(r, spins(0.4 + h), spins(0.4 - h), h, L))
    ns._Collector.add = old_add
    for K, step in [(2, "pair"), (2, "interleaved"), (3, "interleaved")]:
        v = dict(v=0, v2=1) if K == 2 else dict(v=0, v2=1, v3=0)
        st = cluster(2, H=np.zeros((16, 16)), **v)
        zs = ns.channel_twists(0.3, K)
        if step == "pair":
            ch = [wc.wilson_chain(12, Lambda=2.5, band=(-0.7, 1.0),
                                  dos=tilted, z=0.3, mesh="zp")]*2
            eps, t = ns._interleave(ch)
            chan = None
        else:
            lens = (12, 12) if K == 2 else (12, 10, 4)
            ch = [wc.wilson_chain(m, Lambda=2.5, band=(-0.7, 1.0),
                                  dos=tilted, z=za, mesh="zp")
                  for m, za in zip(lens, zs)]
            eps, t, chan = ns.merge_chains(ch)
            chan = list(range(K)) + list(chan)
        eps = np.concatenate([[c[0][0] for c in ch], eps])
        hops = np.concatenate([[0.07, 0.05, 0.06][:K], t])
        shells = ns.iterate(st, eps, hops, keep=60, flip=True, step=step,
                            channels=chan, dz=(2*eps, 2*hops))
        err = max(np.max(np.abs(sh.d[l] - 2*sh.e[l]))/sh.omega
                  for sh in shells for l in sh.e if len(sh.e[l]))
        print("dz = 2 (eps, t), %d baths, %s, keep 60: max |d - 2e|/omega "
              "%.2g" % (K, step, err))
    for T in (0.0, 1e-2):
        for K in (2, 3):
            zs = [0.3, 0.3] if K == 2 else ns.channel_twists(0.3, 3)
            ch = [wc.wilson_chain(2, Lambda=L, band=(-0.7, 1.0), dos=tilted,
                                  z=za, mesh="zp") for za in zs]
            dch = [wc.wilson_chain_dz(2, Lambda=L, band=(-0.7, 1.0),
                                      dos=tilted, z=za, mesh="zp")
                   for za in zs]
            kw = dict(Lambda=L, D=1.0, keep=None, T=T, su2=False,
                      bins_per_decade=None, adaptive=True, n=2)
            if K == 2:
                small, big = cluster(2, v=0), cluster(2, v=0, v2=1)
                rs = ns.impurity_poles(small, 0.05, wilson=ch[0],
                                       wilson_dz=dch[0], **kw)
                rb = ns.impurity_poles(big, (0.05, 0.0), wilson=ch[0],
                                       wilson_dz=dch[0], step="pair", **kw)
            else:
                small = cluster(1, v=0, v2=0)
                big = cluster(1, v=0, v2=0, v3=0)
                rs = ns.impurity_poles(small, (0.05, 0.03), wilson=ch[:2],
                                       wilson_dz=dch[:2], step="interleaved",
                                       **kw)
                ch[2] = (ch[2][0][:1], ch[2][1][:0])
                dch[2] = (dch[2][0][:1], dch[2][1][:0])
                rb = ns.impurity_poles(big, (0.05, 0.03, 0.0), wilson=ch,
                                       wilson_dz=dch, step="interleaved",
                                       **kw)
            d = max(rel(resolvents(rb, n), resolvents(rs, n))
                    for n in small.ops)
            print("bath %d at Gamma = 0 against %d baths, T %g: %.2g"
                  % (K, K - 1, T, d))


def models():
    """(name, start, Gamma, keywords) of the comparisons on multiplets."""
    one = cluster(2, v=0)
    two = cluster(2, v=0, v2=1)
    three = cluster(2, v=0, v2=1, v3=0)
    return [("one bath", one, 0.05, dict(n=14, keep=120)),
            ("two baths, pair", two, (0.05, 0.03),
             dict(n=7, keep=200, step="pair")),
            ("two baths, interleaved", two, (0.05, 0.03),
             dict(n=7, keep=120, step="interleaved")),
            ("three baths", three, (0.05, 0.03, 0.04),
             dict(n=5, keep=150, step="interleaved"))]


def multiplets():
    big = [("one bath, binned", cluster(2, v=0), 0.05,
            dict(n=30, keep=1000, bins_per_decade=200)),
           ("two baths, pair, binned", cluster(2, v=0, v2=1), (0.05, 0.03),
            dict(n=14, keep=800, step="pair", bins_per_decade=200))]
    small = [(a, b, c, dict(d, bins_per_decade=None))
             for a, b, c, d in models()]
    for name, st, G, kw in small + big:
        for T in (0.0, 2e-3):
            out = {}
            t0 = {}
            for su2 in (False, "auto"):
                t1 = time.time()
                r = ns.impurity_poles(st, G, Lambda=2.5, D=1.0, z=0.3, T=T,
                                      su2=su2, adaptive=True, **kw)
                t0[su2] = time.time() - t1
                assert r.su2 == (su2 == "auto")
                out[su2] = (np.array([resolvents(r, n) for n in st.ops]), r)
            ra = out[False][1]
            trunc = bool(np.any(ra.nkept[1:] < 4*ra.nkept[:-1]))
            print("%s, T %g, keep %d (truncates %s): W and W r %.2g, "
                  "slope_ambiguity abelian %.2g multiplets %.2g, %.1f s "
                  "against %.1f s"
                  % (name, T, kw["keep"], trunc,
                     rel(out["auto"][0], out[False][0]),
                     ra.slopes["slope_ambiguity"],
                     out["auto"][1].slopes["slope_ambiguity"], t0["auto"],
                     t0[False]))
    # a spin cluster with the seed of Wilson site 0, on a tilted band
    from test_nrg_adaptive_slopes import tilted
    eps, t = wc.wilson_chain(20, Lambda=2.5, band=(-0.7, 1.0), dos=tilted,
                             z=0.3, mesh="zp")
    de, dt = wc.wilson_chain_dz(20, Lambda=2.5, band=(-0.7, 1.0),
                                dos=tilted, z=0.3, mesh="zp")
    for T in (0.0, 2e-3):
        kw = dict(keep=200, T=T, bins_per_decade=None, adaptive=True,
                  dz=(de[1:], dt), seed=[de[0]])
        sa = ns.spin_cluster_shell(ns=2, Js=0.2, JK=0.3, U=0.1, eps0=eps[0],
                                   omega=1.0)
        sb = nrgsu2.spin_cluster_shell(ns=2, Js=0.2, JK=0.3, U=0.1,
                                       eps0=eps[0], omega=1.0)
        a = ns.spectral_poles(sa, eps[1:], t, **kw)
        b = nrgsu2.spectral_poles(sb, eps[1:], t, **kw)
        d = max(rel(resolvents(b, n), resolvents(a, n)) for n in sa.ops)
        print("two spins with the seed, tilted band, T %g: %.2g" % (T, d))


def curves():
    es = np.concatenate([-np.geomspace(0.5, 1e-4, 120),
                         np.geomspace(1e-4, 0.5, 120)])
    for name, st, G, kw in models()[:2]:
        for T in (0.0, 1e-3):
            A = {}
            for su2 in (False, "auto"):
                _, A[su2], info = ns.impurity_didv(
                    es, st, G, T, nz=2, b=0.3, Lambda=2.5, D=1.0, su2=su2,
                    adaptive=True, **kw)
                assert info["su2"] == (su2 == "auto")
            d = max(rel(A["auto"][k], A[False][k]) for k in A[False])
            print("%s, T %g: dI/dV on multiplets against abelian %.2g of "
                  "the peak" % (name, T, d))


def extra():
    """The decoupled site on multiplets (a second bath at Gamma = 0), and
    the curves of two and three baths on the interleaved step."""
    st = cluster(2, v=0, v2=1)
    for T in (0.0, 2e-3):
        out = {}
        for su2 in (False, "auto"):
            r = ns.impurity_poles(st, (0.05, 0.0), n=7, Lambda=2.5, D=1.0,
                                  z=0.3, keep=200, T=T, step="pair",
                                  bins_per_decade=None, su2=su2,
                                  adaptive=True)
            out[su2] = np.array([resolvents(r, n) for n in st.ops])
        print("pair step, second bath at Gamma = 0, T %g: multiplets "
              "against abelian %.2g" % (T, rel(out["auto"], out[False])))
    es = np.concatenate([-np.geomspace(0.5, 1e-3, 30),
                         np.geomspace(1e-3, 0.5, 30)])
    for K in (2, 3):
        v = dict(v=0, v2=1) if K == 2 else dict(v=0, v2=1, v3=0)
        A = {}
        for su2 in (False, "auto"):
            _, A[su2], _ = ns.impurity_didv(
                es, cluster(2, **v), (0.05, 0.03, 0.04)[:K], 0.0, nz=2,
                b=0.3, n=5, Lambda=2.5, D=1.0, keep=120, step="interleaved",
                su2=su2, adaptive=True)
        print("%d baths, interleaved, dI/dV on multiplets against abelian "
              "%.2g of the peak"
              % (K, max(rel(A["auto"][k], A[False][k]) for k in A[False])))


def cost():
    for keep in (500, 1000, 2000):
        for T in (0.0, 1e-4):
            tt = {}
            for su2 in (False, "auto"):
                for ad in (False, True):
                    t0 = time.time()
                    r = ns.impurity_poles(siam(), 0.0052, n=30, Lambda=2.5,
                                          D=1.0, z=0.25, keep=keep, T=T,
                                          su2=su2, adaptive=ad)
                    tt[(su2, ad)] = time.time() - t0
                    assert r.su2 == (su2 == "auto")
            print("siam keep %d T %g: abelian %.2f s, adaptive %.2f s; "
                  "multiplets %.2f s, adaptive %.2f s (%.1f times faster)"
                  % (keep, T, tt[(False, False)], tt[(False, True)],
                     tt[("auto", False)], tt[("auto", True)],
                     tt[(False, True)]/tt[("auto", True)]))
    st = cluster(2, v=0, v2=1)
    for keep in (500, 1000):
        for T in (0.0, 1e-4):
            tt = {}
            for su2 in (False, "auto"):
                for ad in (False, True):
                    t0 = time.time()
                    ns.impurity_poles(st, (0.05, 0.03), n=16, Lambda=2.5,
                                      D=1.0, z=0.25, keep=keep, T=T,
                                      su2=su2, adaptive=ad, step="pair")
                    tt[(su2, ad)] = time.time() - t0
            print("two orbitals, two baths (pair), keep %d T %g: abelian "
                  "%.2f s, adaptive %.2f s; multiplets %.2f s, adaptive "
                  "%.2f s (%.1f times faster)"
                  % (keep, T, tt[(False, False)], tt[(False, True)],
                     tt[("auto", False)], tt[("auto", True)],
                     tt[(False, True)]/tt[("auto", True)]))


def memory_one(store, ad):
    """One run of the siam at keep 1000 and T = 1e-4: its peak memory, and
    the largest size of the bins of the discarded pairs after a trim."""
    import resource
    peak = [0]
    old_trim = ns._Lean.trim

    def size(lean):
        tot = 0
        for col in lean.bins.values():
            c = getattr(col, "cells", None)
            if c is None:
                tot += col.pos.nbytes + col.neg.nbytes
                continue
            if c.keys is not None:
                tot += c.keys.nbytes + c.vals.nbytes
            tot += sum(k.nbytes + v.nbytes for k, v in c.pend)
        return tot

    def trim(self, sh, n, Ud=None):
        out = old_trim(self, sh, n, Ud=Ud)
        peak[0] = max(peak[0], size(self))
        return out
    ns._Lean.trim = trim
    ns.impurity_poles(siam(), 0.0052, n=30, Lambda=2.5, D=1.0, z=0.25,
                      keep=1000, T=1e-4, su2=False, store=store,
                      adaptive=ad == "1")
    print("store %s, adaptive %s: peak memory %.0f MB, bins of the "
          "discarded pairs in memory at most %.1f MB"
          % (store, ad, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
             /1024, peak[0]/2**20))


def memory():
    import subprocess
    for store in ("lean", "disk"):
        for ad in ("0", "1"):
            out = subprocess.run([sys.executable, __file__, "memory_one",
                                  store, ad], capture_output=True,
                                 text=True)
            print(out.stdout.strip().splitlines()[0])


if __name__ == "__main__":
    t0 = time.time()
    if sys.argv[1] == "memory_one":
        memory_one(*sys.argv[2:4])
        sys.exit(0)
    {"stores": stores, "baths": baths, "multiplets": multiplets,
     "curves": curves, "cost": cost, "memory": memory,
     "extra": extra}[sys.argv[1]]()
    print("done in %.0f s" % (time.time() - t0))
