"""Phase 2 of docs/adaptive_broadening_plan.md, the measurements: the
adaptive kernel on raw and on binned poles of the resonant level of NRG
Ljubljana's benchmark, the position of a (w, r) cell, the cost of the
binning and of the kernel, R_MAX at T > 0, and the Kondo peak in a field.

    PYTHONPATH=src python docs/adaptive_broadening/phase2.py kernel
"""
import os
import sys
import time
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from prototype import lorentz, RW, rms, EPS_D, GAMMA  # noqa: E402
from dmrgpy import nrgspectral as ns  # noqa: E402
from dmrgpy.ysrtk import zaverage as za  # noqa: E402

warnings.simplefilter("ignore")
L, N = 2.5, 30


def orbital(ed, U):
    a, Z, I = np.array([[0.0, 1.0], [0.0, 0.0]]), np.diag([1.0, -1.0]), np.eye(2)
    cu, cd = np.kron(a, I), np.kron(Z, a)
    nu, nd = cu.T @ cu, cd.T @ cd
    return ns.fermion_impurity_shell(*ns.dense_cluster_blocks(
        ed*(nu + nd) + U*nu @ nd, [cu], [cd]))


def level_curves(keep, nz=4, bins=None, T=0.0, es=RW):
    """The fixed and the adaptive curve of the resonant level, alpha 1."""
    b = np.log(L)/nz
    start = orbital(EPS_D, 0.0)
    A = dict(fixed=0.0, adaptive=0.0)
    res = [ns.impurity_poles(start, GAMMA, n=N, Lambda=L, D=1.0, z=z,
                             mesh="zp", keep=keep, T=T, bins_per_decade=bins,
                             su2=False, adaptive=True)
           for z in za.twists(nz)]
    floor = ns.FLOOR*max(r.omega_n[-1] for r in res)
    for r in res:
        kw = dict(T=T, omega_N=r.omega_n[-1], b=b, floor=floor)
        A["fixed"] = A["fixed"] + ns.curve(es, r.omega, r.weight, **kw)
        A["adaptive"] = A["adaptive"] + ns.curve(es, r.omega, r.weight,
                                                 sens=r.sens, **kw)
    return {k: v/nz for k, v in A.items()}, res


def kernel():
    """Raw poles: the rms within 6 Gamma of eps_d, fixed and adaptive."""
    out = {}
    for keep in (256, 1000):
        t0 = time.time()
        A, res = level_curves(keep)
        ex = lorentz(RW)
        e = {k: rms(v, ex) for k, v in A.items()}
        pk = {k: np.max(v)/np.max(ex) for k, v in A.items()}
        print("raw poles keep %d: rms fixed %.3f adaptive %.3f; peak over "
              "the exact one fixed %.3f adaptive %.3f; %d poles, %.0f s"
              % (keep, e["fixed"], e["adaptive"], pk["fixed"],
                 pk["adaptive"], sum(len(r.omega) for r in res),
                 time.time() - t0), flush=True)
        out["raw_%d" % keep] = np.array([e["fixed"], e["adaptive"]])
    return out


def binned():
    """Binned poles (200 per decade, the (w, r) cells): the rms, the peak,
    the number of poles and the time, against the raw poles at keep 256."""
    out = {}
    ex = lorentz(RW)
    for keep in (256, 1000):
        t0 = time.time()
        A, res = level_curves(keep, bins=200)
        e = {k: rms(v, ex) for k, v in A.items()}
        pk = {k: np.max(v)/np.max(ex) for k, v in A.items()}
        print("binned keep %d: rms fixed %.3f adaptive %.3f; peak fixed %.3f "
              "adaptive %.3f; %d cells, %.0f s"
              % (keep, e["fixed"], e["adaptive"], pk["fixed"],
                 pk["adaptive"], sum(len(r.omega) for r in res),
                 time.time() - t0), flush=True)
        out["binned_%d" % keep] = np.array([e["fixed"], e["adaptive"]])
        if keep == 256:
            Ar, _ = level_curves(keep)
            for k in ("fixed", "adaptive"):
                d = np.max(np.abs(A[k] - Ar[k]))/np.max(Ar[k])
                print("    %s: binned against raw %.1e of the peak" % (k, d))
    return out


def position():
    """Where a (w, r) cell puts its pole: the geometric centre of its
    frequency bin, the |W|-weighted mean of ln|w|, or the W-weighted
    (signed) mean, each broadened with the r of the cell, against the
    adaptive curve of the raw poles, within 6 Gamma and on the tails."""
    start = orbital(EPS_D, 0.0)
    nz, keep = 4, 256
    b = np.log(L)/nz
    TW = np.concatenate([-np.geomspace(0.5, 1e-4, 300),
                         np.geomspace(1e-4, 0.5, 300)])
    grids = dict(peak=RW, tails=TW)
    A = {k: {g: 0.0 for g in grids} for k in ("raw", "centre", "abs",
                                               "signed")}
    worst = 0.0
    for z in za.twists(nz):
        r = ns.impurity_poles(start, GAMMA, n=N, Lambda=L, D=1.0, z=z,
                              mesh="zp", keep=keep, bins_per_decade=None,
                              su2=False, adaptive=True)
        w, W, s = r.omega, r.weight, r.sens
        w0 = r.omega_n[-1]
        col = ns._Collector(200, 1e-4*w0, 2.0)
        ci = col.cell_index(w, s)
        n = len(ci.keys)
        aW = np.abs(W)

        def bc(x):
            return np.bincount(ci.inv, weights=x, minlength=n)
        sW, saW = bc(W), bc(aW)
        f = ci.keys//ns.R_BINS
        sign = np.where((f - 1) % 2 == 0, 1.0, -1.0)
        rc = np.exp(bc(aW*ci.lr)/np.where(saW > 0, saW, 1.0))
        cen = 10.0**(col.lw0 + ((f - 1)//2 + 0.5)/col.nper)
        with np.errstate(divide="ignore", invalid="ignore"):
            sgn = np.exp(bc(W*ci.lw)/sW)
        pos = dict(centre=sign*cen, abs=sign*np.exp(bc(aW*ci.lw)/saW),
                   signed=sign*sgn)
        ok = (sW != 0.0) & (f > 0)
        bad = ok & ~np.isfinite(pos["signed"])
        worst = max(worst, float(np.sum(np.abs(sW[bad]))/np.sum(np.abs(sW))))
        for g, es in grids.items():
            A["raw"][g] = A["raw"][g] + ns.curve(es, w, W, omega_N=w0, b=b,
                                                 sens=s)
            for k, om in pos.items():
                sel = ok & np.isfinite(om)
                A[k][g] = A[k][g] + ns.curve(es, om[sel], sW[sel], omega_N=w0,
                                             b=b, sens=rc[sel])
    out = {}
    for k in ("centre", "abs", "signed"):
        d = {g: np.max(np.abs(A[k][g] - A["raw"][g]))/np.max(np.abs(A["raw"][g]))
             for g in grids}
        print("cell pole at the %s: against the raw poles %.1e of the peak "
              "within 6 Gamma, %.1e on the tails" % (k, d["peak"], d["tails"]))
        out["position_" + k] = np.array([d["peak"], d["tails"]])
    print("signed mean: share of |W| in cells where it is not defined %.1e"
          % worst)
    return out


def kondo():
    """One Kondo spin (zp mesh, Lambda 4) in a field B of 10 to 100 T_K:
    the Zeeman peak of the tip spectrum, adaptive at nz 4 against fixed
    at nz 4 and at nz 32 with b nz constant (alpha 1)."""
    from dmrgpy import nrgthermo
    out = {}
    Lam, J = 4.0, 0.3
    res = nrgthermo.kondo_nrg(70, J=J, Lambda=Lam, mesh="zp", keep=400)
    TK = nrgthermo.kondo_temperature(res)["T_K"]
    print("T_K = %.3e (J = %g, Lambda = %g, zp)" % (TK, J, Lam), flush=True)
    for keep in (100, 400):
        for ratio in (10.0, 100.0):
            B = ratio*TK
            es = np.concatenate([-np.geomspace(1.0, B/20, 300),
                                 np.geomspace(B/20, 1.0, 300)])
            n = int(np.ceil(2*np.log(10/(B/100))/np.log(Lam))) + 2
            b4 = np.log(Lam)/4
            kw = dict(ns=1, n=n, JK=J, B=B, Lambda=Lam, mesh="zp", keep=keep,
                      continuum_norm=False)
            t0 = time.time()
            A = dict(fixed=ns.stm_spectrum(es, nz=4, b=b4, **kw)[1],
                     adaptive=ns.stm_spectrum(es, nz=4, b=b4, adaptive=True,
                                              **kw)[1])
            t1 = time.time()
            A["ref32"] = ns.stm_spectrum(es, nz=32, b=b4*4/32, **kw)[1]
            t2 = time.time()
            line = "keep %d B %g T_K (n %d): " % (keep, ratio, n)
            for side, sel in (("w>0", es > 0), ("w<0", es < 0)):
                pk = {k: (es[sel][np.argmax(v[sel])], np.max(v[sel]))
                      for k, v in A.items()}
                line += "%s peak at B x [%s] height [%s]; " % (side, " ".join(
                    "%s %.3f" % (k, pk[k][0]/B) for k in A), " ".join(
                    "%s %.3f" % (k, pk[k][1]) for k in A))
                out["kondo_%d_%g_%s" % (keep, ratio, side)] = np.array(
                    [[pk[k][0], pk[k][1]] for k in ("fixed", "adaptive",
                                                    "ref32")])
            print(line + "%.0f s for nz 4, %.0f s for nz 32" % (t1 - t0, t2 - t1),
                  flush=True)
            out["kondo_curves_%d_%g" % (keep, ratio)] = np.array(
                [es, A["fixed"], A["adaptive"], A["ref32"]])
    return out


def cost():
    """The cost of the cells and of the per-pole kernel: impurity_poles
    binned without and with adaptive (forward pass with the slopes and
    the cells), and the kernel on the binned poles (curve without and
    with sens), the siam at Lambda 2.5, n 30, one twist, T = 0 and 1e-4."""
    out = {}
    start = orbital(-0.079, 0.1)
    es = np.concatenate([-np.geomspace(1.0, 1e-6, 400),
                         np.geomspace(1e-6, 1.0, 400)])
    for T in (0.0, 1e-4):
        for keep in (500, 1000, 2000):
            tt = {}
            for ad in (False, True):
                best = np.inf
                for _ in range(1 if keep > 1000 else 2):
                    t0 = time.time()
                    r = ns.impurity_poles(start, 0.0052, n=N, Lambda=L, D=1.0,
                                          z=0.25, keep=keep, T=T, su2=False,
                                          adaptive=ad)
                    best = min(best, time.time() - t0)
                tt[ad] = best
                t0 = time.time()
                ns.curve(es, r.omega, r.weight, T=T, omega_N=r.omega_n[-1],
                         b=0.25, sens=r.sens if ad else None)
                tt["k%d" % ad] = time.time() - t0
                tt["n%d" % ad] = len(r.omega)
            print("T %g keep %d: poles %.2f s, adaptive %.2f s (+%.0f%%); "
                  "kernel %.2f s on %d bins, %.2f s on %d cells"
                  % (T, keep, tt[False], tt[True],
                     100*(tt[True]/tt[False] - 1), tt["k0"], tt["n0"],
                     tt["k1"], tt["n1"]), flush=True)
            out["cost_%g_%d" % (T, keep)] = np.array(
                [tt[False], tt[True], tt["k0"], tt["k1"], tt["n0"], tt["n1"]])
    return out


def rmax_t():
    """R_MAX at T > 0 on raw poles: the siam of NRG Ljubljana's example,
    Lambda 2.5, nz 4, keep 256, T = 1e-4 and 1e-6; the share of |W|
    above r = 2 and 8, and A(w) broadened with omega0 = T (no Fermi
    function of the tip, which would only smooth it) at R_MAX = 8 against
    2."""
    out = {}
    start = orbital(-0.079, 0.1)
    es = np.concatenate([-np.geomspace(0.5, 1e-7, 300),
                         np.geomspace(1e-7, 0.5, 300)])
    nz, b = 4, np.log(L)/4
    for T in (1e-4, 1e-6):
        share = np.zeros(3)
        A = {2.0: 0.0, 8.0: 0.0}
        res = [ns.impurity_poles(start, 0.0052, n=N, Lambda=L, D=1.0, z=z,
                                 keep=256, T=T, su2=False, adaptive=True,
                                 bins_per_decade=None)
               for z in za.twists(nz)]
        for r in res:
            aW = np.abs(r.weight)
            share += np.array([np.sum(aW), np.sum(aW[r.sens > 2]),
                               np.sum(aW[r.sens > 8])])
            for cap in (2.0, 8.0):
                ns.R_MAX = cap
                try:
                    A[cap] = A[cap] + ns.curve(es, r.omega, r.weight, T=T,
                                               b=b, sens=r.sens,
                                               tip_fermi=False)
                finally:
                    ns.R_MAX = 2.0
        d = np.max(np.abs(A[8.0] - A[2.0]))/np.max(np.abs(A[2.0]))
        print("T %g: share of |W| above r = 2 %.2e, above 8 %.2e; A at "
              "R_MAX 8 against 2: %.1e of the peak"
              % (T, share[1]/share[0], share[2]/share[0], d), flush=True)
        out["rmaxT_%g" % T] = np.array([share[1]/share[0],
                                        share[2]/share[0], d])
    return out


def certs():
    """The certificates on the cases of the tests: the resonant level
    (impurity_didv, keep 256 and 1000, with the keep check) and the Kondo
    spin at 100 T_K (stm_spectrum, keep 100 and 400)."""
    from dmrgpy import nrgthermo
    out = {}
    st = orbital(EPS_D, 0.0)
    for keep in (256, 1000):
        for ad in (False, True):
            with warnings.catch_warnings(record=True) as rec:
                warnings.simplefilter("always")
                _, A, info = ns.impurity_didv(
                    RW, st, GAMMA, 0.0, nz=4, b=np.log(L)/4, n=N, Lambda=L,
                    D=1.0, keep=keep, spin_factor=1.0, su2=False,
                    adaptive=ad, keep_check=True)
            name = list(A)[0]
            c = dict(comb=info["comb"][name],
                     keep_change=info["keep_change"][name], alpha=info["alpha"])
            if ad:
                c.update(negative=info["negative"][name],
                         narrowest=info["narrowest"],
                         slope_ambiguity=info["slope_ambiguity"],
                         dz_checks=info["dz_checks"])
            print("resonant level keep %d adaptive %s: %s; warnings: %s"
                  % (keep, ad, c, [str(w.message)[:70] for w in rec
                                   if issubclass(w.category, RuntimeWarning)]),
                  flush=True)
    res = nrgthermo.kondo_nrg(70, J=0.3, Lambda=4.0, mesh="zp", keep=200)
    TK = nrgthermo.kondo_temperature(res)["T_K"]
    B = 100*TK
    es = np.concatenate([-np.geomspace(1.0, B/20, 300),
                         np.geomspace(B/20, 1.0, 300)])
    n = int(np.ceil(2*np.log(1e3/B)/np.log(4.0))) + 2
    for keep in (100, 400):
        with warnings.catch_warnings(record=True) as rec:
            warnings.simplefilter("always")
            _, A, info = ns.stm_spectrum(es, ns=1, n=n, JK=0.3, B=B,
                                         Lambda=4.0, mesh="zp", keep=keep,
                                         continuum_norm=False, nz=4,
                                         b=np.log(4.0)/4, adaptive=True,
                                         keep_check=True)
        c = {k: info[k] for k in ("comb", "negative", "narrowest",
                                  "slope_ambiguity", "dz_checks",
                                  "keep_change", "alpha")}
        print("Kondo spin at 100 T_K keep %d: %s; warnings: %s"
              % (keep, c, [str(w.message)[:70] for w in rec
                           if issubclass(w.category, RuntimeWarning)]),
              flush=True)
    return out


def signs():
    """The signs of the weights of raw poles: the share of |W| with W < 0,
    and the share of |W| in (frequency, r) cells that hold weights of both
    signs, on the resonant level and on the siam (U > 0), keep 256, T = 0
    and T = 1e-4."""
    out = {}
    for name, ed, U, G in (("resonant level", EPS_D, 0.0, GAMMA),
                           ("siam", -0.079, 0.1, 0.0052)):
        for T in (0.0, 1e-4):
            neg, mixed, tot = 0.0, 0.0, 0.0
            for z in za.twists(4):
                r = ns.impurity_poles(orbital(ed, U), G, n=N, Lambda=L, D=1.0,
                                      z=z, keep=256, T=T, su2=False,
                                      adaptive=True, bins_per_decade=None)
                w, W, sn = r.omega, r.weight, r.sens
                aW = np.abs(W)
                tot += np.sum(aW)
                neg += np.sum(aW[W < 0])
                col = ns._Collector(200, 1e-4*r.omega_n[-1], 2.0)
                ci = col.cell_index(w, sn)
                n = len(ci.keys)
                sW = np.bincount(ci.inv, weights=W, minlength=n)
                saW = np.bincount(ci.inv, weights=aW, minlength=n)
                mix = np.abs(sW) < saW*(1 - 1e-12)
                mixed += np.sum(saW[mix])
            print("%s T %g: share of |W| with W < 0 %.2e, in cells of both "
                  "signs %.2e" % (name, T, neg/tot, mixed/tot), flush=True)
            out["signs_%s_%g" % (name.split()[0], T)] = np.array(
                [neg/tot, mixed/tot])
    return out


if __name__ == "__main__":
    part = sys.argv[1]
    t0 = time.time()
    out = dict(kernel=kernel, binned=binned, position=position, kondo=kondo,
               cost=cost, rmax_t=rmax_t, certs=certs, signs=signs)[part]()
    np.savez_compressed(os.path.join(HERE, "phase2_%s.npz" % part), **out)
    print("done in %.0f s" % (time.time() - t0))
