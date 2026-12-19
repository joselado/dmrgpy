"""Phase 0 of docs/adaptive_broadening_plan.md: a single-particle prototype
of adaptive broadening. It builds the z derivative of the Wilson chain,
takes the slopes of the one-body levels of a resonant level and of a
classical spin on a superconductor by Hellmann-Feynman, and compares the
z-averaged spectra of the fixed and the adaptive log-Gaussian with the
continuum. No library module changes. The numbers go to phase0.npz next
to this file, and a summary to stdout.

    PYTHONPATH=src python docs/adaptive_broadening/prototype.py
"""
import os
import time

import numpy as np

from dmrgpy import wilsonchain
from dmrgpy.ysr import lambda_factor
from dmrgpy.ysrtk import zaverage as za

HERE = os.path.dirname(os.path.abspath(__file__))
H_STEP = 1e-4                # step in z of the chain derivative
BIN = np.log(10.0)/200.0     # one frequency bin at 200 bins per decade
R_MIN = 1.0/64.0             # the lowest r bin of the plan
EPS_D, GAMMA = -0.05, 1e-3   # the resonant level, D = 1
DELTA, VCL = 1e-3, 0.5/(np.pi*0.5)  # the classical spin of test_ysr_zaverage
ALPHAS = np.array([0.5, 0.625, 0.75, 0.875, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5,
                   3.0, 3.5, 4.0])
# rules for the width: (r floor, R_MAX, the two floors of the plan on b r)
RULES = {"plan": (0.0, 2.0, True), "plan8": (0.0, 8.0, True),
         "bare": (R_MIN, 2.0, False), "ljub": (None, 8.0, False)}
OUT = {}


def tilted(e):
    return 1.0 + 0.8*e + 0.5*e*e


DOS = {"flat": (None, (-1.0, 1.0)), "tilted": (tilted, (-0.7, 1.0))}


def chain(n, L, band, dos, nint, z, mesh):
    eps, t = wilsonchain.wilson_chain(n, Lambda=L, band=band, dos=dos,
                                      nint=nint, z=z, mesh=mesh)
    return np.concatenate([eps, t])


def wilson_chain_dz(n, L, band, dos, nint, z, mesh, h=H_STEP, rule="plan"):
    """(deps/dx, dt/dx), x = z ln(Lambda), by second-order differences.
    z = 0 is Z = 1: backward, from the chains at 1 - h and 1 - 2h with
    nint - 1 intervals. rule="forward" takes z = 0 from above instead."""
    def f(zz, ni=nint):
        return chain(n, L, band, dos, ni, zz, mesh)
    if z == 0.0 and rule == "plan":
        d = 3*f(0.0) - 4*f(1 - h, nint - 1) + f(1 - 2*h, nint - 1)
    elif z <= h: # the plan's forward branch; it fails h against h/2, since
        # near 0+ the chain moves on the scale of z itself
        d = -3*f(z) + 4*f(z + h) - f(z + 2*h)
    elif z + h >= 1.0:
        d = 3*f(z) - 4*f(z - h) + f(z - 2*h)
    else:
        d = f(z + h) - f(z - h)
    d = d/(2*h*np.log(L))
    return d[:n], d[n:]


def scale(c, n):
    """|t_n| for eps_n and t_n, the energy scale of each entry of c."""
    t = np.abs(c[n:])
    return np.concatenate([t, t[-1:], t])


def stencil_checks(n=30, L=2.0):
    nint, ds = n + 20, 10.0**-np.arange(3, 10)
    OUT["st_d"], rows = ds, []
    for mesh in ("mean", "zp"):
        for name, (dos, band) in DOS.items():
            key = "st_%s_%s" % (mesh, name)
            c0 = chain(n, L, band, dos, nint, 0.0, mesh)
            sc = scale(c0, n)
            jump = np.array([np.abs(chain(n, L, band, dos, nint, d, mesh)
                                    - c0)/sc for d in ds])
            cont = np.array([np.abs(chain(n, L, band, dos, nint - 1, 1 - d,
                                          mesh) - c0)/sc for d in ds])
            OUT[key + "_jump"], OUT[key + "_cont"] = jump, cont
            cross = [int(np.argmax(j[n:] > 1e-2)) if np.any(j[n:] > 1e-2) else -1
                     for j in jump]
            zs = [0.0, 0.5*H_STEP, 0.25, 0.5, 0.75, 1 - 0.5*H_STEP]
            deep, hh, dev, last = slice(n//2, n - 1), [], [], []
            for z in zs:
                cz = chain(n, L, band, dos, nint, z, mesh)
                a = np.concatenate(wilson_chain_dz(n, L, band, dos, nint, z,
                                                   mesh))
                b = np.concatenate(wilson_chain_dz(n, L, band, dos, nint, z,
                                                   mesh, h=H_STEP/2))
                hh.append(np.max(np.abs(a - b)/scale(cz, n)))
                rel = np.abs(a + cz)[n:]/np.abs(cz[n:])
                dev.append(np.max(rel[deep]))
                last.append(rel[-1])
                if z == 0.0:
                    OUT[key + "_dtdx0"] = a[n:]/cz[n:]
                    epsdev = np.max(np.abs(a + cz)[:n][deep]/scale(cz, n)[:n][deep])
            fwd = wilson_chain_dz(n, L, band, dos, nint, 0.0, mesh, rule="forward")
            zn = (1e-3, 1e-2, 1/16., 1/8.)
            near = [np.max(np.abs(wilson_chain_dz(n, L, band, dos, nint, z, mesh)[1]
                                  / chain(n, L, band, dos, nint, z, mesh)[n:]))
                    for z in zn]
            OUT[key + "_hh"], OUT[key + "_near"] = np.array(hh), np.array(near)
            rows.append((key, np.max(jump[:, n:][:, deep]), np.max(cont[-1]),
                         max(dev), max(last), epsdev,
                         np.max(np.abs(fwd[1]/c0[n:])), hh, near, cross))
    for r in rows:
        print("%-14s jump %.2f  cont(1e-9) %.1e  |dt/dx/t+1| deep %.1e, last "
              "bond %.1e  |deps/dx+eps|/t deep %.1e  fwd at 0 %.1e"
              % r[:7])
        print("    h vs h/2 at z=%s: %s" % (zs, ["%.1e" % x for x in r[7]]))
        print("    max|dt/dx|/t at z=%s: %s  crossover site against d %s"
              % (zn, ["%.1f" % x for x in r[8]], r[9]))
    OUT["st_rows"] = np.array([r[1:7] for r in rows])
    OUT["st_z"] = np.array(zs)


def onebody(e0, v, eps, t):
    n = len(eps)
    h = np.zeros((n + 1, n + 1))
    h[0, 0], h[0, 1], h[1, 0] = e0, v, v
    h[1:, 1:] = np.diag(eps) + np.diag(t, 1) + np.diag(t, -1)
    return h


def slopes(H, dH):
    E, V = np.linalg.eigh(H)
    return E, V, np.einsum("ik,ij,jk->k", V, dH, V)


def level_h(L, z, mesh, n, nint, dz=True, rule="plan"):
    tD = np.sqrt(2*GAMMA/np.pi*(lambda_factor(L) if mesh == "mean" else 1.0))
    eps, t = wilsonchain.wilson_chain(n, Lambda=L, nint=nint, z=z, mesh=mesh)
    if not dz:
        return onebody(EPS_D, tD, eps, t)
    de, dt = wilson_chain_dz(n, L, (-1.0, 1.0), None, nint, z, mesh, rule=rule)
    return onebody(EPS_D, tD, eps, t), onebody(0.0, 0.0, de, dt), abs(t[-1])


def bdg_h(L, z, mesh, n, nint, v, dz=True):
    eps, t = wilsonchain.wilson_chain(n, Lambda=L, nint=nint, z=z, mesh=mesh)
    pair = DELTA*np.eye(n)
    H = np.block([[onebody(0, 0, eps, t)[1:, 1:], pair],
                  [pair, -onebody(0, 0, eps, t)[1:, 1:]]])
    vv = v*(lambda_factor(L) if mesh == "mean" else 1.0)
    H[0, 0] += vv
    H[n, n] += vv
    if not dz:
        return H
    de, dt = wilson_chain_dz(n, L, (-1.0, 1.0), None, nint, z, mesh)
    dh = onebody(0, 0, de, dt)[1:, 1:]
    return H, np.block([[dh, 0*dh], [0*dh, -dh]]), abs(t[-1])


def poles(make, L, z, mesh, n, **kw):
    """(E, weight on the first orbital, Hellmann-Feynman slope, omega0)."""
    H, dH, w0 = make(L, z, mesh, n, n + 20, **kw)
    E, V, S = slopes(H, dH)
    return E, V[0]**2, S, w0


def fd_check(make, L, mesh, n, **kw):
    """Largest |HF slope - difference of the eigenvalues|/|E|, in units of
    r, at z = 0 (backward, Z = 1) and two central twists."""
    nint, h, worst = n + 20, H_STEP, 0.0
    ev = lambda z, ni=nint: np.linalg.eigvalsh(make(L, z, mesh, n, ni, dz=False, **kw))
    for z in (0.0, 0.25, 0.5):
        E, W, S, w0 = poles(make, L, z, mesh, n, **kw)
        if z == 0.0:
            fd = 3*ev(0.0) - 4*ev(1 - h, nint - 1) + ev(1 - 2*h, nint - 1)
        else:
            fd = ev(z + h) - ev(z - h)
        worst = max(worst, np.max(np.abs(S - fd/(2*h*np.log(L)))/np.abs(E)))
    return worst


def density(es, w, W, bk, omega0, gap=0.0):
    """zaverage.broaden_poles with one width per pole: the log-Gaussian in
    xi = sqrt(w^2 - gap^2), its Gaussian crossover below omega0, the map
    back to w; no subgap poles."""
    es = np.asarray(es, dtype=float)
    A, xe = np.zeros(len(es)), np.sqrt(np.maximum(es*es - gap*gap, 0.0))
    for sign in (1.0, -1.0):
        out, on = sign*es > gap, sign*w > gap
        if not (np.any(out) and np.any(on)):
            continue
        xp, wp, bp = np.sqrt(w[on]**2 - gap*gap), W[on], bk[on]
        x = xe[out][:, None]
        with np.errstate(divide="ignore", over="ignore", under="ignore"):
            hc = np.where(xp >= omega0, 1.0,
                          np.exp(-(np.log(xp/omega0)/bp)**2))
            lg = np.exp(-(np.log(x/xp)/bp - bp/4)**2)/(bp*x*np.sqrt(np.pi))
            g = ((np.exp(-((x - xp)/omega0)**2) + np.exp(-((x + xp)/omega0)**2))
                 / (omega0*np.sqrt(np.pi)))
        d = (hc*lg + (1.0 - hc)*g) @ wp
        A[out] += d*np.abs(es[out])/xe[out] if gap > 0.0 else d
    return A


def sens(E, S, gap):
    """r = |w dw/dx|/(w^2 - gap^2), and 1 for a subgap pole."""
    xi2 = E*E - gap*gap
    return np.where(xi2 > 0.0, np.abs(E*S)/np.where(xi2 > 0.0, xi2, 1.0), 1.0)


def widths(b, r, xi, omega0, rule, L):
    if rule == "fixed":
        return np.full(len(r), b)
    lo, hi, floors = RULES[rule]
    lo = 0.01/np.log(L) if lo is None else lo # NRG Ljubljana: s >= 0.01
    bk = b*np.clip(r, lo, hi)
    if floors:
        bk = np.maximum(bk, BIN)
        bk = np.maximum(bk, omega0/np.maximum(xi, 1e-300))
    return bk


def zavg(es, plist, b, rule, L, gap=0.0):
    A = np.zeros(len(es))
    for E, W, S, w0 in plist:
        xi = np.sqrt(np.maximum(E*E - gap*gap, 0.0))
        A += density(es, E, W, widths(b, sens(E, S, gap), xi, w0, rule, L), w0, gap)
    return A/len(plist)


def lorentz(w):
    shift = GAMMA/np.pi*np.log(np.abs((1 + w)/(1 - w)))
    return GAMMA/np.pi/((w - EPS_D - shift)**2 + GAMMA**2)


def shiba(w, v=VCL, rho=0.5):
    s = -1j*np.sqrt(w*w - DELTA**2 + 0j)*np.sign(w)
    a = 1/(np.pi*rho*s)
    return -np.imag((a*w - v)/((a*w - v)**2 - (a*DELTA)**2))/np.pi


WM = 2.0/1.004**np.arange(4000)          # NRG Ljubljana's mesh (run.sh)
RW = -WM[np.abs(-WM - EPS_D) < 6*GAMMA]  # within 6 Gamma of eps_d
TW = np.geomspace(1e-4, 0.5, 1200)       # the smooth tail, both signs
PW = np.linspace(-0.065, -0.035, 601)    # the plot of the peak


def rms(A, ex):
    return np.linalg.norm(A - ex)/np.linalg.norm(ex)


def tv_excess(f):
    """Total variation of ln A on both sides over that of the continuum,
    minus 1: the comb and the spikes of under-broadening."""
    tv = lambda a: np.sum(np.abs(np.diff(np.log(a))))
    return (tv(f(TW)) + tv(f(-TW)))/(tv(lorentz(TW)) + tv(lorentz(-TW))) - 1


def resonant_level(n=50):
    pole_r = []
    for L, nz in ((2.5, 4), (2.0, 8), (2.0, 4), (2.0, 16)):
        for mesh in (("zp", "mean") if (L, nz) in ((2.5, 4), (2.0, 8)) else ("zp",)):
            key = "rl_%g_%d_%s" % (L, nz, mesh)
            ps = [poles(level_h, L, z, mesh, n) for z in za.twists(nz)]
            fw = [poles(level_h, L, 0.0, mesh, n, rule="forward")] + ps[1:]
            b = np.log(L)/nz # alpha = 1, as NRG Ljubljana runs the level
            line = "%s fd %.1e" % (key, fd_check(level_h, L, mesh, n))
            for rule in ("fixed", "plan", "plan8", "bare", "ljub"):
                e = rms(zavg(RW, ps, b, rule, L), lorentz(RW))
                OUT[key + "_rms_" + rule] = e
                line += "  %s %.3f" % (rule, e)
            e = rms(zavg(RW, fw, b, "plan", L), lorentz(RW))
            OUT[key + "_rms_fwd0"] = e
            print(line + "  plan with z=0 forward %.3f" % e)
            for rule in ("fixed", "plan"):
                OUT[key + "_peak_" + rule] = zavg(PW, ps, b, rule, L)
            for E, W, S, w0 in ps: # the pole that carries the peak
                k = np.argmax(W)
                r = sens(E, S, 0.0)[k]
                pole_r.append((L, nz, E[k], W[k], r, b*r, b*r < BIN))
            OUT[key + "_rmax"] = max(np.max(sens(E, S, 0.0)[W > 1e-8])
                                     for E, W, S, w0 in ps)
            print("    largest r %.3f  tv excess at alpha=1: fixed %.3f plan %.3f bare %.3f"
                  % (OUT[key + "_rmax"], *(tv_excess(lambda x: zavg(x, ps, b, ru, L))
                                           for ru in ("fixed", "plan", "bare"))))
            if mesh == "zp":
                for rule in ("fixed", "plan", "bare"):
                    OUT[key + "_scan_rms_" + rule] = [
                        rms(zavg(RW, ps, a*np.log(L)/nz, rule, L), lorentz(RW))
                        for a in ALPHAS]
                    OUT[key + "_scan_tv_" + rule] = [
                        tv_excess(lambda x: zavg(x, ps, a*np.log(L)/nz, rule, L))
                        for a in ALPHAS]
                    print("    scan %-5s rms %s" % (rule, " ".join(
                        "%.3f" % x for x in OUT[key + "_scan_rms_" + rule])))
                    print("    scan %-5s tv  %s" % (rule, " ".join(
                        "%.3f" % x for x in OUT[key + "_scan_tv_" + rule])))
    OUT["rl_peakpoles"] = np.array(pole_r)
    for p in pole_r:
        print("  peak pole L=%g nz=%d E=%.5f W=%.3f r=%.4f b r=%.4f below bin %d" % p)


def gap_edge(n=24, L=4.0):
    xi = np.geomspace(1e-5, 1e-2, 121)
    xi_edge = np.array([3e-5])
    es, ee = np.sqrt(xi**2 + DELTA**2), np.sqrt(xi_edge**2 + DELTA**2)
    OUT["ge_xi"] = xi
    # v = 0: the xi sensitivity of the BdG levels is that of the normal chain
    E, W, S, w0 = poles(bdg_h, L, 0.5, "mean", n, v=0.0)
    eps, t = wilsonchain.wilson_chain(n, Lambda=L, nint=n + 20, z=0.5)
    de, dt = wilson_chain_dz(n, L, (-1.0, 1.0), None, n + 20, 0.5, "mean")
    e, V, s = slopes(onebody(0, 0, eps, t)[1:, 1:], onebody(0, 0, de, dt)[1:, 1:])
    up = E > DELTA
    rb = sens(E, S, DELTA)[up][np.argsort(E[up])]
    rn = (np.abs(s)/np.abs(e))[np.argsort(np.abs(e))]
    xs = np.sort(np.sqrt(E[up]**2 - DELTA**2))
    print("gap edge: v=0 xi sensitivity against the normal chain %.1e (%.1e for "
          "xi > 1e-3 Delta), fd at v %.1e" % (np.max(np.abs(rb - rn)),
          np.max(np.abs(rb - rn)[xs > 1e-3*DELTA]), fd_check(bdg_h, L, "mean", n, v=VCL)))
    for mesh in ("mean", "zp"):
        norm = lambda_factor(L) if mesh == "mean" else 1.0
        for nz in (4, 8):
            ps = [poles(bdg_h, L, z, mesh, n, v=VCL) for z in za.twists(nz)]
            key, b = "ge_%s_%d" % (mesh, nz), 0.4
            line = "%s b=0.4" % key
            for rule in ("fixed", "plan", "plan8", "bare", "ljub"):
                ratio = zavg(es, ps, b, rule, L, DELTA)*norm/shiba(es)
                edge = zavg(ee, ps, b, rule, L, DELTA)[0]*norm/shiba(ee)[0]
                OUT[key + "_ratio_" + rule], OUT[key + "_edge_" + rule] = ratio, edge
                line += "  %s edge %.3f rms %.3f" % (rule, edge, np.sqrt(np.mean((ratio - 1)**2)))
            rs = [sens(E, S, DELTA)[(np.abs(E) > DELTA) & (E*E - DELTA**2 < DELTA**2) & (W > 1e-10)]
                  for E, W, S, w0 in ps]
            rs = np.concatenate(rs)
            OUT[key + "_r_below_delta"] = rs
            OUT[key + "_rmax"] = max(np.max(sens(E, S, DELTA)[(np.abs(E) > DELTA) & (W > 1e-8)])
                                     for E, W, S, w0 in ps)
            print(line + "  r for xi<Delta in [%.3f, %.3f], largest r %.3f"
                  % (rs.min(), rs.max(), OUT[key + "_rmax"]))
            if nz == 4:
                for rule in ("fixed", "plan"):
                    OUT[key + "_scan_edge_" + rule] = [
                        zavg(ee, ps, a*np.log(L)/nz, rule, L, DELTA)[0]*norm/shiba(ee)[0]
                        for a in ALPHAS]
                    OUT[key + "_scan_rms_" + rule] = [
                        np.sqrt(np.mean((zavg(es, ps, a*np.log(L)/nz, rule, L, DELTA)
                                         * norm/shiba(es) - 1)**2)) for a in ALPHAS]
                    print("    scan %-5s edge %s  rms %s" % (rule, " ".join(
                        "%.3f" % x for x in OUT[key + "_scan_edge_" + rule]), " ".join(
                        "%.3f" % x for x in OUT[key + "_scan_rms_" + rule])))


def kernel_check():
    """The per-pole kernel with one width is broaden_poles to rounding."""
    rng = np.random.default_rng(1)
    w = np.concatenate([rng.uniform(-1, 1, 40), [2e-3, -2e-3, 1.1e-3]])
    W = rng.uniform(0, 1, len(w))
    es = np.concatenate([np.geomspace(1.2e-3, 1, 300), -np.geomspace(1.2e-3, 1, 300)])
    worst = 0.0
    for gap in (0.0, 1e-3):
        A0 = za.broaden_poles(es, w, W, b=0.3, omega0=1e-2, gap=gap)[0]
        A1 = density(es, w, W, np.full(len(w), 0.3), 1e-2, gap)
        worst = max(worst, np.max(np.abs(A1 - A0))/np.max(np.abs(A0)))
    assert worst < 1e-12, worst
    print("kernel: per-pole widths against broaden_poles %.1e" % worst)


if __name__ == "__main__":
    t0 = time.time()
    print("alphas %s" % ALPHAS)
    kernel_check()
    stencil_checks()
    resonant_level()
    gap_edge()
    OUT.update(alphas=ALPHAS, rl_rw=RW, rl_exact=lorentz(RW), rl_pw=PW,
               rl_pw_exact=lorentz(PW), ge_exact=shiba(np.sqrt(OUT["ge_xi"]**2 + DELTA**2)))
    np.savez_compressed(os.path.join(HERE, "phase0.npz"), **OUT)
    print("done in %.0f s" % (time.time() - t0))
