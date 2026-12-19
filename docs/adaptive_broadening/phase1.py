"""Phase 1 of docs/adaptive_broadening_plan.md, the measurements: the
rounding floor of the carried slopes on a free chain, the cost of the
slopes against the forward pass, and R_MAX on the raw poles of an
interacting impurity. The numbers go to phase1_<part>.npz next to this
file, and a summary to stdout.

    PYTHONPATH=src python docs/adaptive_broadening/phase1.py floor|cost|rmax
"""
import os
import sys
import time

import numpy as np

from dmrgpy import nrgspectral as ns
from dmrgpy import wilsonchain as wc
from dmrgpy.ysrtk import zaverage as za

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from prototype import density  # noqa: E402

B_MIN = 0.015


def orbital(ed, U):
    """The start shell of one Anderson orbital."""
    a, Z, I = np.array([[0.0, 1.0], [0.0, 0.0]]), np.diag([1.0, -1.0]), np.eye(2)
    cu, cd = np.kron(a, I), np.kron(Z, a)
    nu, nd = cu.T @ cu, cd.T @ cd
    return ns.fermion_impurity_shell(*ns.dense_cluster_blocks(
        ed*(nu + nd) + U*nu @ nd, [cu], [cd]))


def chain_and_dz(n, L, z):
    eps, t = wc.wilson_chain(n, Lambda=L, z=z, mesh="zp")
    deps, dt = wc.wilson_chain_dz(n, Lambda=L, z=z, mesh="zp")
    return eps, t, deps, dt


def floor(L=4.0, n=96, keep=300, z=0.5):
    """The rounding floor of the carried slopes. At a fixed point every
    energy of shell m scales as omega_m, which goes as Lambda^-z, so
    (d_a - d_g)/(E_a - E_g) = -1 exactly for its low states; its
    deviation falls as the chain approaches the fixed point and grows
    again where rounding takes over. Measured on the levels below
    10 omega_m of a resonant level (U = 0, the free chain), of the
    Kondo siam of NRG Ljubljana's example, and of a free moment (a spin
    with a ferromagnetic Kondo coupling)."""
    out = {}
    eps, t, deps, dt = chain_and_dz(n, L, z)
    for name, ed, U, Gamma in (("free", -0.2, 0.0, 0.05),
                               ("siam", -0.079, 0.1, 0.0052),
                               ("moment", None, None, -0.3)):
        if ed is None: # a spin with a ferromagnetic Kondo coupling: a
            # free moment at low energy, which rounding could split
            start = ns.spin_cluster_shell(ns=1, JK=Gamma, eps0=eps[0],
                                          omega=np.sqrt(L)*t[0])
            hops, dz, seed, e1 = t, (deps[1:], dt), [deps[0]], eps[1:]
        else:
            start = orbital(ed, U)
            tD = ns.bath_hopping(Gamma, D=1.0, Lambda=L, mesh="zp")
            hops = np.concatenate([[tD], t])
            dz, seed, e1 = (deps, np.concatenate([[0.0], dt])), None, eps
        for flip in (True, False):
            shells = ns.iterate(start, e1, hops, keep=keep, flip=flip,
                                dz=dz, seed=seed)
            err, om = [], []
            for sh in shells[1:]:
                e = np.concatenate([sh.e[l] for l in sorted(sh.e)])
                d = np.concatenate([sh.d[l] for l in sorted(sh.e)])
                low = (e > 1e-6*sh.omega) & (e < 10*sh.omega)
                err.append(float(np.max(np.abs(d[low]/e[low] + 1.0)))
                           if np.any(low) else np.nan)
                om.append(sh.omega)
            key = "floor_%s_flip%d" % (name, flip)
            out[key], out["floor_omega"] = np.array(err), np.array(om)
            amb = max(sh.slope_ambiguity for sh in shells)
            print("%s flip=%s (slope_ambiguity %.1e): max |delta d/E + 1| "
                  "of the levels below 10 omega_m:" % (name, flip, amb))
            print("    " + "  ".join("m=%d %.0e: %.1e" % (m + 1, om[m], err[m])
                                     for m in range(1, len(err), 5)))
    return out


def cost(L=2.5, n=30, keeps=(500, 1000, 2000), ed=-0.079, U=0.1,
         Gamma=0.0052):
    """The forward pass with and without the slopes, lean storage, T = 0,
    one core."""
    start = orbital(ed, U)
    tD = ns.bath_hopping(Gamma, D=1.0, Lambda=L, mesh="zp")
    eps, t, deps, dt = chain_and_dz(n, L, 0.5)
    hops = np.concatenate([[tD], t])
    dz = (deps, np.concatenate([[0.0], dt]))
    out = {}
    for keep in keeps:
        times = {}
        for name, kw in (("plain", {}), ("slopes", dict(dz=dz))):
            best = np.inf
            for _ in range(1 if keep > 1000 else 2):
                t0 = time.perf_counter()
                ns.iterate(start, eps, hops, keep=keep, flip=True,
                           _lean=ns._Lean(0.0), **kw)
                best = min(best, time.perf_counter() - t0)
            times[name] = best
        out["cost_%d" % keep] = np.array([times["plain"], times["slopes"]])
        print("keep %d: forward pass %.2f s, with slopes %.2f s, +%.1f%%"
              % (keep, times["plain"], times["slopes"],
                 100*(times["slopes"]/times["plain"] - 1)))
    return out


def chunked(es, w, W, bk, omega0, size=20000):
    """prototype.density summed over chunks of poles (memory)."""
    return sum(density(es, w[i:i + size], W[i:i + size], bk[i:i + size],
                       omega0) for i in range(0, len(w), size))


def widths(b, r, w, omega0, rmax):
    rr = np.clip(r, 1/64., rmax)
    return np.maximum(b*rr, np.minimum(b, np.maximum(B_MIN, omega0/np.abs(w))))


def rmax(L=2.5, nz=4, n=30, keep=256, ed=-0.079, U=0.1, Gamma=0.0052):
    """The siam of NRG Ljubljana's example (a Kondo resonance): the share
    of |W| against r on the raw poles, and the curves at R_MAX = 2 and 8
    (alpha = 1, B_MIN, omega0 = omega_N, |w| above 30 omega_N)."""
    start = orbital(ed, U)
    b = np.log(L)/nz
    es = np.concatenate([-np.geomspace(1.0, 1e-6, 300),
                         np.geomspace(1e-6, 1.0, 300)])
    A = {2.0: 0.0, 8.0: 0.0, "fixed": 0.0}
    edges = np.array([0, 0.5, 1, 1.5, 2, 4, 8, 16, np.inf])
    hist = np.zeros(len(edges) - 1)
    total, wN = 0.0, 0.0
    for z in za.twists(nz):
        r = ns.impurity_poles(start, Gamma, n=n, Lambda=L, D=1.0, z=z,
                              keep=keep, bins_per_decade=None, su2=False,
                              adaptive=True)
        w, W, rr = r.omega, r.weight, r.sens
        aw = np.abs(W)
        hist += np.histogram(rr, bins=edges, weights=aw)[0]
        total += np.sum(aw)
        w0 = r.omega_n[-1]
        wN = max(wN, w0)
        nz_ = w != 0.0
        for cap in (2.0, 8.0):
            A[cap] = A[cap] + chunked(es, w[nz_], W[nz_],
                                      widths(b, rr[nz_], w[nz_], w0, cap), w0)
        A["fixed"] = A["fixed"] + chunked(es, w[nz_], W[nz_],
                                          np.full(np.sum(nz_), b), w0)
        print("z=%.2f: %d poles, slope_ambiguity %.1e, floor shell %s, "
              "largest r %.1f" % (z, len(w), r.slopes["slope_ambiguity"],
                                  r.slopes["floor_shell"], np.max(rr)),
              flush=True)
    share = hist/total
    ok = np.abs(es) > 30*wN
    d = np.abs(A[8.0] - A[2.0])[ok]/np.max(A[2.0][ok])
    print("share of |W| by r: " + " ".join(
        "[%g,%g) %.2e" % (edges[i], edges[i+1], share[i])
        for i in range(len(share))))
    print("curve cap 8 against cap 2: largest difference %.2e of the peak, "
          "rms %.2e" % (np.max(d), np.sqrt(np.mean(d**2))))
    peak = np.argmax(A[2.0]*ok)
    print("peak at %.2e: adaptive %.3f, fixed %.3f (per twist sum / nz)"
          % (es[peak], A[2.0][peak]/nz, A["fixed"][peak]/nz))
    out = dict(rmax_share=share, rmax_edges=edges, rmax_es=es,
               rmax_A2=A[2.0]/nz, rmax_A8=A[8.0]/nz, rmax_fixed=A["fixed"]/nz)
    # the first twists of nz = 16, where the chain moves fastest: the share
    # of |W| by r at keep and at 4 keep
    for z in (1/16., 1/8.):
        for kk in (keep, 4*keep):
            r = ns.impurity_poles(start, Gamma, n=n, Lambda=L, D=1.0, z=z,
                                  keep=kk, bins_per_decade=None, su2=False,
                                  adaptive=True)
            aw = np.abs(r.weight)
            sh = np.histogram(r.sens, bins=edges, weights=aw)[0]/np.sum(aw)
            out["rmax_share_z%.4f_keep%d" % (z, kk)] = sh
            print("z=%.4f keep %d: share of |W| above r = 2 %.2e, above 8 "
                  "%.2e" % (z, kk, np.sum(sh[4:]), np.sum(sh[6:])),
                  flush=True)
    return out


if __name__ == "__main__":
    part = sys.argv[1]
    t0 = time.time()
    out = dict(floor=floor, cost=cost, rmax=rmax)[part]()
    np.savez_compressed(os.path.join(HERE, "phase1_%s.npz" % part), **out)
    print("done in %.0f s" % (time.time() - t0))
