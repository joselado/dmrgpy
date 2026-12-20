"""Phase 4 of docs/adaptive_broadening_plan.md, the measurements: the three
width rules of TASK poles (the gate on the residual, a floor from the
residual, the pure rule) against the exact NRG route of the same chain and
twists, with nkry and nz raised, and the cost of the slopes of the Ritz
states against the Krylov stage.

    PYTHONPATH=src python docs/adaptive_broadening/phase4.py task z0 z1 ...
    PYTHONPATH=src python docs/adaptive_broadening/phase4.py head z0 z1 ...
    PYTHONPATH=src python docs/adaptive_broadening/phase4.py table

"task": a Kondo spin in a field on a Wilson chain of 16 sites, TASK alone
(ysrtk.zaverage.stm_poles), the Zeeman step at B pinned. "head": three
spins on a metal, the DMRG head and the NRG tail (nrgmps.head_tail_poles),
the steps at Js in the head, pinned. Each twist writes its poles and those
of the exact route (head="exact") to phase4_<case>_<z>.npz; "table" reads
them all and broadens them with every rule. "cont" writes the reference
of the continuum, the exact route at NZ_CONT twists, "diag" prints r
and the residual of the heaviest TASK poles near the pinned lines, and
"gates" the share of the pinned weight each bound of the gate passes. The
npz files are not kept in git; the logs phase4_task.log, phase4_head.log
and phase4_table.log are the record.
"""
import os
import sys
import time
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
from dmrgpy import ysr, nrgmps, nrgspectral as ns  # noqa: E402
from dmrgpy.ysrtk import zaverage as za  # noqa: E402

warnings.simplefilter("ignore")
L, B_KERNEL = 4.0, 0.4
TASK = dict(n=16, J=0.3, B=0.05, mesh="zp", maxm=64, nkry=(100, 300))
HEAD = dict(ns=3, n=10, Js=0.1, JK=0.3, mesh="zp", maxm=96, m=4, keep=800,
            nkry=(60, 120))
ES = np.concatenate([-np.geomspace(1.0, 1e-5, 200),
                     np.geomspace(1e-5, 1.0, 200)])


def exact_poles(fc, keep):
    """The exact route of the chain fc at its own twist, adaptive."""
    _, _, res = nrgmps.get_stm_spectrum(fc, ES, head="exact", nz=1, b=B_KERNEL,
                                        adaptive=True, keep=keep,
                                        return_poles=True)
    r = res[0]
    return dict(omega=r.omega, weight=r.weight, sens=r.sens,
                omega_N=r.omega_n[-1])


def run_task(z):
    p = TASK
    out = {}
    fc = ysr.kondo_chain(p["n"], J=p["J"], B=p["B"], Lambda=L, z=z,
                         mesh=p["mesh"], itensor_version=3)
    fc.maxm, fc.nsweeps = p["maxm"], 20
    for nkry in p["nkry"]:
        q = za.stm_poles(fc, nkry=nkry, slopes=True, parity=False)
        for k in ("omega", "weight", "slope", "residual"):
            out["%s_%d" % (k, nkry)] = np.asarray(q[k])
        out["seconds_%d" % nkry] = np.array([q["krylov_seconds"],
                                             q["slope_seconds"]])
        print("task z=%g nkry=%d: Krylov %.1f s, slopes %.1f s" % (
            z, nkry, q["krylov_seconds"], q["slope_seconds"]), flush=True)
    out["t_last"] = np.array(fc.t_last)
    ex = exact_poles(fc, 400)
    out.update({"exact_" + k: np.asarray(v) for k, v in ex.items()})
    np.savez(os.path.join(HERE, "phase4_task_%g.npz" % z), **out)


def run_head(z):
    p = HEAD
    out = {}
    fc = ysr.spin_chain_on_metal(p["ns"], p["n"], Js=p["Js"], JK=p["JK"],
                                 Lambda=L, z=z, mesh=p["mesh"],
                                 itensor_version=3)
    fc.maxm, fc.nsweeps = p["maxm"], 20
    c, e0 = nrgmps.head_state(fc)
    for nkry in p["nkry"]:
        t0 = time.perf_counter()
        r = nrgmps.head_tail_poles(c, m=p["m"], keep=p["keep"], nkry=nkry,
                                   solved=True, adaptive=True, b=B_KERNEL)
        for k in ("omega", "weight", "sens", "residual"):
            out["%s_%d" % (k, nkry)] = np.asarray(getattr(r, k))
        out["seconds_%d" % nkry] = np.array([r.task["krylov_seconds"],
                                             r.task["slope_seconds"],
                                             time.perf_counter() - t0])
        out["omega_N_%d" % nkry] = np.array(r.omega_N)
        out["w_join_%d" % nkry] = np.array(r.w_join)
        out["window_sens_%d" % nkry] = np.array(
            [r.window_sens["tail"], r.window_sens["task"]], dtype=float)
        print("head z=%g nkry=%d: Krylov %.1f s, slopes %.1f s (%d vectors), "
              "call %.1f s, window r tail %.3f task %.3f" % (
                  z, nkry, r.task["krylov_seconds"], r.task["slope_seconds"],
                  r.task["slope_vectors"], time.perf_counter() - t0,
                  r.window_sens["tail"], r.window_sens["task"]), flush=True)
    ex = exact_poles(fc, p["keep"])
    out.update({"exact_" + k: np.asarray(v) for k, v in ex.items()})
    np.savez(os.path.join(HERE, "phase4_head_%g.npz" % z), **out)


NZ_CONT = 32 # the twists of the reference of the continuum


def run_cont(case):
    """The exact route of the chain of case at NZ_CONT twists, the poles
    of the reference of the continuum: the fixed kernel with b nz the
    same as at nz = 4 (b = 0.05), phase4_<case>_cont.npz."""
    out = {}
    for k in range(NZ_CONT):
        z = k/float(NZ_CONT)
        if case == "task":
            p = TASK
            fc = ysr.kondo_chain(p["n"], J=p["J"], B=p["B"], Lambda=L, z=z,
                                 mesh=p["mesh"], itensor_version=3)
            keep = 400
        else:
            p = HEAD
            fc = ysr.spin_chain_on_metal(p["ns"], p["n"], Js=p["Js"],
                                         JK=p["JK"], Lambda=L, z=z,
                                         mesh=p["mesh"], itensor_version=3)
            keep = p["keep"]
        ex = exact_poles(fc, keep)
        for key, v in ex.items():
            out["%s_%d" % (key, k)] = np.asarray(v)
        print("cont %s z=%g" % (case, z), flush=True)
    np.savez(os.path.join(HERE, "phase4_%s_cont.npz" % case), **out)


def continuum(case):
    f = os.path.join(HERE, "phase4_%s_cont.npz" % case)
    if not os.path.exists(f):
        return None
    d = dict(np.load(f))
    wN = max(float(d["omega_N_%d" % k]) for k in range(NZ_CONT))
    floor = ns.FLOOR*wN
    b = B_KERNEL*4.0/NZ_CONT
    return np.mean([ns.curve(ES, d["omega_%d" % k], d["weight_%d" % k],
                             T=0.0, omega_N=float(d["omega_N_%d" % k]),
                             b=b, floor=floor)
                    for k in range(NZ_CONT)], axis=0)


RULES = ("fixed", "gate", "floor", "pure")


def _curve(om, wt, sens, wN, floor, rule, residual):
    if rule == "fixed":
        sn = None
    elif residual is None:
        sn = sens
    else:
        w0 = ns._curve_omega0(om, 0.0, wN, None, True)
        sn = za.task_sensitivity(om, sens, residual, B_KERNEL, w0, rule=rule)
    return ns.curve(ES, om, wt, T=0.0, omega_N=wN, b=B_KERNEL, floor=floor,
                    sens=sn)


def table(case):
    files = sorted(f for f in os.listdir(HERE)
                   if f.startswith("phase4_%s_" % case) and f.endswith(".npz")
                   and not f.endswith("_cont.npz"))
    if not files:
        return
    data = {float(f[len("phase4_%s_" % case):-4]): dict(np.load(
        os.path.join(HERE, f))) for f in files}
    zs = sorted(data)
    p = TASK if case == "task" else HEAD
    C = continuum(case)
    print("\n%s: twists %s" % (case, zs))
    for nkry in p["nkry"]:
        for nz in (2, 4, 8):
            sub = [z for z in zs if abs(z*nz - round(z*nz)) < 1e-9]
            if len(sub) != nz:
                continue
            curves = {rule: [] for rule in RULES}
            ref = {"fixed": [], "adaptive": []}
            if case == "task":
                low = 30.0*max(float(data[z]["t_last"]) for z in sub)
            else:
                low = 0.0
            wNs = [float(data[z]["exact_omega_N"]) for z in sub]
            floor = ns.FLOOR*max(wNs)
            for z in sub:
                d = data[z]
                ex = (d["exact_omega"], d["exact_weight"])
                ref["fixed"].append(_curve(*ex, None, float(d["exact_omega_N"]),
                                           floor, "fixed", None))
                ref["adaptive"].append(_curve(*ex, d["exact_sens"],
                                              float(d["exact_omega_N"]),
                                              floor, "pure", None))
                om, wt = d["omega_%d" % nkry], d["weight_%d" % nkry]
                res = d["residual_%d" % nkry]
                if case == "task":
                    sens = za.pole_sensitivity(om, d["slope_%d" % nkry])[0]
                    wN = float(d["t_last"])
                else:
                    sens = d["sens_%d" % nkry]
                    wN = float(d["omega_N_%d" % nkry])
                for rule in RULES:
                    curves[rule].append(_curve(om, wt, sens, wN, floor, rule,
                                               res))
            sel = np.abs(ES) > max(low, floor)
            line = "nkry %d nz %d:" % (nkry, nz)
            cont = []
            for rule in RULES:
                A = np.mean(curves[rule], axis=0)
                R = np.mean(ref["fixed" if rule == "fixed" else "adaptive"],
                            axis=0)
                peak = np.max(np.abs(R[sel]))
                err = np.abs(A - R)[sel]/peak
                line += "  %s max %.3f at %.2g rms %.3f" % (
                    rule, np.max(err), ES[sel][np.argmax(err)],
                    np.sqrt(np.mean(err**2)))
                if C is not None:
                    cpk = np.max(np.abs(C[sel]))
                    cerr = np.abs(A - C)[sel]/cpk
                    cont.append("%s %.3f rms %.3f" % (
                        rule, np.max(cerr), np.sqrt(np.mean(cerr**2))))
            Rf = np.mean(ref["fixed"], axis=0)
            Ra = np.mean(ref["adaptive"], axis=0)
            line += "  (exact adaptive vs fixed %.3f)" % (
                np.max(np.abs(Ra - Rf)[sel])/np.max(np.abs(Rf[sel])))
            print(line)
            if cont:
                Ra_c = np.abs(Ra - C)[sel]/np.max(np.abs(C[sel]))
                print("    against the continuum (exact, fixed, nz %d, b nz "
                      "of nz = 4): %s; exact adaptive %.3f" % (
                          NZ_CONT, ", ".join(cont), np.max(Ra_c)))
            # how much of the TASK weight the gate narrows
            nar, pin, tot = 0.0, 0.0, 0.0
            for z in sub:
                d = data[z]
                om, wt = d["omega_%d" % nkry], np.abs(d["weight_%d" % nkry])
                res = d["residual_%d" % nkry]
                if case == "task":
                    sens = za.pole_sensitivity(om, d["slope_%d" % nkry])[0]
                    wN = float(d["t_last"])
                    on = np.ones(len(om), bool)
                else:
                    sens, wN = d["sens_%d" % nkry], float(d["omega_N_%d"
                                                             % nkry])
                    on = res > 0.0 # the TASK poles
                w0 = ns._curve_omega0(om, 0.0, wN, None, True)
                g = za.task_sensitivity(om, sens, res, B_KERNEL, w0)
                pinned = on & (np.clip(sens, ns.R_MIN, ns.R_MAX) < 0.9)
                tot += np.sum(wt[on])
                pin += np.sum(wt[pinned])
                nar += np.sum(wt[pinned & (g < 0.9)])
            print("    TASK weight with r < 0.9: %.3f, of it through the "
                  "gate: %.3f" % (pin/tot, nar/max(pin, 1e-300)))
    secs = np.array([[data[z]["seconds_%d" % n][:2] for n in p["nkry"]]
                     for z in zs])
    print("seconds (Krylov, slopes) per nkry, summed over twists:",
          secs.sum(axis=0).tolist())


def diag(case, z=0.0, lo=0.03, hi=0.2, top=12):
    """The heaviest TASK poles with lo < |w| < hi at the twist z: r, the
    Ritz residual and the residual over the adaptive width b_k |w|, the
    quantity the gate compares with 1."""
    d = dict(np.load(os.path.join(HERE, "phase4_%s_%g.npz" % (case, z))))
    p = TASK if case == "task" else HEAD
    for nkry in p["nkry"]:
        om, wt = d["omega_%d" % nkry], d["weight_%d" % nkry]
        res = d["residual_%d" % nkry]
        if case == "task":
            sens = za.pole_sensitivity(om, d["slope_%d" % nkry])[0]
            on = np.ones(len(om), bool)
        else:
            sens, on = d["sens_%d" % nkry], res > 0.0
        bk = ns.adaptive_widths(B_KERNEL, sens, om, 0.0)
        sel = np.where(on & (np.abs(om) > lo) & (np.abs(om) < hi))[0]
        sel = sel[np.argsort(-np.abs(wt[sel]))][:top]
        print("%s z=%g nkry=%d: w, W, r, residual/|w|, residual/(b_k |w|)"
              % (case, z, nkry))
        for k in sorted(sel, key=lambda k: om[k]):
            print("  %+.4f %.2e %.3f %.2e %.2f" % (
                om[k], wt[k], sens[k], res[k]/abs(om[k]),
                res[k]/(bk[k]*abs(om[k]))))


def gates():
    """Over all twists: the share of the pinned TASK weight (r < 0.9) whose
    residual is below 1, 2, 3 and 5 adaptive widths, the largest ratio of
    a pole above 1e-3 of the largest weight, and the |W|-weighted
    geometric mean of r of the TASK poles and of the exact poles near the
    pinned lines."""
    for case, nk, win in (("task", TASK["nkry"], (0.045, 0.06)),
                          ("head", HEAD["nkry"], (0.09, 0.12))):
        files = sorted(f for f in os.listdir(HERE)
                       if f.startswith("phase4_%s_" % case)
                       and f.endswith(".npz") and not f.endswith("_cont.npz"))
        for nkry in nk:
            q, w, rt, rw, re, ew = [], [], [], [], [], []
            for f in files:
                d = dict(np.load(os.path.join(HERE, f)))
                om = d["omega_%d" % nkry]
                wt = np.abs(d["weight_%d" % nkry])
                res = d["residual_%d" % nkry]
                if case == "task":
                    sens = za.pole_sensitivity(om, d["slope_%d" % nkry])[0]
                    on = np.ones(len(om), bool)
                else:
                    sens, on = d["sens_%d" % nkry], res > 0.0
                rc = np.clip(sens, ns.R_MIN, ns.R_MAX)
                bk = ns.adaptive_widths(B_KERNEL, sens, om, 0.0)
                pin = on & (rc < 0.9)
                q.append(res[pin]/(bk[pin]*np.abs(om[pin])))
                w.append(wt[pin])
                sel = on & (np.abs(om) > win[0]) & (np.abs(om) < win[1])
                rt.append(np.log(rc[sel]))
                rw.append(wt[sel])
                eo, es = d["exact_omega"], d["exact_sens"]
                s2 = (np.abs(eo) > win[0]) & (np.abs(eo) < win[1])
                re.append(np.log(np.clip(es[s2], ns.R_MIN, ns.R_MAX)))
                ew.append(np.abs(d["exact_weight"])[s2])
            q, w = np.concatenate(q), np.concatenate(w)
            big = w > 1e-3*w.max()
            frac = [np.sum(w[q < c])/np.sum(w) for c in (1, 2, 3, 5)]
            rt, rw = np.concatenate(rt), np.concatenate(rw)
            re, ew = np.concatenate(re), np.concatenate(ew)
            print("%s nkry %d: pinned weight with residual/width below 1, 2, "
                  "3, 5: %.3f %.3f %.3f %.3f; largest ratio of a pole above "
                  "1e-3 of the largest weight %.2f" % (
                      (case, nkry) + tuple(frac) + (q[big].max(),)))
            print("   window %s: weighted geometric mean r, TASK %.3f, exact "
                  "%.3f" % (win, np.exp(np.sum(rw*rt)/np.sum(rw)),
                            np.exp(np.sum(ew*re)/np.sum(ew))))


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "table":
        table("task")
        table("head")
    elif what == "cont":
        for case in sys.argv[2:]:
            run_cont(case)
    elif what == "gates":
        gates()
    elif what == "diag":
        diag("task", 0.0, 0.03, 0.08)
        diag("head", 0.0, 0.05, 0.2)
    else:
        for z in sys.argv[2:]:
            (run_task if what == "task" else run_head)(float(z))
