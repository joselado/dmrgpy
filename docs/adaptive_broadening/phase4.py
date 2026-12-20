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
them all and broadens them with every rule, in the window of the pinned
lines (WINDOWS), against the continuum. "cont" writes the reference
of the continuum, the exact route at NZ_CONT twists, "diag" prints r
and the residual of the heaviest TASK poles near the pinned lines,
"gates" the share of the pinned weight each bound of the gate passes,
and "stops" the Krylov stop of the cluster route, fixed and adaptive. The
npz files are not kept in git; the logs phase4_task.log, phase4_head.log,
phase4_table.log and phase4_stop.log are the record. The poles of TASK
alone at nkry 20 to 100 (case "tasklow") come from the review of phase
4, at the twists of "task".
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


RULES = ("fixed", "gate", "gate5", "gate1", "floor", "pure")
# the window of the pinned lines, where TASK acts: the Zeeman step at B on
# TASK alone, the steps of the spins near Js on the head; the maximum over
# all energies sits elsewhere (in the tail of the head) and ranks nothing
WINDOWS = {"task": (0.03, 0.1), "head": (0.03, 0.4)}


def _hmax(case, z):
    """The largest hopping of the Wilson chain of the case at twist z,
    whose EDGE_HOPPINGS multiple is the edge of the library rule."""
    if case == "task":
        p = TASK
        fc = ysr.kondo_chain(p["n"], J=p["J"], B=p["B"], Lambda=L, z=z,
                             mesh=p["mesh"], itensor_version="python")
    else:
        p = HEAD
        fc = ysr.spin_chain_on_metal(p["ns"], p["n"], Js=p["Js"], JK=p["JK"],
                                     Lambda=L, z=z, mesh=p["mesh"],
                                     itensor_version="python")
    return float(np.max(np.abs(np.ravel(fc.wilson_chain[1]))))


def _rule_sens(rule, om, sens, res, wN, hmax):
    """The r every rule broadens the poles with: None for the fixed kernel,
    gate the rule of the library (the gate at GATE_WIDTHS widths, no pole
    narrowed at or above EDGE_HOPPINGS hmax), gate5 that gate without the
    edge, gate1 the gate at one width (the bound before 2026-12-20), floor
    and pure those of zaverage.task_sensitivity."""
    if rule == "fixed":
        return None
    w0 = ns._curve_omega0(om, 0.0, wN, None, True)
    if rule == "gate1":
        bk = ns.adaptive_widths(B_KERNEL, sens, om, w0)
        return np.where(np.abs(res) < bk*np.abs(om), sens, 1.0)
    if rule == "gate":
        return za.task_sensitivity(om, sens, res, B_KERNEL, w0,
                                   edge=za.EDGE_HOPPINGS*hmax)
    return za.task_sensitivity(om, sens, res, B_KERNEL, w0,
                               rule="gate" if rule == "gate5" else rule)


def _load(case):
    files = sorted(f for f in os.listdir(HERE)
                   if f.startswith("phase4_%s_" % case) and f.endswith(".npz")
                   and not f.endswith("_cont.npz"))
    return {float(f[len("phase4_%s_" % case):-4]): dict(np.load(
        os.path.join(HERE, f))) for f in files}


def table(case, cont=None):
    """Every rule against the continuum (phase4_<cont>_cont.npz, cont the
    case by default) in the window of the pinned lines: the largest
    difference there over the peak of the continuum. case "tasklow" holds
    the poles of TASK alone at nkry 20 to 100 (the review of phase 4)."""
    data = _load(case)
    if not data:
        return
    cont = cont or case
    C = continuum(cont)
    # the exact route of every twist, from the files of cont when the poles
    # of case do not carry it (the review saved it at one twist only)
    ex = {z: (d if "exact_omega" in d else _load(cont)[z])
          for z, d in data.items()}
    zs = sorted(data)
    nks = sorted(int(k[len("omega_"):]) for k in data[zs[0]]
                 if k.startswith("omega_") and k[len("omega_"):].isdigit())
    lo_w, hi_w = WINDOWS["task" if cont == "task" else "head"]
    print("\n%s: twists %s, window %g < |w| < %g" % (case, zs, lo_w, hi_w))
    for nkry in nks:
        for nz in (4, 8):
            sub = [z for z in zs if abs(z*nz - round(z*nz)) < 1e-9]
            if len(sub) != nz:
                continue
            curves = {rule: [] for rule in RULES}
            exact = []
            low = (30.0*max(float(data[z]["t_last"]) for z in sub)
                   if "t_last" in data[sub[0]] else 0.0)
            floor = ns.FLOOR*max(float(ex[z]["exact_omega_N"]) for z in sub)
            for z in sub:
                d, e = data[z], ex[z]
                exact.append(ns.curve(ES, e["exact_omega"], e["exact_weight"],
                                      T=0.0, omega_N=float(e["exact_omega_N"]),
                                      b=B_KERNEL, floor=floor,
                                      sens=e["exact_sens"]))
                om, wt = d["omega_%d" % nkry], d["weight_%d" % nkry]
                res = d["residual_%d" % nkry]
                if "slope_%d" % nkry in d: # TASK alone
                    sens = za.pole_sensitivity(om, d["slope_%d" % nkry])[0]
                    wN = float(d["t_last"])
                else:
                    sens = d["sens_%d" % nkry]
                    wN = float(d["omega_N_%d" % nkry])
                hmax = _hmax("task" if cont == "task" else "head", z)
                for rule in RULES:
                    curves[rule].append(ns.curve(
                        ES, om, wt, T=0.0, omega_N=wN, b=B_KERNEL,
                        floor=floor, sens=_rule_sens(rule, om, sens, res,
                                                     wN, hmax)))
            sel = np.abs(ES) > max(low, floor)
            win = sel & (np.abs(ES) > lo_w) & (np.abs(ES) < hi_w)
            pk = np.max(np.abs(C[sel]))
            off = lambda A: np.max(np.abs(A - C)[win])/pk
            print("nkry %d nz %d: %s; exact route adaptive %.4f" % (
                nkry, nz, ", ".join("%s %.4f" % (rule, off(np.mean(
                    curves[rule], axis=0))) for rule in RULES),
                off(np.mean(exact, axis=0))))
    if "seconds_%d" % nks[0] in data[zs[0]]:
        secs = np.array([[data[z]["seconds_%d" % n][:2] for n in nks]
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


def stops():
    """The Krylov stop of the cluster route, fixed against adaptive: on
    three cluster heads with no join (one spin of the tip, b = B_KERNEL),
    the blocks at the stop, the change at every check (adaptive and
    fixed) and the adaptive curve of the poles returned against that of 80
    blocks; then through cluster_poles, with its join, on the dimer of
    tests/test_nrg_adaptive_task.py at nkry 60, adaptive and fixed, and on
    three spins the certificate of the spin route (an observer), with the
    time of each call. The adaptive curve has the omega0 of the result
    (the last hopping with no join) and the edge (EDGE_HOPPINGS)."""
    sys.path.insert(0, os.path.join(HERE, "..", "..", "tests"))
    from dmrgpy import nrgclustermps as ncm, wilsonchain
    from test_impurity_cluster_nrg import CLUSTERS
    from test_nrgclustermps import hcluster
    grid = np.concatenate([-np.geomspace(2.0, 1e-3, 120),
                           np.geomspace(1e-3, 2.0, 120)])

    def acurve(p, w0, hmax):
        """The adaptive curve of the stop and of the result: omega0 the
        last hopping (no join), no pole above the edge narrowed."""
        om, wt = np.asarray(p["omega"]), np.asarray(p["weight"])
        r = za.pole_sensitivity(om, p["slope"])[0]
        g = za.task_sensitivity(om, r, np.asarray(p["residual"]), B_KERNEL,
                                w0, edge=za.EDGE_HOPPINGS*hmax)
        return ns.curve(grid, om, wt, T=0.0, b=B_KERNEL, sens=g, omega0=w0)
    kw = dict(Lambda=2.0, band=(-0.5, 0.5), z=0.3, mesh="zp")
    eps, t = wilsonchain.wilson_chain(14, **kw)
    de, dt = wilsonchain.wilson_chain_dz(14, **kw)
    for name, nh, maxm, nf in (("dimer", 5, 24, 5), ("dimer", 7, 32, 5),
                               ("trimer", 6, 32, 7)):
        np.random.seed(7)
        v = [1.0, 0.0] if name == "dimer" else [1.0, 0.0, 0.0]
        fc = ncm.cluster_head_chain(hcluster(CLUSTERS[name]), v, 0.17,
                                    eps[:nh], t[:nh - 1], mu=0.3, maxm=maxm,
                                    nsweeps=10, itensor_version="python")
        c, _ = ncm.sector_state(fc, nf)
        nw = len(c.wilson)
        d = nrgmps.chain_derivative(c, c.wilson, de[:nw], dt[:nw - 1])
        inp = ncm._head_task_inputs(c, [0], derivative=d)
        x = dict(inp["spins"][0][0], Ms=inp["Ms"], Ws=inp["Ws"],
                 Wd=inp["Wd"])
        w0, hmax = inp["t_last"], inp["hmax"]
        ref = acurve(nrgmps.task_poles_from_inputs(x, nkry=80), w0, hmax)
        for adaptive in (False, True):
            st = ncm._TaskStop(hmax, ncm.TASK_TOL, None, None, "fade",
                               0.0, B_KERNEL, adaptive=adaptive, omega0=w0)
            p = nrgmps.task_poles_from_inputs(x, nkry=60, stop=st,
                                              every=ncm.TASK_EVERY)
            st(p)
            print("%s nh %d maxm %d adaptive %s: blocks %d stopped %s; "
                  "checks (blocks, change, fixed change): %s; adaptive "
                  "curve against 80 blocks %.4f" % (
                      name, nh, maxm, adaptive, int(p.get("blocks", -1)),
                      p["stopped"], [(k["blocks"], round(k["change"], 5),
                                      round(k["change_fixed"], 5))
                                     for k in st.checks],
                      np.max(np.abs(acurve(p, w0, hmax) - ref))
                      /np.max(np.abs(ref))),
                  flush=True)
    import time
    args = (hcluster(CLUSTERS["dimer"]), [1.0, 0.0], 0.09, {"o0": 0})
    kw = dict(nh=5, k0=1, n=16, Lambda=2.0, D=0.5, mesh="zp", mu=0.3,
              maxm=24, keep=150, nkry=60, nsweeps=8,
              itensor_version="python", z=0.25, b=B_KERNEL, info=True)
    for adaptive in (False, True):
        np.random.seed(7)
        t0 = time.perf_counter()
        r, info = ncm.cluster_poles(*args, adaptive=adaptive, **kw)
        k = info["task_krylov"]["o0_up"]
        print("cluster_poles dimer adaptive %s: %.1f s, blocks %s stopped %s "
              "change %.2e converged %s (w_join %.3g)" % (
                  adaptive, time.perf_counter() - t0, k["blocks"],
                  k["stopped"], k["change"], k["converged"], r.w_join),
              flush=True)
    for nkry in (60, 120):
        for adaptive in (False, True):
            np.random.seed(2)
            fc = ysr.spin_chain_on_metal(3, 7, Js=0.1, JK=0.3, Lambda=4.0,
                                         mesh="zp", itensor_version="python")
            fc.maxm, fc.nsweeps = 64, 16
            t0 = time.perf_counter()
            extra = dict(adaptive=True, b=B_KERNEL) if adaptive else {}
            r = nrgmps.head_tail_poles(fc, m=3, keep=200, nkry=nkry, **extra)
            k = r.task["krylov"]
            print("three spins nkry %d adaptive %s: %.1f s, change %.2e "
                  "converged %s" % (nkry, adaptive, time.perf_counter() - t0,
                                    k["change"], k["converged"]), flush=True)


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "table":
        table("task")
        table("tasklow", cont="task")
        table("head")
    elif what == "cont":
        for case in sys.argv[2:]:
            run_cont(case)
    elif what == "gates":
        gates()
    elif what == "stops":
        stops()
    elif what == "diag":
        diag("task", 0.0, 0.03, 0.08)
        diag("head", 0.0, 0.05, 0.2)
    else:
        for z in sys.argv[2:]:
            (run_task if what == "task" else run_head)(float(z))
