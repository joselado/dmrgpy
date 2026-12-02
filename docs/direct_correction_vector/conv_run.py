"""ED against the Galerkin sweep (gk), the variational sweep of W (cv), the
library's variational route (lib) and TASK, on one ground state (the ED one
as an MPS) for ED, gk and cv.
python3 run.py nw --cases e:0.3,e:0 --gk 16,32,64 --cv 32,64 [--cvcap 200]
        [--sweeps 4] [--cvsweeps 6] [--tol 1e-8] [--task] [--lib 32,64]
        [--gschi 256] [--gscut 1e-13] [--basis complex]
"""
import sys, json, time, warnings
import numpy as np
import tk, setup
from tk import P
warnings.simplefilter("ignore")


def opt(name, default, f=str):
    return f(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


def ilist(s):
    return [int(c) for c in s.split(",")] if s else []


nw = int(sys.argv[1])
cases = opt("--cases", "e:0.3,e:0").split(",")
GK, CVL, LIB = ilist(opt("--gk", "")), ilist(opt("--cv", "")), ilist(opt("--lib", ""))
NSW, CSW = opt("--sweeps", 4, int), opt("--cvsweeps", 6, int)
TOL, CAP = opt("--tol", 1e-8, float), opt("--cvcap", 200, int)
GKCAP = opt("--gkcap", 3000, int)
basis = opt("--basis", "complex")
gschi = opt("--gschi", None, lambda a: int(a))
ETA = tk.ETA
P("args", sys.argv[1:])
S = setup.setup(nw, gs_cutoff=opt("--gscut", 1e-13, float), gs_chi=gschi,
                lib_gs=("--task" in sys.argv or bool(LIB)),
                gs_tol=opt("--gstol", 1e-12, float))
byname = {}
for case in cases:
    byname.setdefault(case.split(":")[0], []).append(float(case.split(":")[1]))
for name, args in byname.items():
    C = S.chan[name]
    t0 = time.time()
    res, tri = setup.exact_x(S, name, args, label="%s%s" % (name, args))
    om, wt = setup.poles(tri, float(np.dot(C.v0, C.v0)), S.E0)
    P("ED %s: %d Lanczos steps, %.0fs, spectrum of the target sector from "
      "%.4f to %.4f above E0" % (name, len(tri[0]), time.time() - t0,
                                 om.min(), om.max()))
    for arg, (A_ed, xs, y) in zip(args, res):
        case = "%s:%g" % (name, arg)
        c = S.E0 + arg
        near = om[np.argmin(abs(om - arg))]
        sx = tk.midcut_schmidt(xs, C.sec)
        sy = np.sqrt(tk.midcut_schmidt(np.real(y), C.sec)**2)  # placeholder
        yr = tk.midcut_schmidt(np.real(y), C.sec)
        px = sx**2/np.sum(sx**2)
        tail = lambda chi: float(np.sum(px[chi:]))
        P("=== %s ns=%d ED weight %.10g ; nearest pole at %+.5f from the "
          "point ; exact x at the middle cut: entropy %.3f (gs %.3f), "
          "discarded weight of the best rank 8,16,32,64,128: %s"
          % (case, S.ns, A_ed, near - arg,
             -np.sum(px[px > 0]*np.log(px[px > 0])),
             -np.sum((S.gs_schmidt**2)[S.gs_schmidt > 0]/np.sum(S.gs_schmidt**2)
                     * np.log((S.gs_schmidt**2)[S.gs_schmidt > 0]/np.sum(S.gs_schmidt**2))),
             ["%.1e" % tail(k) for k in (8, 16, 32, 64, 128)]))
        P("ROW " + json.dumps(dict(kind="ed", case=case, ns=S.ns, ed=A_ed,
                                   near=float(near - arg),
                                   tails=[tail(k) for k in (8, 16, 32, 64, 128)])))
        yn = np.linalg.norm(y)
        b = tk.scale(C.Bgs, -ETA)
        for chi in GK:
            g = tk.GK(S.Ws, C.Bgs, c, basis=basis)
            y0, _ = tk.compress(C.Bgs, chi, 0.0)
            g.start(y0)
            A1, A2, ts, mvs, dsc, cap = [], [], [], [], [], []
            for k in range(NSW):
                t = time.time()
                o = g.sweep2(chi, 1e-12, "lanczos", TOL, GKCAP)
                ts.append(time.time() - t)
                A1.append(g.weight()), A2.append(g.weight2())
                mvs.append(o["matvecs"]), dsc.append(o["maxdisc"])
                cap.append(o["capped"])
            yt, _ = tk.compress(g.x, max(1, int(round(0.75*chi))), 0.0)
            p75 = float(-tk.overlap(C.Bgs, yt).imag/np.pi)
            yv = tk.mps_to_sector(g.x, C.sec)
            row = dict(kind="gk", case=case, ns=S.ns, chi=chi, ed=A_ed, A1=A1,
                       A2=A2, t=ts, matvecs=mvs, maxdisc=dsc, capped=cap,
                       p75=p75, relerr2=float(np.linalg.norm(yv - y)**2/yn**2),
                       sumdisc=o["sumdisc"], bond=tk.maxbond(g.x))
            P("ROW " + json.dumps(row))
            P("  gk chi=%3d: A/ED by sweep %s | err %+.2e | max disc %.1e, "
              "|probe75-A|/A %.1e, |dsweep|/A %.1e | %.0fs and %d matvecs "
              "per sweep, capped %s"
              % (chi, " ".join("%.5f" % (a/A_ed) for a in A1), A1[-1]/A_ed - 1,
                 dsc[-1], abs(p75 - A1[-1])/abs(A1[-1]),
                 abs(A1[-1] - A1[-2])/abs(A1[-1]) if len(A1) > 1 else 0,
                 np.mean(ts), np.mean(mvs), cap))
        for chi in CVL:
            b0, _ = tk.compress(b, chi, 0.0)
            cv = tk.CV(S.Ws, b, c)
            cv.start(b0)
            Wt, ts, mvs, loss, dsc, cap = [], [], [], [], [], []
            for k in range(CSW):
                t = time.time()
                o = cv.sweep2(chi, 1e-10, "cg", 1e-10, CAP)
                ts.append(time.time() - t)
                Wt.append(cv.weight(o["W"])), mvs.append(o["matvecs"])
                loss.append(o["lossW"]/(2*np.pi*ETA)), dsc.append(o["maxdisc"])
                cap.append(o["capped"])
            row = dict(kind="cv", case=case, ns=S.ns, chi=chi, ed=A_ed, A=Wt,
                       t=ts, matvecs=mvs, loss=loss, maxdisc=dsc, capped=cap,
                       cap=CAP, solves=o["solves"])
            P("ROW " + json.dumps(row))
            P("  cv chi=%3d (CG cap %d): A/ED by sweep %s | err %+.2e | "
              "W lost by the truncations of a half sweep /A %.1e, max disc "
              "%.1e | %.0fs and %d matvecs per sweep, capped %s of %d"
              % (chi, CAP, " ".join("%.5f" % (a/A_ed) for a in Wt),
                 Wt[-1]/A_ed - 1, loss[-1]/abs(Wt[-1]), dsc[-1], np.mean(ts),
                 np.mean(mvs), cap, o["solves"]))
        for chi in LIB:
            fc = S.fc
            fc.cvm_solver, fc.cvm_maxm, fc.cvm_nsweeps = "variational", chi, CSW
            t = time.time()
            try:
                r = fc.get_dynamical_correlator(submode="CVM", name=(C.A, C.B),
                                                es=np.array([arg]), delta=ETA)
                v = float(np.real(r[1][0]))
                P("  library variational route, cvm_maxm=%d, %d sweeps: %.8g "
                  "(A/ED %.5f) %.0fs" % (chi, CSW, v, v/A_ed, time.time() - t))
                P("ROW " + json.dumps(dict(kind="lib", case=case, ns=S.ns,
                                           chi=chi, ed=A_ed, A=v)))
            except Exception as e:
                P("  library raised: %s" % str(e)[:200])
    if "--task" in sys.argv:
        fc = S.fc
        t = time.time()
        r = fc.get_dynamical_correlator(submode="TASK", name=(C.A, C.B),
                                        es=np.array(args), delta=ETA,
                                        return_poles=True, variance=True)
        p = r[2]
        to, tw = np.asarray(p["omega"]), np.real(np.asarray(p["weight"]))
        keep = wt > 1e-7
        eo, ew = om[keep], wt[keep]
        for arg, v, (A_ed, _, _) in zip(args, np.real(r[1]), res):
            P("  TASK %s:%g = %.8g (A/ED %.5f), missing weight %.1e, %.0fs"
              % (name, arg, v, v/A_ed, abs(p["missing_weight"]),
                 time.time() - t))
            P("ROW " + json.dumps(dict(kind="task", case="%s:%g" % (name, arg),
                                       ns=S.ns, ed=A_ed, A=float(v),
                                       missing=float(abs(p["missing_weight"])))))
            f = lambda o_, w_: w_*ETA/np.pi/((arg - o_)**2 + ETA**2)
            for lab, o_, w_, var in (("ED  ", eo, ew, None),
                                     ("TASK", to, tw, p.get("variance"))):
                sel = np.argsort(-f(o_, w_))[:3]
                P("     %s poles: %s" % (lab, " ; ".join(
                    "%.5f w=%.4e gives %.5f%s"
                    % (o_[k], w_[k], f(o_[k], w_[k]),
                       (" var %.1e" % np.real(var[k])) if var is not None else "")
                    for k in sorted(sel, key=lambda k: o_[k]))))
