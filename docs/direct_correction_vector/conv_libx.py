"""The library's submode="CVM_explicit" (applyinverse on z - H) against ED
and against the prototype GK, electron channel, eta = 0.02.
python3 libx.py nw backend chis [--variants lib,rhs64,fixed3,fixed3long]
        [--omegas 0.3,0] [--gk] [--call]
The route is replayed line by line with the chain's own calls (B*wf,
applyinverse, dot) on one ground state solved at maxm=64 with 40 sweeps,
with chain.maxm lowered to chi for the solve; --call also makes the real
get_dynamical_correlator call."""
import sys, time, json, warnings
import numpy as np
import tk, setup
from tk import P
from dmrgpy import ysr
warnings.simplefilter("ignore")


def opt(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


nw = int(sys.argv[1])
backend = sys.argv[2]
backend = int(backend) if backend.isdigit() else backend
chis = [int(c) for c in sys.argv[3].split(",")]
variants = opt("--variants", "lib").split(",")
omegas = [float(w) for w in opt("--omegas", "0.3,0").split(",")]
ETA = tk.ETA
P("args", sys.argv[1:])
S = setup.setup(nw, lib_gs=False, gs_chi=256 if nw >= 6 else None)
C = S.chan["e"]
res, tri = setup.exact_x(S, "e", omegas)
ED = {w: r[0] for w, r in zip(omegas, res)}
P("ED weights", ED)

fc = tk.model(nw, backend, maxm=64, nsweeps=40)
t = time.time()
e0 = float(np.real(fc.gs_energy()))
wf = fc.get_gs()
P("library ground state on %s: E0 %.10f (ED %.10f, diff %.1e), %.0fs"
  % (backend, e0, S.E0, e0 - S.E0, time.time() - t))
X = ysr.tunneling_operators(fc, imp=fc.impurities[0])[0]
A, B = X.get_dagger(), X
H = fc.hamiltonian
PY = backend == "python"


def bond(m):
    if not PY:
        return -1
    return tk.maxbond(fc._session.mps_site_arrays(m.cpp_handle))


STAT = {}


def reset():
    STAT.clear()
    STAT.update(solves=0, matvecs=0, capped=0, maxres=0.0, hist=[])


reset()
if PY:
    from dmrgpy.pyitensor import implicit
    orig_ls, orig_gm = implicit.linear_solve, implicit.gmres

    def gm(matvec, rhs, x0, tol=1e-10, krylov=10, maxiter=100):
        cnt = [0]

        def mv(v):
            cnt[0] += 1
            return matvec(v)
        x, r = orig_gm(mv, rhs, x0, tol=tol, krylov=krylov, maxiter=maxiter)
        STAT["solves"] += 1
        STAT["matvecs"] += cnt[0]
        STAT["capped"] += int(r > tol)
        STAT["maxres"] = max(STAT["maxres"], float(r))
        return x, r
    implicit.gmres = gm

    def ls_lib(psi, Aop, cutoff, maxdim, tol, nsweeps=10, **kw):
        x, h = orig_ls(psi, Aop, cutoff, maxdim, tol, nsweeps=nsweeps, **kw)
        STAT["hist"].append([float(v) for v in h])
        return x, h

    def ls_fixed(n, krylov, maxiter):
        def f(psi, Aop, cutoff, maxdim, tol, nsweeps=10, **kw):
            x = implicit._fresh_copy(psi)
            x.position(1)
            for _ in range(n):
                implicit._galerkin_sweep(x, psi, Aop, 0.0, 1.0, 1.0, 0.0,
                                         cutoff, maxdim, 1e-10, krylov,
                                         maxiter)
            STAT["hist"].append([0.0]*(n + 1))
            return x, [0.0]*(n + 1)
        return f
    SOLVERS = dict(lib=ls_lib, rhs64=ls_lib, fixed3=ls_fixed(3, 30, 300),
                   fixed3long=ls_fixed(3, 60, 3000))

fc.maxm = 64
wfb64, wfa64 = B*wf, A.get_dagger()*wf
nb = np.sqrt(abs(wfb64.dot(wfb64)))


def replay(chi, omega, variant):
    """The lines of nonhermitian/dynamics.py's CVM_explicit, with the
    chain's maxm at chi."""
    reset()
    if PY:
        implicit.linear_solve = SOLVERS[variant]
    fc.maxm = chi
    if variant == "lib" or variant.startswith("fixed"):
        wfb, wfa = B*wf, A.get_dagger()*wf      # under maxm = chi
    else:
        wfb, wfa = wfb64, wfa64
    t = time.time()
    G, xb = [], []
    err = ""
    for sgn in (1, -1):
        try:
            x = fc.applyinverse(-H + (e0 + omega + sgn*1j*ETA), wfb)
            G.append(complex(wfa.dot(x)))
            xb.append(bond(x))
        except Exception as e:
            err = "%s: %s" % (type(e).__name__, str(e)[:150])
            break
    dt = time.time() - t
    fc.maxm = 64
    if err:
        P("  %-10s chi=%3d omega=%g: raised %s (%.0fs)" % (variant, chi, omega, err, dt))
        return
    val = float(np.real(0.5j*(G[0] - G[1])/np.pi))
    one = float(-G[0].imag/np.pi)
    lost = 1 - abs(wfb.dot(wfb))/nb**2
    sw = [len(h) - 1 for h in STAT["hist"]]
    row = dict(kind="libx", ns=S.ns, backend=str(backend), variant=variant,
               chi=chi, omega=omega, ed=ED[omega], A=val, A_one=one, t=dt,
               sweeps=sw, hist=[[v/nb for v in h] for h in STAT["hist"]],
               solves=STAT["solves"], matvecs=STAT["matvecs"],
               capped=STAT["capped"], maxres=STAT["maxres"],
               bond_rhs=bond(wfb), bond_x=xb, rhs_lost=float(lost))
    P("ROW " + json.dumps(row))
    P("  %-10s chi=%3d omega=%g: A/ED %.5f (from the +i eta solve alone "
      "%.5f) | %.0fs for the two solves | sweeps %s, relative residual by "
      "sweep (first solve) %s | local GMRES: %d solves, %d matvecs, %d not "
      "converged (worst %.1e) | bond of the rhs %d (norm^2 lost %.1e), of "
      "x %s"
      % (variant, chi, omega, val/ED[omega], one/ED[omega], dt, sw,
         " ".join("%.2e" % (v/nb) for v in (STAT["hist"][0] if STAT["hist"] else [])),
         STAT["solves"], STAT["matvecs"], STAT["capped"], STAT["maxres"],
         bond(wfb), lost, xb))


for chi in chis:
    for omega in omegas:
        for variant in (variants if PY else ["lib"]):
            replay(chi, omega, variant)
        if "--gk" in sys.argv:
            for lab, b in (("gk", C.Bgs), ("gk-rhs-chi", tk.compress(C.Bgs, chi, 0.0)[0])):
                g = tk.GK(S.Ws, b, S.E0 + omega)
                g.start(tk.compress(C.Bgs, chi, 0.0)[0])
                t = time.time()
                w = []
                for k in range(3):
                    o = g.sweep2(chi, 1e-12, "lanczos", 1e-8)
                    w.append(float(-tk.overlap(C.Bgs, g.x).imag/np.pi) if lab == "gk" else g.weight())
                P("ROW " + json.dumps(dict(kind="gkx", ns=S.ns, variant=lab, chi=chi, omega=omega, ed=ED[omega], A=w, t=time.time() - t)))
                P("  %-10s chi=%3d omega=%g: A/ED by sweep %s | %.0fs for 3 sweeps (prototype, ED ground state)"
                  % (lab, chi, omega, " ".join("%.5f" % (a/ED[omega]) for a in w), time.time() - t))
if "--call" in sys.argv:
    if PY:
        implicit.linear_solve = ls_lib
    for chi in chis[:2]:
        reset()
        fc.maxm = chi
        t = time.time()
        r = fc.get_dynamical_correlator(submode="CVM_explicit", name=(A, B),
                                        es=np.array([omegas[0]]), delta=ETA)
        e1 = float(np.real(fc.gs_energy()))
        ov = abs(complex(wf.dot(fc.get_gs())))
        P("the real call, chain.maxm=%d: A/ED %.5f, %.0fs; afterwards "
          "gs_energy() = %.10f (before %.10f), overlap of the chain's "
          "state with the maxm=64 state %.8f"
          % (chi, float(np.real(r[1][0]))/ED[omegas[0]], time.time() - t,
             e1, e0, ov))
        fc.maxm = 64
