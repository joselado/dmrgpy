"""The variational route (cvm_solver="variational") and its truncation-loss
certificate against ED on the Kondo chain of the conv stream, electron
channel, eta = 0.02.
python3 dv.py nw backend chis [--omegas 0.3,0] [--cap 200] [--nsw 6]
Prints one ROW (json) per (chi, omega)."""
import sys, time, json, warnings
import numpy as np
import tk, setup
from tk import P
from dmrgpy import ysr, mode


def opt(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


nw = int(sys.argv[1])
backend = sys.argv[2]
backend = int(backend) if backend.isdigit() else backend
chis = [int(c) for c in sys.argv[3].split(",")]
omegas = [float(w) for w in opt("--omegas", "0.3,0").split(",")]
ETA = tk.ETA
P("args", sys.argv[1:])
S = setup.setup(nw, lib_gs=False, gs_chi=256 if nw >= 6 else None)
res, tri = setup.exact_x(S, "e", omegas)
ED = {w: r[0] for w, r in zip(omegas, res)}
P("ED weights", ED)
fc = tk.model(nw, backend, maxm=64, nsweeps=40)
assert mode.resolve_mode(fc) == "DMRG"
e0 = float(np.real(fc.gs_energy()))
P("library ground state on %s: E0 %.10f (ED %.10f)" % (backend, e0, S.E0))
X = ysr.tunneling_operators(fc, imp=fc.impurities[0])[0]
A, B = X.get_dagger(), X
fc.cvm_solver = "variational"
fc.cvm_local_maxiter = int(opt("--cap", 200))
fc.cvm_nsweeps = int(opt("--nsw", 6))
for chi in chis:
    fc.cvm_maxm = chi
    for w in omegas:
        t = time.time()
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            es, out, rep = fc.get_dynamical_correlator(
                submode="CVM", name=(A, B), es=np.array([w]), delta=ETA,
                info=True)
        dt = time.time() - t
        val = float(np.real(out[0]))
        err = val / ED[w] - 1
        cert = rep["truncation_loss"][0]
        warn = [str(x.message)[:70] for x in wl
                if issubclass(x.category, RuntimeWarning)]
        row = dict(kind="dv", ns=fc.ns, backend=str(backend), chi=chi,
                   omega=w, ed=ED[w], A=val, cert=cert, t=dt,
                   at_cap=rep["solves_at_cap_last_sweep"][0],
                   W=rep["W"][0], warn=warn)
        P("ROW " + json.dumps(row))
        P("  chi=%3d omega=%g: A/ED %.5f (err %+.2e) | truncation loss %.2e "
          "(ratio to |err| %.2f) | at cap (last sweep) %d | %.1fs | "
          "warnings %d %s"
          % (chi, w, val / ED[w], err, cert,
             cert / abs(err) if err else float("nan"), row["at_cap"], dt,
             len(warn), [m[:40] for m in warn]))
