"""The library's submode="CVM_explicit" (direct sweeps) against ED on the
Kondo chain of the conv stream, electron channel, eta = 0.02.
python3 dx.py nw backend chis [--omegas 0.3,0] [--gsm 64] [--gss 40] [--noed]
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
import dmrgpy
P("dmrgpy from", dmrgpy.__file__)
ED = {}
if "--noed" not in sys.argv:
    S = setup.setup(nw, lib_gs=False, gs_chi=256 if nw >= 6 else None)
    res, tri = setup.exact_x(S, "e", omegas)
    ED = {w: r[0] for w, r in zip(omegas, res)}
    P("ED weights", ED)
fc = tk.model(nw, backend, maxm=int(opt("--gsm", 64)),
              nsweeps=int(opt("--gss", 40)))
assert mode.resolve_mode(fc) == "DMRG"
t = time.time()
e0 = float(np.real(fc.gs_energy()))
P("library ground state on %s: E0 %.10f, %.0fs" % (backend, e0, time.time() - t))
X = ysr.tunneling_operators(fc, imp=fc.impurities[0])[0]
A, B = X.get_dagger(), X
for chi in chis:
    fc.cvm_maxm = chi
    for w in omegas:
        t = time.time()
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            es, out, rep = fc.get_dynamical_correlator(
                submode="CVM_explicit", name=(A, B), es=np.array([w]),
                delta=ETA, info=True)
        dt = time.time() - t
        val = float(np.real(out[0]))
        ed = ED.get(w)
        warn = [str(x.message)[:70] for x in wl
                if issubclass(x.category, RuntimeWarning)]
        row = dict(kind="dx", ns=fc.ns, backend=str(backend), chi=chi,
                   omega=w, ed=ed, A=val, t=dt,
                   weights=[float(np.real(v)) for v in rep["weight"][0]],
                   disc=rep["discarded"][0], est=rep["estimated_error"][0],
                   change=rep["change"][0], sweeps=rep["sweeps"][0],
                   solves=rep["solves"][0], at_cap=rep["solves_at_cap"][0],
                   matvecs=rep["matvecs"][0], conv=rep["converged"][0],
                   warn=warn)
        P("ROW " + json.dumps(row))
        err = (val / ed - 1) if ed else float("nan")
        ratio = row["est"] / abs(err) if (ed and err) else float("nan")
        P("  chi=%3d omega=%g: A=%.10f A/ED-1 %+.2e | est %.1e (ratio %.1f) "
          "change %s | sweeps %d, %d solves (%d at cap), %d matvecs, %.1fs "
          "| warnings %d"
          % (chi, w, val, err, row["est"], ratio,
             "%.1e" % row["change"] if row["change"] is not None else "-",
             row["sweeps"], row["solves"], row["at_cap"], row["matvecs"], dt,
             len(warn)))
