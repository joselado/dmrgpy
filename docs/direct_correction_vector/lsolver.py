"""The local solver of the direct solve, Lanczos (hermitian=True) against
restarted GMRES(30) (hermitian=False), on the same chain and state, through
the session method resolvent_correlator. Kondo chain, eta 0.02, B|GS> of
the electron channel.
python3 lsolver.py nw backend chis [--omegas 0.3,0]"""
import sys, time, json, warnings
import numpy as np
import tk
from tk import P
from dmrgpy import ysr, mode

warnings.simplefilter("ignore")


def opt(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


nw = int(sys.argv[1])
backend = sys.argv[2]
backend = int(backend) if backend.isdigit() else backend
chis = [int(c) for c in sys.argv[3].split(",")]
omegas = [float(w) for w in opt("--omegas", "0.3,0").split(",")]
P("args", sys.argv[1:])
fc = tk.model(nw, backend, maxm=64, nsweeps=40)
assert mode.resolve_mode(fc) == "DMRG"
e0 = float(np.real(fc.gs_energy()))
wf = fc.get_gs()
X = ysr.tunneling_operators(fc, imp=fc.impurities[0])[0]
P("E0 %.10f" % e0)
s = fc._session
if backend == "python":
    P("largest link of the session's H: %d"
      % max(ind.dim for i in range(1, fc.ns + 1) for ind in s.H.A(i).inds
            if ind.hastags("Link")))
for chi in chis:
    for w in omegas:
        for herm in (True, False):
            t = time.time()
            r = s.resolvent_correlator(fc.hamiltonian.to_terms(), X.to_terms(),
                                       None, wf.cpp_handle,
                                       [complex(e0 + w + 1j*tk.ETA)], chi,
                                       10, 1e-2, herm, "imag")[0]
            dt = time.time() - t
            A = -r["G"].imag/np.pi
            row = dict(kind="ls", ns=fc.ns, backend=str(backend), chi=chi,
                       omega=w, solver="lanczos" if herm else "gmres",
                       A=A, sweeps=r["sweeps"], solves=sum(r["solves"]),
                       at_cap=sum(r["at_cap"]), matvecs=sum(r["matvecs"]),
                       t=dt)
            P("ROW " + json.dumps(row))
            P("  chi=%3d omega=%g %-7s: A=%.10f | sweeps %d, %d solves, %d at "
              "cap, %d products (%.0f per solve), %.1fs"
              % (chi, w, row["solver"], A, row["sweeps"], row["solves"],
                 row["at_cap"], row["matvecs"], row["matvecs"]/row["solves"],
                 dt))
