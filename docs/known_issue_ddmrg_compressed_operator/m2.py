"""The ladder at low bond dimension: the weight against ED as a function of
cvm_maxm, new route (library) on a backend, and on "python" also the old
route (compressed MPO of M, b truncated to cvm_maxm), one frequency per
call, cold start.

python m2.py NW VERSION GSMAXM CVM_MAXMS [omegas] [nsweeps] [seed]
"""
import sys
import time
import warnings
import contextlib
import io
import numpy as np
from dmrgpy import ysr, capabilities
from dmrgpy.pyitensor import ddmrg
from dmrgpy.pyitensor.mposet import from_mpo
from dmrgpy.pyitensor.mpsalgebra import sum as mps_sum
from dmrgpy.pyitensor.autompo import AutoMPO
from dmrgpy.pyitensor.mpobuilder import to_mpo
from dmrgpy.pyitensor.chain import _BUILD_CUTOFF

warnings.simplefilter("ignore", capabilities.ExperimentalWarning)
T0 = time.time()
nw = int(sys.argv[1])
ver = sys.argv[2]
ver = int(ver) if ver.isdigit() else ver
gsm = int(sys.argv[3])
cms = [int(c) for c in sys.argv[4].split(",")]
omegas = [float(w) for w in (sys.argv[5] if len(sys.argv) > 5 else "0,0.3").split(",")]
nsw = int(sys.argv[6]) if len(sys.argv) > 6 else 6
seed = int(sys.argv[7]) if len(sys.argv) > 7 else 0
np.random.seed(seed)
ETA = 0.02
LAMBDA = 2.0
JK = 2*0.15*ysr.lambda_factor(LAMBDA)
fc = ysr.spin_chain_on_metal(2, nw, site=[0, 1], Js=0.3, JK=JK, Lambda=LAMBDA,
                             order="sides", itensor_version=ver)
fc.maxm, fc.nsweeps, fc.cutoff = gsm, 10, 1e-10
fc.cvm_solver, fc.cvm_nsweeps = "variational", nsw
e0 = float(np.real(fc.gs_energy()))
X = ysr.tunneling_operators(fc, imp=fc.impurities[0])[0]
A, B = X.get_dagger(), X
ed = np.real(fc.get_dynamical_correlator(mode="ED", name=(A, B),
                                         es=np.array(omegas), delta=ETA,
                                         submode="CVM")[1])
print("ns=%d version=%s gs maxm=%d E0=%.12f seed=%d ED=%s"
      % (fc.ns, ver, gsm, e0, seed, list(ed)), flush=True)


def old_route(w, cm):
    s = fc._session
    c = e0 + w
    a = AutoMPO(s.sites)
    a.add(-c, "Id", 1)
    Hsh = mps_sum(s.H, to_mpo(a, cutoff=_BUILD_CUTOFF, maxdim=s.mpomaxm),
                  cutoff=s.cutoff, maxdim=s.mpomaxm)
    a2 = AutoMPO(s.sites)
    a2.add(ETA*ETA, "Id", 1)
    M = mps_sum(s._mult_mpo(Hsh, Hsh),
                to_mpo(a2, cutoff=_BUILD_CUTOFF, maxdim=s.mpomaxm),
                cutoff=s.cutoff, maxdim=s.mpomaxm)
    S2 = s._mpo(B.to_terms())
    maxm0 = s.maxm
    s.maxm = cm
    b = s._apply_mpo(S2, s.wf0)*(-ETA)
    s.maxm = maxm0
    x, W, sw = ddmrg.correction_vector(from_mpo(M), b, cm, nsw, s.cutoff)
    return -W/(np.pi*ETA), sum(r["negative"] for r in sw)


for cm in cms:
    fc.cvm_maxm = cm
    for k, w in enumerate(omegas):
        t = time.time()
        with contextlib.redirect_stdout(io.StringIO()):
            with warnings.catch_warnings(record=True) as wl:
                warnings.simplefilter("always")
                r = fc.get_dynamical_correlator(name=(A, B), es=np.array([w]),
                                                delta=ETA, submode="CVM",
                                                info=True)
        inf = r[2]
        line = ("cvm_maxm=%2d w=%g new=%.8g ED=%.8g new/ED=%.6f opcheck=%.2g "
                "neg=%d cap(all)=%d cap(last)=%d sweeps W=%s t=%.1fs"
                % (cm, w, np.real(r[1][0]), ed[k], np.real(r[1][0])/ed[k],
                   inf["operator_check"][0], inf["negative_curvature"][0],
                   inf["solves_at_cap"][0], inf["solves_at_cap_last_sweep"][0],
                   ["%.10g" % v for v in inf["W"][0]], time.time()-t))
        if ver == "python":
            try:
                o, neg = old_route(w, cm)
                line += " | old=%.8g old/ED=%.6f old neg=%d" % (o, o/ed[k], neg)
            except Exception as ex:
                line += " | old raised %s" % ex
        print(line, flush=True)
print("total %.1fs" % (time.time()-T0))
