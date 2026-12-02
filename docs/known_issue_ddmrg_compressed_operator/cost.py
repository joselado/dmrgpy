"""Wall time of cvm_solver="variational" on the Kondo dimer, one frequency,
before (master) and after (operator set); works on either tree.

python cost.py NW VERSION CVM_MAXM NSWEEPS OMEGA
"""
import sys
import time
import contextlib
import io
import warnings
import numpy as np
from dmrgpy import ysr

warnings.simplefilter("ignore")
nw, ver, cm, nsw, w = (int(sys.argv[1]), sys.argv[2], int(sys.argv[3]),
                       int(sys.argv[4]), float(sys.argv[5]))
ETA = float(sys.argv[6]) if len(sys.argv) > 6 else 0.02
MAXIT = int(sys.argv[7]) if len(sys.argv) > 7 else 200
ver = int(ver) if ver.isdigit() else ver
LAMBDA = 2.0
JK = 2*0.15*ysr.lambda_factor(LAMBDA)
np.random.seed(0)
fc = ysr.spin_chain_on_metal(2, nw, site=[0, 1], Js=0.3, JK=JK, Lambda=LAMBDA,
                             order="sides", itensor_version=ver)
fc.maxm, fc.nsweeps, fc.cutoff = 64, 10, 1e-10
fc.cvm_solver, fc.cvm_maxm, fc.cvm_nsweeps = "variational", cm, nsw
fc.cvm_local_maxiter = MAXIT
fc.gs_energy()
X = ysr.tunneling_operators(fc, imp=fc.impurities[0])[0]
t = time.time()
try:
    with contextlib.redirect_stdout(io.StringIO()):
        try:
            r = fc.get_dynamical_correlator(name=(X.get_dagger(), X),
                                            es=np.array([w]), delta=ETA,
                                            submode="CVM", info=True)
            extra = "per sweep %s s, matvecs %s, cap(last) %s, neg %s" % (
                ["%.1f" % (s/nsw) for s in r[2]["seconds"]],
                r[2]["matvecs"], r[2]["solves_at_cap_last_sweep"],
                r[2]["negative_curvature"])
        except TypeError:
            r = fc.get_dynamical_correlator(name=(X.get_dagger(), X),
                                            es=np.array([w]), delta=ETA,
                                            submode="CVM")
            extra = "(old code, no info)"
    print("eta=%g ns=%d v=%s cvm_maxm=%d nsweeps=%d w=%g weight=%.8g call %.1fs, "
          "%.1fs per sweep; %s" % (ETA, fc.ns, ver, cm, nsw, w, np.real(r[1][0]),
                                   time.time()-t, (time.time()-t)/nsw, extra))
except Exception as ex:
    print("ns=%d v=%s raised after %.1fs: %s" % (fc.ns, ver, time.time()-t,
                                                ex))
