"""The direct solve of CVM_explicit on the GPU (jax backend) against NumPy,
8 and 10 sites of the Kondo chain, eta 0.02.
python3 gpu.py"""
import time, warnings
import numpy as np
import tk
from tk import P
from dmrgpy import ysr
from dmrgpy.pyitensor import backend as bk

warnings.simplefilter("ignore")
out = {}
for name in ("numpy", "jax"):
    bk.set_backend(name)
    P("backend", bk.backend_name(), bk.device_info())
    for nw, chi in ((3, 12), (4, 16)):
        fc = tk.model(nw, "python", maxm=64, nsweeps=20)
        fc.gs_energy()
        X = ysr.tunneling_operators(fc, imp=fc.impurities[0])[0]
        fc.cvm_maxm = chi
        t = time.time()
        es, y, rep = fc.get_dynamical_correlator(
            submode="CVM_explicit", name=(X.get_dagger(), X),
            es=np.array([0.3, 0.0]), delta=tk.ETA, info=True)
        out[(name, nw)] = np.real(y)
        P("%s ns=%d cvm_maxm=%d: weights %s, %.1fs, sweeps %s"
          % (name, fc.ns, chi, np.array2string(np.real(y), precision=12),
             time.time() - t, rep["sweeps"]))
for nw in (3, 4):
    a, b = out[("numpy", nw)], out[("jax", nw)]
    P("nw=%d: max |jax - numpy|/|numpy| = %.2e" % (nw, np.max(np.abs(a - b) / np.abs(a))))
