"""The operator set and one small variational correction vector on
"python", NumPy against JAX on the device."""
import contextlib
import io
import time
import warnings
import numpy as np
from dmrgpy import spinchain, capabilities
from dmrgpy.pyitensor import backend as bk

warnings.simplefilter("ignore", capabilities.ExperimentalWarning)


def run(name):
    bk.set_backend(name)
    print("backend", bk.backend_name(), bk.device_info(), flush=True)
    np.random.seed(5)
    sc = spinchain.Spin_Chain(["S=1/2"]*8, itensor_version="python")
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(7))
    sc.set_hamiltonian(h + 0.3*sc.Sz[0])
    sc.maxm, sc.nsweeps = 20, 6
    t = time.time()
    sc.gs_energy()
    gs = sc.get_gs()
    a, b = sc.Sx[1]*gs, sc.Sz[2]*gs
    S = sc._session
    Hm = S.hamiltonian_mpo()
    X = S.build_operator(sc.Sx[0].to_terms())
    Y = S.build_operator(sc.Sz[3].to_terms())
    me = S.operator_set_matrix_element(
        [(0.7, [Hm, Hm]), (0.3+0.2j, [X, Y]), (-1.1, [Hm])], 0.5,
        a.cpp_handle, b.cpp_handle)
    chk = S.ddmrg_operator_check()
    sc.cvm_solver, sc.cvm_maxm, sc.cvm_nsweeps = "variational", 12, 3
    with contextlib.redirect_stdout(io.StringIO()):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            r = sc.get_dynamical_correlator(name=(sc.Sz[2], sc.Sz[2]),
                                            es=np.array([0.5, 1.0]),
                                            delta=0.1, submode="CVM",
                                            info=True)
    print(name, "matrix element", me, "check", chk, flush=True)
    print(name, "weights", np.real(r[1]), "W", r[2]["W"],
          "time %.1fs" % (time.time()-t), flush=True)
    bk.set_backend("numpy")
    return me, np.array(chk), np.real(r[1])


m0, c0, y0 = run("numpy")
m1, c1, y1 = run("jax")
print("diff matrix element %.3g, check %.3g, weights %.3g (relative)"
      % (abs(m1-m0)/abs(m0), np.max(np.abs(c1-c0)/np.abs(c0)),
         np.max(np.abs(y1-y0)/np.abs(y0))))
