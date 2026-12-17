"""Time finish_task of a pickled PendingTask on NumPy and on JAX in double
and single precision (section 17 of mps_gpu_plan.md).

    python task_precision_timing.py run PENDING numpy|jax64|jax32 OUT
    python task_precision_timing.py cmp REF OTHER...

"run" prints one JSON line: the wall time of finish_task, its cost dict,
the number of XLA kernels loaded and the time spent compiling them, the
Krylov blocks, the check of every single-precision TASK run and the
warnings. Set JAXCACHE to a folder to keep the kernels on disk, so the
second process on it is the warm run. "cmp" prints the largest change of
the curve of each tip against REF, in units of its peak, on 800 points
from 1e-5 to 0.5 at b = 0.5."""
import json
import os
import pickle
import sys
import time
import warnings

import numpy as np


def run(pending, which, out):
    from dmrgpy import nrgclustermps, nrgmps
    from dmrgpy.pyitensor import backend
    kernels = [0, 0.0]
    if which.startswith("jax"):
        import jax
        backend.set_backend("jax")
        if os.environ.get("JAXCACHE"):
            backend.set_compile_cache(os.environ["JAXCACHE"])

        def listener(event, duration, **kw):
            if event == "/jax/core/compile/backend_compile_duration":
                kernels[0] += 1
                kernels[1] += duration
        jax.monitoring.register_event_duration_secs_listener(listener)
        backend.set_task_precision("single" if which == "jax32" else "double")
        print("# jax", jax.__version__, jax.devices(), flush=True)
    checks, real = [], nrgmps._single_precision_check

    def spy(*a, **kw):
        checks.append(real(*a, **kw))
        return checks[-1]
    nrgmps._single_precision_check = spy
    with open(pending, "rb") as f:
        p = pickle.load(f)
    t0 = time.time()
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        r = nrgclustermps.finish_task(p)
    wall = time.time() - t0
    with open(out, "wb") as f:
        pickle.dump(r, f)
    res, info = r if isinstance(r, tuple) else (r, None)
    print(json.dumps(dict(
        pending=os.path.basename(pending), backend=which, wall=wall,
        kernels=kernels[0], compile_s=kernels[1],
        cost=str((info or {}).get("cost")),
        blocks=str({k: v["krylov"]["blocks"] for k, v in res.task.items()}),
        checks=checks,
        warnings=sorted(set(str(w.message)[:200] for w in wl)))), flush=True)


def cmp(ref, others):
    from dmrgpy import nrgspectral
    es = np.concatenate([-np.logspace(np.log10(0.5), -5, 400),
                         np.logspace(-5, np.log10(0.5), 400)])

    def curves(path):
        with open(path, "rb") as f:
            r = pickle.load(f)
        res = r[0] if isinstance(r, tuple) else r
        om = res.tail.omega_n[-1] if hasattr(res.tail, "omega_n") else None
        return {k: nrgspectral.curve(es, np.asarray(w), np.asarray(W), T=res.T,
                                     omega_N=om, b=0.5)
                for k, (w, W) in res.by_operator.items()}
    A = curves(ref)
    for path in others:
        B = curves(path)
        print(os.path.basename(path), "against", os.path.basename(ref),
              json.dumps({k: float(np.max(np.abs(B[k] - A[k]))
                                   / np.max(np.abs(A[k]))) for k in A}),
              flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "run":
        run(*sys.argv[2:5])
    else:
        cmp(sys.argv[2], sys.argv[3:])
