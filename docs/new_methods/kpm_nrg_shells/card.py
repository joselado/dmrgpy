"""The card against one core at the block sizes of the study: eigh in
float64 and float32, a d x d product in float64 and float32 (full
precision, no TF32), and the apply of a d x d matrix to 8 vectors in
float64. JAX on the card, NumPy on one core (BLAS pinned by the caller).

usage: python card.py [ds=950,2000,4000]
"""

import json
import sys
import time

import numpy as np
import jax

jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp # noqa: E402

opt = dict(ds="950,2000,4000")
for a in sys.argv[1:]:
    k, v = a.split("=")
    opt[k] = v


def best(f, reps=3):
    f() # warm-up and compile
    t = np.inf
    for _ in range(reps):
        t0 = time.perf_counter()
        f()
        t = min(t, time.perf_counter() - t0)
    return t


dev = jax.devices()[0]
print(json.dumps(dict(device=str(dev))), flush=True)
with jax.default_matmul_precision("highest"):
    for d in [int(x) for x in opt["ds"].split(",")]:
        rng = np.random.default_rng(0)
        A = rng.standard_normal((d, d))
        H = A + A.T
        X = rng.standard_normal((d, 8))
        row = dict(d=d)
        row["cpu_eigh64"] = best(lambda: np.linalg.eigh(H), 2)
        row["cpu_eigh32"] = best(lambda: np.linalg.eigh(H.astype(np.float32)), 2)
        row["cpu_gemm64"] = best(lambda: H @ H)
        row["cpu_gemm32"] = best(lambda: H.astype(np.float32) @ H.astype(np.float32))
        row["cpu_apply8"] = best(lambda: H @ X)
        for dt, tag in ((jnp.float64, "64"), (jnp.float32, "32")):
            Hd = jax.device_put(jnp.asarray(H, dtype=dt), dev)
            eig = jax.jit(jnp.linalg.eigh)
            mm = jax.jit(lambda a, b: a @ b)
            row["gpu_eigh" + tag] = best(
                lambda: jax.block_until_ready(eig(Hd)), 2)
            row["gpu_gemm" + tag] = best(
                lambda: jax.block_until_ready(mm(Hd, Hd)))
        Hd = jax.device_put(jnp.asarray(H), dev)
        Xd = jax.device_put(jnp.asarray(X), dev)
        mm = jax.jit(lambda a, b: a @ b)
        row["gpu_apply8"] = best(lambda: jax.block_until_ready(mm(Hd, Xd)))
        for k in ("eigh64", "eigh32", "gemm64", "gemm32", "apply8"):
            row["gain_" + k] = row["cpu_" + k]/row["gpu_" + k]
        print(json.dumps(row), flush=True)
