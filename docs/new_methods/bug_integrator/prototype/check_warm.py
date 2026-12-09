"""Is the BUG error made in the first steps from a product state? Start
BUG from the exact state at t0 (compressed to maxdim) and evolve to T."""
import sys
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[4] / "src"))
import numpy as np
from scipy.sparse.linalg import expm_multiply
import bug
from dmrgpy import spinchain
from dmrgpy.pyitensor.task import mpo_arrays
N, maxdim, T = 12, 16, 1.0
sc = spinchain.Spin_Chain([2] * N, itensor_version="python")
H = sum(sc.Sz[i] * sc.Sz[i + 1] for i in range(N - 1)) + sum(0.9 * sc.Sx[i] + 0.4 * sc.Sz[i] for i in range(N))
W = mpo_arrays(sc._session._mpo((4 * H).to_terms()))
G = [w.copy() for w in W]; G[0] = -1j * G[0]
Hd = bug.mpo_dense(W)
v0 = np.zeros(2 ** N, complex); v0[int("0" * (N // 2) + "1" * (N // 2), 2)] = 1
def to_mps(v):
    arrays, rest, dl = [], v.reshape(1, -1), 1
    for i in range(N - 1):
        M = rest.reshape(dl * 2, -1)
        U, S, Vh = np.linalg.svd(M, full_matrices=False)
        k = min(maxdim, int(np.sum(S > 1e-14 * S[0])))
        arrays.append(U[:, :k].reshape(dl, 2, k)); rest = S[:k, None] * Vh[:k]; dl = k
    arrays.append(rest.reshape(dl, 2, 1))
    return arrays
ex = expm_multiply(-1j * T * Hd, v0)
for t0 in (0.0, 0.05, 0.2):
    vt = expm_multiply(-1j * t0 * Hd, v0)
    for dt in (0.1, 0.05, 0.025):
        nst = int(round((T - t0) / dt))
        out = []
        for name, step in (("BUG", bug.bug_step), ("midBUG", bug.midpoint_step)):
            st = bug.from_arrays(to_mps(vt), N // 2)
            for _ in range(nst):
                st, _ = step(st, G, (T - t0) / nst, maxdim, 1e-12)
            out.append(f"{name} {np.linalg.norm(bug.dense(st) - ex):.2e}")
        print(f"t0={t0} dt={dt}", "  ".join(out), flush=True)
