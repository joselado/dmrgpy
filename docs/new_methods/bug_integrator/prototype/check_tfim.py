"""BUG against exact evolution and two-site TDVP on a tilted-field Ising
chain (non-integrable), Hermitian H, real time."""
import sys, time
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[4] / "src"))
import numpy as np
from scipy.sparse.linalg import expm_multiply
import bug
from dmrgpy import spinchain
from dmrgpy.pyitensor.task import mpo_arrays
from dmrgpy.pyitensor.tdvp import tdvp_step
from dmrgpy.pyitensor.rsi import dense_vector

N = int(sys.argv[1]) if len(sys.argv) > 1 else 8
maxdim = int(sys.argv[2]) if len(sys.argv) > 2 else 64
T = 1.0
sc = spinchain.Spin_Chain([2] * N, itensor_version="python")
H = sum(sc.Sz[i] * sc.Sz[i + 1] for i in range(N - 1))
H = H + sum(0.9 * sc.Sx[i] + 0.4 * sc.Sz[i] for i in range(N))
sc.set_hamiltonian(4 * H)          # Pauli units
S = sc._session
Hmpo = S._mpo(H.to_terms())
Hmpo = S._mpo((4 * H).to_terms())
W = mpo_arrays(Hmpo)
G = [w.copy() for w in W]
G[0] = -1j * G[0]
Hd = bug.mpo_dense(W)
assert np.allclose(Hd, Hd.conj().T)
up, dn = np.array([1, 0.]), np.array([0, 1.])
vecs = [up if i < N // 2 else dn for i in range(N)]       # domain wall
v0 = vecs[0]
for v in vecs[1:]:
    v0 = np.kron(v0, v)
ex = expm_multiply(-1j * T * Hd, v0.astype(complex))
print(f"N={N} maxdim={maxdim} T={T}")
for dt in (0.2, 0.1, 0.05, 0.025):
    nst = int(round(T / dt))
    row = [f"dt={dt:6.3f}"]
    for name, step in (("BUG", bug.bug_step), ("midBUG", bug.midpoint_step)):
        st = bug.from_product(vecs, N // 2)
        bug.COUNT["matvec"] = 0
        t0 = time.time()
        for _ in range(nst):
            st, _ = step(st, G, dt, maxdim, 1e-12)
        v = bug.dense(st)
        row.append(f"{name} err={np.linalg.norm(v-ex):.2e} nrm-1={np.linalg.norm(v)-1:.1e} "
                   f"E={np.vdot(v,Hd@v).real:.6f} mv={bug.COUNT['matvec']} {time.time()-t0:.1f}s")
    psi = S.mps_from_site_arrays([v.reshape(1, -1, 1).astype(complex) for v in vecs])
    t0 = time.time()
    for _ in range(nst):
        tdvp_step(psi, Hmpo, dt, cutoff=1e-12, maxdim=maxdim)
    v = dense_vector(S.mps_site_arrays(psi))
    row.append(f"TDVP2 err={np.linalg.norm(v-ex):.2e} {time.time()-t0:.1f}s")
    print("  ".join(row), flush=True)
print("E exact", np.vdot(v0, Hd @ v0).real)
