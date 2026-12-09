"""Stiff Bose-Hubbard Lindbladian (tests/test_lindblad.py, kappa=10, 3 sites,
2 bosons): exp(L t)|rho0>> by BUG and by two-site TDVP with sub-steps,
against the dense superoperator."""
import sys, time
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[4] / "src"))
import numpy as np
from scipy.sparse.linalg import expm_multiply
import scipy.sparse as sp, os
import bug
from dmrgpy import bosonchain
from dmrgpy.lindblad import Lindblad_Chain
from dmrgpy.pyitensor.task import mpo_arrays
from dmrgpy.pyitensor.tdvp import tdvp_step
from dmrgpy.pyitensor.rsi import dense_vector
from dmrgpy.pyitensor.gse import global_subspace_expand
NGSE = 3

Ls = int(sys.argv[3]) if len(sys.argv) > 3 else 3
Nb = 2
kappa = float(sys.argv[1]) if len(sys.argv) > 1 else 10.0
maxdim = int(sys.argv[2]) if len(sys.argv) > 2 else 64
dt, nsnap = 0.5, 6
bc = bosonchain.Bosonic_Chain(Ls, maxnb=[Nb + 1] * Ls, itensor_version="python")
h = sum(-(bc.Adag[j + 1] * bc.A[j] + bc.Adag[j] * bc.A[j + 1]) for j in range(Ls - 1))
bc.set_hamiltonian(h + 0.5 * sum(bc.N[j] * (bc.N[j] - 1) for j in range(Ls)))
jumps = [np.sqrt(kappa) * (bc.Adag[j + 1] + bc.Adag[j]) * (bc.A[j + 1] - bc.A[j])
         for j in range(Ls - 1)]
lc = Lindblad_Chain(bc, jumps)
S = lc.doubled._session
Gmpo = S._mpo(lc.L.to_terms())
G = mpo_arrays(Gmpo)
Gd = bug.mpo_dense(G)
ev = np.linalg.eigvals(Gd) if Gd.shape[0] < 2000 else np.array([np.nan])
print(f"kappa={kappa} maxdim={maxdim} dt={dt}; fastest rate {-ev.real.min():.1f}, max Re {ev.real.max():.1e}")
d = Nb + 1
def occ(n):
    v = np.zeros(d); v[n] = 1; return v
_k = [1] * Nb + [0] * (Ls - Nb)
for ket, bra in ((_k, _k), (_k, _k[::-1])):
    vecs = []
    for i in range(Ls):
        vecs += [occ(ket[i]), occ(bra[i])]
    v0 = vecs[0]
    for v in vecs[1:]:
        v0 = np.kron(v0, v)
    v0 = v0.astype(complex)
    one = np.zeros_like(v0)       # vectorized identity in the doubled basis
    for idx in np.ndindex(*([d] * Ls)):
        k = 0
        for i in range(Ls):
            k = k * d * d + idx[i] * d + idx[i]
        one[k] = 1
    cache = os.path.join(os.environ.get("BUG_CACHE", ""), f"exact_L{Ls}_k{kappa}_{''.join(map(str,ket))}_{''.join(map(str,bra))}.npy")
    if os.environ.get("BUG_CACHE") and os.path.exists(cache):
        exact = list(np.load(cache))
    else:
        Gs = sp.csr_matrix(Gd)
        exact = [v0]
        for _ in range(nsnap):
            exact.append(expm_multiply(Gs * dt, exact[-1]))
        if os.environ.get("BUG_CACHE"):
            np.save(cache, np.array(exact))
    print(f"start ket {ket} bra {bra}; exact norms", " ".join(f"{np.linalg.norm(x):.3g}" for x in exact[1:]))
    def report(name, vs, t):
        rel = max(np.linalg.norm(v - x) / np.linalg.norm(x) for v, x in zip(vs, exact[1:]))
        ab = max(np.linalg.norm(v - x) for v, x in zip(vs, exact[1:]))
        tr = max(abs(np.vdot(one, v) - np.vdot(one, x)) for v, x in zip(vs, exact[1:]))
        print(f"  {name:12s} max abs err {ab:.2e}  rel {rel:.1e}  max trace err {tr:.1e}  {t:.1f}s", flush=True)
    for name, step in (("BUG", bug.bug_step), ("midBUG", bug.midpoint_step)):
        for sub in (1, 2, 4):
            st = bug.from_product(vecs, Ls)
            vs, t0 = [], time.time()
            for m in range(nsnap):
                if m < NGSE:
                    p = global_subspace_expand(Gmpo, S.mps_from_site_arrays(bug.to_arrays(st)), 3, 1e-12, maxdim=maxdim, bond_maxdim=maxdim)
                    st = bug.from_arrays(S.mps_site_arrays(p), Ls)
                for _ in range(sub):
                    st, _ = step(st, G, dt / sub, maxdim, 1e-12)
                vs.append(bug.dense(st))
            report(f"{name} x{sub}", vs, time.time() - t0)
    for sub in (1, 2, 4, 8):
        psi = S.mps_from_site_arrays([v.reshape(1, -1, 1).astype(complex) for v in vecs])
        vs, t0 = [], time.time()
        try:
            for m in range(nsnap):
                if m < NGSE:
                    psi = global_subspace_expand(Gmpo, psi, 3, 1e-12, maxdim=maxdim, bond_maxdim=maxdim)
                for _ in range(sub):
                    tdvp_step(psi, Gmpo, 1j * dt / sub, cutoff=1e-12, maxdim=maxdim, hermitian=False)
                vs.append(dense_vector(S.mps_site_arrays(psi)))
            report(f"TDVP2 x{sub}", vs, time.time() - t0)
        except Exception as e:
            print(f"  TDVP2 x{sub} failed: {type(e).__name__} {e}")
