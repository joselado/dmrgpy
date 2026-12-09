"""BUG against two-site TDVP on a stiff Lindbladian where the midpoint
bases (up to 4 maxdim) do not cover the full middle bond, with the
representability floor: the error of the best truncation of each exact
snapshot to maxdim, by sequential SVDs of the exact vector.

usage: python check_floor.py MODEL L RATE MAXDIM [ALPHA]
  MODEL bh  : Bose-Hubbard of tests/test_lindblad.py, two bosons, kappa=RATE
  MODEL xxz : spin-1/2 XXZ chain, decay 2 and dephasing RATE on every site
  ALPHA     : complex step z = dt exp(-i ALPHA), as on a CLIK branch
"""
import sys, time, os
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[4] / "src"))
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply
import bug
from dmrgpy import bosonchain, spinchain
from dmrgpy.lindblad import Lindblad_Chain
from dmrgpy.pyitensor.task import mpo_arrays
from dmrgpy.pyitensor.tdvp import tdvp_step
from dmrgpy.pyitensor.rsi import dense_vector
from dmrgpy.pyitensor.gse import global_subspace_expand

model, Ls, rate, maxdim = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
alpha = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
dt, nsnap, NGSE = 0.5, 6, 3
z = dt * np.exp(-1j * alpha)
if model == "bh":
    Nb = 2
    ch = bosonchain.Bosonic_Chain(Ls, maxnb=[Nb + 1] * Ls, itensor_version="python")
    h = sum(-(ch.Adag[j + 1] * ch.A[j] + ch.Adag[j] * ch.A[j + 1]) for j in range(Ls - 1))
    ch.set_hamiltonian(h + 0.5 * sum(ch.N[j] * (ch.N[j] - 1) for j in range(Ls)))
    jumps = [np.sqrt(rate) * (ch.Adag[j + 1] + ch.Adag[j]) * (ch.A[j + 1] - ch.A[j])
             for j in range(Ls - 1)]
    d = Nb + 1
    k = [1] * Nb + [0] * (Ls - Nb)
    starts = ((k, k), (k, k[::-1]))
else:
    ch = spinchain.Spin_Chain([2] * Ls, itensor_version="python")
    H = sum(ch.Sx[i] * ch.Sx[i + 1] + ch.Sy[i] * ch.Sy[i + 1] + 0.5 * ch.Sz[i] * ch.Sz[i + 1]
            for i in range(Ls - 1)) + sum(0.3 * ch.Sx[i] for i in range(Ls))
    ch.set_hamiltonian(H)
    jumps = [np.sqrt(2.0) * (ch.Sx[i] - 1j * ch.Sy[i]) for i in range(Ls)]
    jumps += [np.sqrt(rate) * ch.Sz[i] for i in range(Ls)]
    d = 2
    neel = [i % 2 for i in range(Ls)]
    starts = ((neel, neel), (neel, [1 - x for x in neel]))
lc = Lindblad_Chain(ch, jumps)
S = lc.doubled._session
Gmpo = S._mpo(lc.L.to_terms())
G = mpo_arrays(Gmpo)
Gs = sp.csr_matrix(bug.mpo_dense(G))
nd = 2 * Ls
full = min(d ** Ls, d ** Ls)
print(f"{model} L={Ls} rate={rate} maxdim={maxdim} (4*maxdim={4*maxdim}, full middle bond {d**Ls}) "
      f"z={z:.3f}; |G|_1={abs(Gs).sum(axis=0).max():.0f}", flush=True)


def floor(v):
    """Relative error of the best maxdim truncation, sequential SVDs."""
    arrays, rest, dl = [], v.reshape(1, -1), 1
    for i in range(nd - 1):
        M = rest.reshape(dl * d, -1)
        U, s, Vh = np.linalg.svd(M, full_matrices=False)
        kk = min(maxdim, len(s))
        arrays.append(U[:, :kk].reshape(dl, d, kk))
        rest = s[:kk, None] * Vh[:kk]
        dl = kk
    arrays.append(rest.reshape(dl, d, 1))
    w = dense_vector(arrays)
    return np.linalg.norm(w - v) / np.linalg.norm(v)


def occ(n):
    v = np.zeros(d); v[n] = 1; return v


for ket, bra in starts:
    vecs = []
    for i in range(Ls):
        vecs += [occ(ket[i]), occ(bra[i])]
    v0 = vecs[0]
    for v in vecs[1:]:
        v0 = np.kron(v0, v)
    exact = [v0.astype(complex)]
    for _ in range(nsnap):
        exact.append(expm_multiply(Gs * z, exact[-1]))
    fl = max(floor(x) for x in exact[1:])
    print(f" start ket {ket} bra {bra}: exact norms "
          + " ".join(f"{np.linalg.norm(x):.2g}" for x in exact[1:])
          + f"; floor (max rel) {fl:.1e}", flush=True)

    def report(name, vs, t, mv=None):
        rel = max(np.linalg.norm(v - x) / np.linalg.norm(x) for v, x in zip(vs, exact[1:]))
        ab = max(np.linalg.norm(v - x) for v, x in zip(vs, exact[1:]))
        extra = f" matvecs {mv}" if mv is not None else ""
        print(f"   {name:10s} max rel err {rel:.2e}  abs {ab:.1e}  {t:6.1f}s{extra}", flush=True)

    for name, step in (("BUG", bug.bug_step), ("midBUG", bug.midpoint_step)):
        for sub in (1, 2):
            st = bug.from_product(vecs, Ls)
            vs, t0 = [], time.time()
            bug.COUNT["matvec"] = 0
            try:
                for m in range(nsnap):
                    if m < NGSE:
                        p = global_subspace_expand(Gmpo, S.mps_from_site_arrays(bug.to_arrays(st)),
                                                   3, 1e-12, maxdim=maxdim, bond_maxdim=maxdim)
                        st = bug.from_arrays(S.mps_site_arrays(p), Ls)
                    for _ in range(sub):
                        st, _ = step(st, G, z / sub, maxdim, 1e-12)
                    vs.append(bug.dense(st))
                report(f"{name} x{sub}", vs, time.time() - t0, bug.COUNT["matvec"])
            except Exception as e:
                print(f"   {name} x{sub} failed: {type(e).__name__} {e}", flush=True)
    for sub in (1, 2, 4, 8):
        psi = S.mps_from_site_arrays([v.reshape(1, -1, 1).astype(complex) for v in vecs])
        vs, t0 = [], time.time()
        try:
            with np.errstate(all="ignore"):
                for m in range(nsnap):
                    if m < NGSE:
                        psi = global_subspace_expand(Gmpo, psi, 3, 1e-12, maxdim=maxdim, bond_maxdim=maxdim)
                    for _ in range(sub):
                        tdvp_step(psi, Gmpo, 1j * z / sub, cutoff=1e-12, maxdim=maxdim, hermitian=False)
                    vs.append(dense_vector(S.mps_site_arrays(psi)))
            report(f"TDVP2 x{sub}", vs, time.time() - t0)
        except Exception as e:
            print(f"   TDVP2 x{sub} failed: {type(e).__name__}", flush=True)
