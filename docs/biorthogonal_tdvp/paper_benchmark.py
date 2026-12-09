"""The long-range non-Hermitian Ising chain of arXiv:2609.15099, Eq. (S23):
H = J sum_{i<j} Z_i Z_j/|i-j|^alpha - h sum_i X_i - i k sum_i Z_i (Pauli),
J=-1, h=0.5, alpha=6, quenched from |+>^L, open chain (inferred).
L=10 against a dense expm; L=20 v3 against "python". Observables
<Z_{L/2}> and <X_{L/2}>, biorthogonal, up to t=3 (dt=0.05)."""
import sys, time, warnings
sys.path.insert(0, "/u/40/ladovj1/data/Documents/programs/dmrgpy/src")
import numpy as np, scipy.linalg as dlg
from dmrgpy import spinchain

J, h, alpha, dt, nt = -1.0, 0.5, 6.0, 0.05, 61

def ham(sc, L, k):
    H = 0
    for i in range(L):
        for j in range(i + 1, L):
            H = H + J*4*sc.Sz[i]*sc.Sz[j]/abs(i - j)**alpha
    return H - h*sum(2*sc.Sx[i] for i in range(L)) \
             - 1j*k*sum(2*sc.Sz[i] for i in range(L))

def run(v, L, k, maxm):
    sc = spinchain.Spin_Chain([2]*L, itensor_version=v)
    sc.maxm = maxm
    sc.set_hamiltonian(-sum(sc.Sx[i] for i in range(L)))  # |+>^L
    wf = sc.get_gs()
    sc.set_hamiltonian(ham(sc, L, k))
    m = L//2
    out = []
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        for op in (2*sc.Sz[m], 2*sc.Sx[m]):
            ts, vals, rep = sc.evolve_and_measure_biorthogonal(
                op, wf, nt=nt, dt=dt, info=True)
            out.append((vals, rep["certificate"], rep["beta"].min()))
    return out, len([x for x in w if "drifted" in str(x.message)])

def exact(L, k):
    sc = spinchain.Spin_Chain([2]*L, mode="ED")
    ed = sc.get_ED_obj()
    dense = lambda o: (lambda a: a.toarray() if hasattr(a, "toarray")
                       else np.array(a))(ed.get_operator(o))
    plus = np.ones(2**L, dtype=complex)/np.sqrt(2**L)
    H = dense(ham(sc, L, k))
    U, Ud = dlg.expm(-1j*dt*H), dlg.expm(-1j*dt*H.conj().T)
    m = L//2
    res = []
    for op in (2*sc.Sz[m], 2*sc.Sx[m]):
        A = dense(op); r = plus.copy(); l = plus.copy(); vals = []
        for _ in range(nt):
            vals.append(np.vdot(l, A@r)/np.vdot(l, r)); r = U@r; l = Ud@l
        res.append(np.array(vals))
    return res

for k in (0.05, 0.15):
    ref = exact(10, k)
    for v in ("python", 3):
        for maxm in (8, 16, 32):
            out, nw = run(v, 10, k, maxm)
            print("L=10 k=%.2f %-6s maxm=%2d  err Z %.1e X %.1e  eps %.1e  "
                  "min beta %.3f  warnings %d" % (k, v, maxm,
                  np.max(abs(out[0][0]-ref[0])), np.max(abs(out[1][0]-ref[1])),
                  max(out[0][1], out[1][1]), out[0][2], nw), flush=True)
    print("  biorthogonal Z at t=0,1,2,3:", np.round(ref[0][[0, 20, 40, 60]], 4))
for k in (0.05, 0.15):
    for maxm in (16, 32):
        res = {}
        for v in ("python", 3):
            t0 = time.time(); out, nw = run(v, 20, k, maxm)
            res[v] = out
            print("L=20 k=%.2f %-6s maxm=%2d eps %.1e min beta %.3f "
                  "warnings %d  %.0f s" % (k, v, maxm, max(out[0][1], out[1][1]),
                  out[0][2], nw, time.time()-t0), flush=True)
        print("  python vs v3: Z %.1e X %.1e" % (
            np.max(abs(res["python"][0][0]-res[3][0][0])),
            np.max(abs(res["python"][1][0]-res[3][1][0]))), flush=True)
