"""The blocks of one shell as dense matrices and as a structured operator
(the diagonal of the kept energies plus the hopping blocks through the
old f), and the timers of part (a) and of the apply of part (b): eigh,
eigvalsh, the subset eigh, gemm, SP2 purification and the Chebyshev
filtered subspace iteration (ChFSI)."""

import time

import numpy as np
import scipy.linalg as sla
from scipy.linalg import lapack

from dmrgpy.nrgthermo import _CLOC, _NLOC, _block_hamiltonian


TRIDIAGONAL = True # time_blocks also times tridiagonal_route


class Structured(object):
    """H of one block as diag + sum of (o1, k1, o2, k2, blk) hopping
    blocks, each applied in both directions."""

    def __init__(self, diag, hops):
        self.diag = diag
        self.hops = hops
        self.d = len(diag)

    def nnz(self):
        return self.d + 2*sum(k1*k2 for o1, k1, o2, k2, b in self.hops)

    def dense(self):
        H = np.diag(self.diag)
        for o1, k1, o2, k2, b in self.hops:
            H[o1:o1+k1, o2:o2+k2] += b
            H[o2:o2+k2, o1:o1+k1] += b.T
        return H

    def apply(self, X):
        Y = self.diag[:, None]*X
        for o1, k1, o2, k2, b in self.hops:
            Y[o1:o1+k1] += b @ X[o2:o2+k2]
            Y[o2:o2+k2] += b.T @ X[o1:o1+k1]
        return Y


def one_channel_blocks(data):
    """The blocks of the shell of a dump of profile_shells.py: {label:
    (Structured, dense H, nk)}."""
    old = {"E": data["kE"], "F": data["kF"]}
    ek, tk = data["ek"], data["tk"]
    out = {}
    for new, (cl, d) in data["comps"].items():
        diag = np.zeros(d)
        where = {}
        for lab, a, o, k in cl:
            diag[o:o+k] = old["E"][lab] + ek*_NLOC[a]
            where[(lab, a)] = (o, k)
        hops = []
        for s in (1, -1):
            F = old["F"][s]
            for (a1, a2), c in _CLOC[s].items():
                for lab2, a, o2, k2 in cl:
                    if a != a2:
                        continue
                    lab1 = (lab2[0] + 1, lab2[1] + s)
                    if (lab1, a1) not in where or (lab2, lab1) not in F:
                        continue
                    o1, k1 = where[(lab1, a1)]
                    sign = -1.0 if lab2[0] % 2 else 1.0
                    hops.append((o1, k1, o2, k2,
                                 np.ascontiguousarray(tk*c*sign
                                                      *F[(lab2, lab1)].T)))
        S = Structured(diag, hops)
        H = _block_hamiltonian(old, cl, d, ek, "hop", tk)
        out[new] = (S, H, data["nk"].get(new, 0))
    return out


def best(f, reps=3):
    """The fastest of reps calls of f (seconds), and its last result."""
    t, r = np.inf, None
    for _ in range(reps):
        t0 = time.perf_counter()
        r = f()
        t = min(t, time.perf_counter() - t0)
    return t, r


def sp2(H, nocc, emin, emax, tol=1e-10, maxit=200):
    """SP2 purification (Niklasson, PRB 66, 155115) to the projector on
    the lowest nocc states of H, with the exact spectral bounds. Returns
    the projector, the number of iterations (one d x d product each) and
    the final idempotency error ||P^2 - P||_F/sqrt(nocc)."""
    d = H.shape[0]
    X = (emax*np.eye(d) - H)/(emax - emin)
    it = 0
    while it < maxit:
        X2 = X @ X
        it += 1
        tr, tr2 = np.trace(X), np.trace(X2)
        idem = np.sqrt(abs(tr - tr2)/max(nocc, 1))
        if idem < tol:
            X = X2 if tr - nocc > 0 else 2*X - X2
            break
        X = X2 if tr > nocc else 2*X - X2 # Niklasson's choice
    return X, it, idem


def chebyshev_filter(apply, X, m, a, b, e0):
    """p_m(H) X, the Chebyshev polynomial of degree m that is bounded on
    [a, b] (the unwanted part) and grows below a; e0 a lower bound of
    the spectrum, for the scaling (Zhou, Saad, Tiago, Chelikowsky,
    J. Comput. Phys. 219, 172, Algorithm 3.2 with scaling)."""
    e = 0.5*(b - a)
    c = 0.5*(b + a)
    sigma = e/(e0 - c)
    tau = 2.0/sigma
    Y = (apply(X) - c*X)*(sigma/e)
    for _ in range(2, m + 1):
        sigma2 = 1.0/(tau - sigma)
        Ynew = (apply(Y) - c*Y)*(2.0*sigma2/e) - (sigma*sigma2)*X
        X, Y, sigma = Y, Ynew, sigma2
    return Y


def chfsi(H, apply, nk, guard, m, emax, tol=1e-10, maxit=50, start=None):
    """Chebyshev-filtered subspace iteration for the lowest nk states
    of H with nk + guard vectors and a filter of degree m on
    [the highest Ritz value of the block, emax]. Returns the Ritz values,
    vectors, the number of filter steps (applies of H to the block of
    vectors), the number of outer iterations and the largest residual of
    the nk wanted pairs over the spread of H. The start is the
    nk + guard product states of lowest diagonal energy."""
    d = H.shape[0]
    p = min(nk + guard, d)
    if start is None:
        X = np.zeros((d, p))
        X[np.argsort(np.diag(H))[:p], np.arange(p)] = 1.0
    else:
        X = start
    spread = emax - np.min(np.diag(H))
    # Rayleigh-Ritz on the start
    X, _ = np.linalg.qr(X)
    HX = apply(X)
    th, Z = np.linalg.eigh(X.T @ HX)
    X = X @ Z
    HX = HX @ Z
    applies = 1
    for it in range(1, maxit + 1):
        res = np.linalg.norm(HX[:, :nk] - X[:, :nk]*th[None, :nk], axis=0)
        r = float(np.max(res))/spread
        if r < tol:
            return th, X, applies, it - 1, r
        lo = th[0] - 0.01*spread
        X = chebyshev_filter(apply, X, m, th[-1], emax, lo)
        applies += m
        X, _ = np.linalg.qr(X)
        HX = apply(X)
        applies += 1
        th, Z = np.linalg.eigh(X.T @ HX)
        X = X @ Z
        HX = HX @ Z
    res = np.linalg.norm(HX[:, :nk] - X[:, :nk]*th[None, :nk], axis=0)
    return th, X, applies, maxit, float(np.max(res))/spread


def subset_eigh(H, k):
    return sla.eigh(H, subset_by_index=[0, k - 1], driver="evr",
                    overwrite_a=False, check_finite=False)


def time_blocks(blk, emit=print):
    """Per block (largest first): eigh, eigvalsh, the subset eigh of the
    nk kept states, a d x d product, and the dense and structured apply
    to 1 and 32 vectors. Returns the rows and the eigenvectors."""
    rows, U = [], {}
    for lab, (S, H, nk) in sorted(blk.items(), key=lambda x: -x[1][1].shape[0]):
        d = H.shape[0]
        err_struct = float(np.max(np.abs(S.dense() - H)))
        t_eigh, (e, V) = best(lambda: np.linalg.eigh(H), 2)
        U[lab] = V
        t_vals, _ = best(lambda: np.linalg.eigvalsh(H), 2)
        t_sub, sub_err = None, None
        if nk > 0:
            t_sub, (es, Vs) = best(lambda: subset_eigh(H, nk), 2)
            sub_err = float(np.max(np.abs(es - e[:nk])))
        t_dd, _ = best(lambda: H @ H, 2)
        tri = time_tridiagonal(H, nk, e, V) if TRIDIAGONAL else {}
        X = np.random.default_rng(0).standard_normal((d, 32))
        t_dense32, Y1 = best(lambda: H @ X, 3)
        t_str32, Y2 = best(lambda: S.apply(X), 3)
        X1 = X[:, :1].copy()
        t_dense1, _ = best(lambda: H @ X1, 3)
        t_str1, _ = best(lambda: S.apply(X1), 3)
        row = dict(label=[int(x) for x in lab], d=d, nk=int(nk),
                   nnz_over_d2=S.nnz()/float(d*d), struct_err=err_struct,
                   apply_err=float(np.max(np.abs(Y1 - Y2))),
                   eigh=t_eigh, eigvalsh=t_vals, subset=t_sub,
                   subset_err=sub_err, gemm_dd=t_dd, dense32=t_dense32,
                   struct32=t_str32, dense1=t_dense1, struct1=t_str1,
                   spread=float(e[-1] - e[0]),
                   gap=(float(e[nk] - e[nk - 1]) if 0 < nk < d else None),
                   **tri)
        rows.append(row)
        emit(row)
    return rows, U


def time_solvers(blk, nbig, degrees, tol, guard_frac, emit=print):
    """SP2 and ChFSI (structured and dense apply) to the kept states of
    the nbig largest blocks that keep any."""
    big = [lab for lab, (S, H, k) in sorted(blk.items(),
                                            key=lambda x: -x[1][1].shape[0])
           if k > 0][:nbig]
    out = []
    for lab in big:
        S, H, k = blk[lab]
        e = np.linalg.eigvalsh(H)
        d = H.shape[0]
        t0 = time.perf_counter()
        P, it, idem = sp2(H, k, e[0], e[-1])
        t_sp2 = time.perf_counter() - t0
        t0 = time.perf_counter()
        Q, _ = np.linalg.qr(P @ np.random.default_rng(1).standard_normal((d, k)))
        th, Z = np.linalg.eigh(Q.T @ (H @ Q))
        t_rr = time.perf_counter() - t0
        row = dict(stage="solver", label=[int(x) for x in lab], d=d, nk=int(k),
                   gap_over_spread=(float((e[k] - e[k - 1])/(e[-1] - e[0]))
                                    if k < d else None),
                   sp2_iterations=it, sp2_time=t_sp2, sp2_idem=idem,
                   sp2_rr_time=t_rr,
                   sp2_energy_err=float(np.max(np.abs(th - e[:k]))
                                        /(e[-1] - e[0])))
        g = max(8, int(guard_frac*k))
        for m in degrees:
            for kind, app in (("struct", S.apply), ("dense", lambda X: H @ X)):
                t0 = time.perf_counter()
                th, X, napp, nit, res = chfsi(H, app, k, g, m, e[-1], tol=tol)
                tt = time.perf_counter() - t0
                row["chfsi_m%d_%s" % (m, kind)] = dict(
                    time=tt, applies=napp, iterations=nit, residual=res,
                    energy_err=float(np.max(np.abs(th[:k] - e[:k]))
                                     /(e[-1] - e[0])), guard=g)
        out.append(row)
        emit(row)
    return out


def carry_t0(blocks, comps, U, nk, shift):
    """_carry restricted to what the lean store keeps at T = 0: of
    U[lo]^T M U[li] only the kept rows (kept-kept and kept-discarded)
    and the discarded-kept block, never the discarded-discarded one.
    Returns {(lo, li): (KK and KD rows, DK)}; equal to the slices of
    nrgspectral._carry."""
    out = {}
    pos = {lab: {(l, a): (o, k) for l, a, o, k in cl}
           for lab, (cl, d) in comps.items()}
    for li, (cl, d) in comps.items():
        lo = (li[0] + shift[0], li[1] + shift[1])
        if lo not in comps:
            continue
        pieces = []
        for l, a, o, k in cl:
            lp = (l[0] + shift[0], l[1] + shift[1])
            if (lp, a) not in pos[lo] or (lp, l) not in blocks:
                continue
            o2, k2 = pos[lo][(lp, a)]
            pieces.append(((lp, l), o2, k2, o, k))
        if not pieces:
            continue
        ko, ki = nk.get(lo, 0), nk.get(li, 0)
        L = np.concatenate([U[lo][o2:o2+k2] for key, o2, k2, o, k in pieces],
                           axis=0)
        R = np.concatenate([blocks[key][:k2, :k] @ U[li][o:o+k]
                            for key, o2, k2, o, k in pieces], axis=0)
        out[(lo, li)] = (L[:, :ko].T @ R, L[:, ko:].T @ R[:, :ki])
    return out


def _ormqr(c, tau, X, trans):
    """Q X (trans "N") or Q^T X (trans "T") for the Q of dsytrd(lower=1),
    as LAPACK's dormtr does: dormqr on the reflectors below the first
    subdiagonal, acting on the rows 1: of X."""
    n = c.shape[0]
    out = np.array(X, dtype=float, order="F", copy=True)
    if n < 2 or X.shape[1] == 0:
        return out
    a = np.asfortranarray(c[1:, :n - 1])
    work = lapack.dormqr("L", trans, a, tau, out[1:], -1)[1]
    out[1:] = lapack.dormqr("L", trans, a, tau, out[1:],
                           max(1, int(work[0])))[0]
    return out


def _sytrd(H):
    """dsytrd with its optimal workspace: SciPy's default lwork = n runs
    the unblocked reduction, 1.8 times slower at d = 950."""
    lw = int(lapack.dsytrd_lwork(H.shape[0], lower=1)[0])
    c, dg, sd, tau, info = lapack.dsytrd(H, lower=1, lwork=max(1, lw))
    return c, dg, sd, tau


def tridiagonal_route(H, k, V):
    """The kept states and the discarded overlaps without the discarded
    eigenvectors: H = Q T Q^T (dsytrd), every eigenpair of T (dstevd),
    the kept vectors U_K = Q Z_K, and Z_D^T (Q^T V), the
    overlaps of the discarded eigenstates with the columns of V (the
    vectors X^dag U_K of the operator). Returns (all eigenvalues, U_K,
    the overlaps)."""
    c, dg, sd, tau = _sytrd(H)
    w, z = sla.eigh_tridiagonal(dg, sd, lapack_driver="stevd")
    UK = _ormqr(c, tau, z[:, :k], "N")
    QtV = _ormqr(c, tau, V, "T")
    return w, UK, z[:, k:].T @ QtV


def time_tridiagonal(H, k, e, U, reps=2):
    """Time tridiagonal_route against eigh on one block, with V = 2k
    random vectors (the electron and the hole vectors of a block), and
    check it: the residual of U_K and the Gram matrix of the discarded
    overlaps against those of the eigh vectors (both invariant under a
    rotation inside a degenerate level)."""
    d = H.shape[0]
    V = np.random.default_rng(2).standard_normal((d, max(1, 2*k)))
    t, (w, UK, DV) = best(lambda: tridiagonal_route(H, k, V), reps)
    res = float(np.max(np.abs(H @ UK - UK*w[None, :k]), initial=0.0))
    ref = U[:, k:].T @ V
    gram = float(np.max(np.abs(DV.T @ DV - ref.T @ ref), initial=0.0)
                 /max(1e-300, float(np.max(np.abs(ref.T @ ref)))))
    # the stages one by one
    c, dg, sd, tau = _sytrd(H)
    ee = np.zeros(d)
    ee[:d - 1] = sd
    t_trd, _ = best(lambda: _sytrd(H), reps)
    t_trd1, _ = best(lambda: lapack.dsytrd(H, lower=1), reps)
    t_mrrr, (_, _, z, _) = best(lambda: lapack.dstemr(
        dg, ee, 0, 0.0, 0.0, 0, 0, compute_v=1), reps)
    t_dc, _ = best(lambda: sla.eigh_tridiagonal(dg, sd,
                                                lapack_driver="stevd"), reps)
    t_bk, _ = best(lambda: _ormqr(c, tau, z[:, :k], "N"), reps)
    t_bv, QtV = best(lambda: _ormqr(c, tau, V, "T"), reps)
    t_ov, _ = best(lambda: z[:, k:].T @ QtV, reps)
    t_all, _ = best(lambda: _ormqr(c, tau, z, "N"), reps)
    return dict(tri=t, tri_eval_err=float(np.max(np.abs(w - e))),
                tri_residual=res, tri_gram_err=gram, tri_sytrd=t_trd,
                tri_sytrd_unblocked=t_trd1,
                tri_stemr=t_mrrr, tri_stedc=t_dc, tri_back_kept=t_bk,
                tri_back_V=t_bv, tri_overlap=t_ov, tri_back_all=t_all)
