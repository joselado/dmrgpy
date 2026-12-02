"""Toolkit of the conv stream: sector ED in the site basis of the MPS, dense
<-> MPS conversion, and a plain NumPy two-site / one-site sweep for the
variational correction vector with M applied from the environments of H
twice, of H, and a scalar (the split route of cv2.py).

Conventions. MPS tensors are (l, d, r). MPO tensors are (wl, out, in, wr).
The dense index of a configuration is sum_i digit_i 4^(ns-1-i), site 0 the
most significant, in the local basis (Emp, Up, Dn, UpDn) of pyitensor's
Electron site. A sector fixes the charge of the left half, the charge of
the right half (the two Wilson chains do not exchange charge), 2Sz, and
one electron on each spin site.
"""
import time

import numpy as np
import scipy.sparse as sp
import scipy.linalg as sla

T0 = time.time()


def P(*a):
    print("[%7.1fs]" % (time.time() - T0), *a, flush=True)


LAMBDA = 2.0
ETA = 0.02
QN_N = np.array([0, 1, 1, 2])
QN_S = np.array([0, 1, -1, 0])


def model(nw, backend="python", maxm=64, nsweeps=10, **kw):
    from dmrgpy import ysr
    JK = 2*0.15*ysr.lambda_factor(LAMBDA)
    fc = ysr.spin_chain_on_metal(2, nw, site=[0, 1], Js=0.3, JK=JK,
                                 Lambda=LAMBDA, order="sides",
                                 itensor_version=backend, **kw)
    fc.maxm, fc.nsweeps, fc.cutoff = maxm, nsweeps, 1e-10
    return fc


def py_sites(nw):
    """A "python" chain of the same model, only for its site set."""
    fc = model(nw, "python")
    return fc, fc._session.sites


def resolved(sites, mo):
    """[(coef, [matrix of site 0, ...])] of a MultiOperator, with the
    Jordan-Wigner strings in, from pyitensor's own term compiler."""
    from dmrgpy.pyitensor.autompo import AutoMPO
    ampo = AutoMPO.from_terms(sites, mo.to_terms())
    return [(t.coef, t.resolve(sites)) for t in ampo.terms]


# ------------------------------------------------------------------ sectors
class Sector:
    def __init__(self, ns, NL, NR, S2, spin_sites):
        self.ns, self.NL, self.NR, self.S2 = ns, NL, NR, S2
        nh = ns//2
        self.nh = nh
        idx = np.arange(4**nh, dtype=np.int64)
        dig = (idx[:, None] // 4**(nh - 1 - np.arange(nh))) % 4
        N = QN_N[dig].sum(1)
        S = QN_S[dig].sum(1)
        okL = np.ones(len(idx), bool)
        okR = np.ones(len(idx), bool)
        for sp_ in spin_sites:
            if sp_ < nh:
                okL &= QN_N[dig[:, sp_]] == 1
            else:
                okR &= QN_N[dig[:, sp_ - nh]] == 1
        okL &= N == NL
        okR &= N == NR
        self.blocks = []        # (SL, left idx, right idx, offset)
        off = 0
        g = []
        for SL in np.unique(S[okL]):
            li = idx[okL & (S == SL)]
            ri = idx[okR & (S == S2 - SL)]
            if len(li) == 0 or len(ri) == 0:
                continue
            self.blocks.append((int(SL), li, ri, off))
            off += len(li)*len(ri)
            g.append((li[:, None]*4**nh + ri[None, :]).ravel())
        self.dim = off
        self.gidx = np.concatenate(g) if g else np.zeros(0, np.int64)
        self.order = np.argsort(self.gidx)
        self.sorted = self.gidx[self.order]

    def lookup(self, g):
        pos = np.searchsorted(self.sorted, g)
        pos = np.minimum(pos, self.dim - 1)
        ok = self.sorted[pos] == g
        return self.order[pos], ok

    def digit(self, site):
        return ((self.gidx // 4**(self.ns - 1 - site)) % 4).astype(np.int8)


def sparse_op(rterms, src, dst, chunk=3e7):
    """The operator sum_k coef_k prod_i mat_ki from sector src to sector
    dst, as CSR. A target outside dst is dropped: for an operator that
    maps src into dst these cancel in the sum. Real arithmetic when every
    term is real; the COO pieces are folded into the CSR every `chunk`
    entries, to bound the memory."""
    ns = src.ns
    same = src is dst
    eye = np.eye(4)
    real = all(abs(np.imag(c)) == 0 and not np.any(np.imag(np.asarray(m)))
               for c, mats in rterms for m in mats)
    dt = float if real else complex
    digs = [src.digit(i) for i in range(ns)]
    here = np.arange(src.dim, dtype=np.int32)
    diag = np.zeros(src.dim, dt)
    acc = [None]
    rows, cols, vals, held = [], [], [], [0]

    def fold():
        if not vals:
            return
        A = sp.csr_matrix((np.concatenate(vals),
                           (np.concatenate(rows), np.concatenate(cols))),
                          shape=(dst.dim, src.dim))
        A.sum_duplicates()
        acc[0] = A if acc[0] is None else acc[0] + A
        rows.clear(), cols.clear(), vals.clear()
        held[0] = 0

    for coef, mats in rterms:
        val = None
        delta = None
        dead = False
        for site, m in enumerate(mats):
            m = np.asarray(m)
            if np.array_equal(m, eye):
                continue
            if real:
                m = np.real(m)
            d = digs[site]
            if np.count_nonzero(m - np.diag(np.diag(m))) == 0:
                f = np.diag(m).astype(dt)[d]
            else:
                nzr = np.arange(4, dtype=np.int64)
                nzv = np.zeros(4, dt)
                for c in range(4):
                    r = np.nonzero(m[:, c])[0]
                    if len(r) > 1:
                        raise ValueError("local matrix not monomial")
                    if len(r) == 1:
                        nzr[c], nzv[c] = r[0], m[r[0], c]
                f = nzv[d]
                dd = (nzr[d] - d)*4**(ns - 1 - site)
                delta = dd if delta is None else delta + dd
            val = f if val is None else val*f
            if not np.any(val):
                dead = True
                break
        if dead:
            continue
        if val is None:
            val = np.ones(src.dim, dt)
        val = val*(np.real(coef) if real else coef)
        if delta is None and same:
            diag += val
            continue
        keep = np.nonzero(val)[0]
        tgt = src.gidx[keep] + (delta[keep] if delta is not None else 0)
        pos, ok = dst.lookup(tgt)
        rows.append(pos[ok].astype(np.int32))
        cols.append(here[keep][ok])
        vals.append(val[keep][ok])
        held[0] += len(vals[-1])
        del val, delta, keep, tgt, pos, ok
        if held[0] > chunk:
            fold()
    if same:
        rows.append(here), cols.append(here), vals.append(diag)
    fold()
    A = acc[0] if acc[0] is not None else sp.csr_matrix((dst.dim, src.dim))
    A.eliminate_zeros()
    return A


# ------------------------------------------------------------ ED solvers
def lanczos_plain(H, tol=1e-10, kmax=4000, seed=0, k_levels=4):
    """The lowest eigenpair by plain Lanczos in two passes (three vectors
    in memory), stopped when the residual beta_k |s_k| of the lowest Ritz
    pair is below tol. Also returns the lowest Ritz values of the last
    tridiagonal (the excited ones are not converged to tol)."""
    rng = np.random.default_rng(seed)
    v0 = rng.standard_normal(H.shape[0])
    v0 /= np.linalg.norm(v0)
    q, qm, beta = v0.copy(), np.zeros_like(v0), 0.0
    al, be = [], []
    K = kmax
    for k in range(kmax):
        w = H @ q - beta*qm
        a = float(np.dot(q, w))
        w -= a*q
        al.append(a)
        beta = float(np.linalg.norm(w))
        be.append(beta)
        if (k + 1) % 20 == 0:
            ev, vec = sla.eigh_tridiagonal(np.array(al), np.array(be[:-1]),
                                           select="i", select_range=(0, 0))
            res = abs(beta*vec[-1, 0])
            if (k + 1) % 100 == 0:
                P("   lanczos step %d: E0 %.10f residual %.1e"
                  % (k + 1, ev[0], res))
            if res < tol:
                K = k + 1
                break
        qm, q = q, w/beta
    evs, vecs = sla.eigh_tridiagonal(np.array(al[:K]), np.array(be[:K - 1]))
    s0 = vecs[:, 0]
    g = np.zeros_like(v0)
    q, qm, beta = v0.copy(), np.zeros_like(v0), 0.0
    for k in range(K):
        g += s0[k]*q
        if k == K - 1:
            break
        w = H @ q - beta*qm - al[k]*q
        beta = be[k]
        qm, q = q, w/beta
    g /= np.linalg.norm(g)
    lev = [evs[0]]
    for e in evs[1:]:
        if e - lev[-1] > 1e-7 and len(lev) < k_levels:
            lev.append(e)
    return np.array(lev), g[:, None]


def lanczos_ground(H, k=4, tol=1e-12, seed=0):
    if H.shape[0] > 3e6:
        return lanczos_plain(H, tol=max(tol, 1e-10), seed=seed, k_levels=k)
    from scipy.sparse.linalg import eigsh
    rng = np.random.default_rng(seed)
    v0 = rng.standard_normal(H.shape[0])
    w, v = eigsh(H, k=k, which="SA", tol=tol, v0=v0,
                 ncv=(max(40, 4*k) if H.shape[0] < 3e6 else 16))
    o = np.argsort(w)
    return w[o], v[:, o]


def lanczos_resolvent(H, v0, zs, tol=1e-10, kmax=20000, check=25,
                      label=""):
    """y_z = (z - H)^-1 v0 for every z of zs, by Lanczos in two passes (no
    basis stored). Also returns the tridiagonal (alphas, betas) and the
    true relative residuals."""
    n0 = np.linalg.norm(v0)
    q = v0/n0
    qm = np.zeros_like(q)
    al, be = [], []
    beta = 0.0
    K = None
    for k in range(kmax):
        w = H @ q - beta*qm
        a = float(np.dot(q, w))
        w -= a*q
        al.append(a)
        beta = float(np.linalg.norm(w))
        be.append(beta)
        if (k + 1) % check == 0 or beta < 1e-13:
            est = 0.0
            for z in zs:
                c = _tri_solve(al, be[:-1], z)
                est = max(est, abs(beta*c[-1]))
            if est < tol or beta < 1e-13:
                K = k + 1
                break
        qm, q = q, w/beta
    if K is None:
        K = kmax
    cs = [_tri_solve(al[:K], be[:K - 1], z)*n0 for z in zs]
    cplx = any(np.iscomplexobj(c) for c in cs)
    ys = [np.zeros(len(v0), complex if cplx else float) for _ in zs]
    q = v0/n0
    qm = np.zeros_like(q)
    beta = 0.0
    for k in range(K):
        for y, c in zip(ys, cs):
            y += c[k]*q
        if k == K - 1:
            break
        w = H @ q - beta*qm - al[k]*q
        beta = be[k]
        qm, q = q, w/beta
    res = [float(np.linalg.norm(z*y - H @ y - v0)/n0) for z, y in zip(zs, ys)]
    if label:
        P("%s lanczos K=%d residuals %s" % (label, K,
                                            ["%.1e" % r for r in res]))
    return ys, (np.array(al[:K]), np.array(be[:K - 1])), res


def _tri_solve(al, be, z):
    k = len(al)
    ab = np.zeros((3, k), complex)
    ab[1] = z - np.asarray(al)
    if k > 1:
        ab[0, 1:] = -np.asarray(be[:k - 1])
        ab[2, :-1] = -np.asarray(be[:k - 1])
    e1 = np.zeros(k, complex)
    e1[0] = 1.0
    return sla.solve_banded((1, 1), ab, e1)


# ------------------------------------------------------- dense <-> MPS
def halves(As):
    """L[4^nh, r] and R[r, 4^nh] of an MPS, the two halves contracted."""
    n = len(As)
    nh = n//2
    L = As[0].reshape(As[0].shape[1], As[0].shape[2])
    for A in As[1:nh]:
        L = np.tensordot(L, A, (1, 0)).reshape(-1, A.shape[2])
    R = As[-1].reshape(As[-1].shape[0], As[-1].shape[1])
    for A in As[nh:-1][::-1]:
        R = np.tensordot(A, R, (2, 0)).reshape(A.shape[0], -1)
    return L, R


def mps_to_sector(As, sec):
    L, R = halves(As)
    out = np.zeros(sec.dim, np.result_type(L, R))
    for SL, li, ri, off in sec.blocks:
        out[off:off + len(li)*len(ri)] = (L[li] @ R[:, ri]).ravel()
    return out


def _svd(M):
    try:
        return np.linalg.svd(M, full_matrices=False)
    except np.linalg.LinAlgError:
        return sla.svd(M, full_matrices=False, lapack_driver="gesvd")


def _cut(s, chi, cutoff):
    """Number of singular values kept: at most chi, and the discarded
    weight at most cutoff of the total."""
    w = s*s
    tot = w.sum()
    if tot == 0:
        return 1, 0.0
    tail = np.concatenate([np.cumsum(w[::-1])[::-1], [0.0]])
    k = len(s)
    if cutoff > 0:
        k = int(np.argmax(tail <= cutoff*tot))
        k = max(k, 1)
    if chi is not None:
        k = min(k, chi)
    return k, float(tail[k]/tot)


def sector_to_mps(vec, sec, chi=None, cutoff=1e-14, chi_mid=None):
    """An MPS of the sector vector: the cut in the middle first, block by
    block of the charge of the left half, then the left half from the
    left end and the right half continued to the right, every cut at an
    orthogonality centre. Returns (As, list of discarded weights by bond,
    Schmidt values of the middle cut before truncation)."""
    ns, nh = sec.ns, sec.nh
    Us, Ss, Vs, rows, colsr = [], [], [], [], []
    for SL, li, ri, off in sec.blocks:
        Mb = vec[off:off + len(li)*len(ri)].reshape(len(li), len(ri))
        u, s, vh = _svd(Mb)
        Us.append(u), Ss.append(s), Vs.append(vh)
        rows.append(li), colsr.append(ri)
    sall = np.concatenate(Ss)
    order = np.argsort(-sall)
    k, disc_mid = _cut(sall[order], chi if chi_mid is None else chi_mid,
                       cutoff)
    keep = order[:k]
    blk = np.concatenate([np.full(len(s), b) for b, s in enumerate(Ss)])
    pos = np.concatenate([np.arange(len(s)) for s in Ss])
    dt = vec.dtype
    UL = np.zeros((4**nh, k), dt)
    VR = np.zeros((k, 4**nh), dt)
    for a, j in enumerate(keep):
        b, p = blk[j], pos[j]
        UL[rows[b], a] = Us[b][:, p]*Ss[b][p]
        VR[a, colsr[b]] = Vs[b][p]
    disc = [0.0]*(ns - 1)
    disc[nh - 1] = disc_mid
    As = []
    T = UL.reshape(1, -1)               # (r, rest*k)
    r = 1
    for i in range(nh - 1):
        T = T.reshape(r*4, -1)
        u, s, vh = _svd(T)
        kk, disc[i] = _cut(s, chi, cutoff)
        As.append(u[:, :kk].reshape(r, 4, kk))
        T = s[:kk, None]*vh[:kk]
        r = kk
    C = T.reshape(r*4, k)               # site nh-1, with the middle bond
    u, s, vh = _svd(C)
    kk = len(s)
    As.append(u.reshape(r, 4, kk))
    T = (s[:, None]*vh) @ VR            # (kk, 4^nh)
    r = kk
    for i in range(nh, ns - 1):
        T = T.reshape(r*4, -1)
        u, s, vh = _svd(T)
        kk, disc[i] = _cut(s, chi, cutoff)
        As.append(u[:, :kk].reshape(r, 4, kk))
        T = s[:kk, None]*vh[:kk]
        r = kk
    As.append(T.reshape(r, 4, 1))
    return As, disc, sall[order]


def midcut_schmidt(vec, sec):
    """Schmidt values of a sector vector at the middle cut, descending."""
    out = []
    for SL, li, ri, off in sec.blocks:
        Mb = vec[off:off + len(li)*len(ri)].reshape(len(li), len(ri))
        out.append(np.linalg.svd(Mb, compute_uv=False))
    return np.sort(np.concatenate(out))[::-1]


# -------------------------------------------------------------- MPS tools
def mpo_arrays(H):
    """(wl, out, in, wr) arrays of a pyitensor MPO."""
    from dmrgpy.pyitensor.tensor import commonIndex
    n = H.length()
    out = []
    for i in range(1, n + 1):
        T = H.A(i)
        s0 = next(x for x in T.inds if x.hastags("Site") and x.plev == 0)
        s1 = next(x for x in T.inds if x.hastags("Site") and x.plev == 1)
        left = commonIndex(H.A(i - 1), T) if i > 1 else None
        right = commonIndex(T, H.A(i + 1)) if i < n else None
        order = [x for x in (left, s1, s0, right) if x is not None]
        arr = np.asarray(T.transpose_to(order))
        if left is None:
            arr = arr.reshape((1,) + arr.shape)
        if right is None:
            arr = arr.reshape(arr.shape + (1,))
        out.append(np.ascontiguousarray(arr))
    return out


def realify(arrs, tol=1e-13):
    m = max(np.max(np.abs(np.imag(a))) for a in arrs)
    if m < tol:
        return [np.ascontiguousarray(np.real(a)) for a in arrs]
    return arrs


def apply_mpo(Ws, As):
    out = []
    for W, A in zip(Ws, As):
        t = np.tensordot(W, A, (2, 1))          # wl,o,wr,l,r
        t = t.transpose(0, 3, 1, 2, 4)
        out.append(t.reshape(W.shape[0]*A.shape[0], W.shape[1],
                             W.shape[3]*A.shape[2]))
    return out


def overlap(As, Bs):
    E = np.ones((1, 1))
    for A, B in zip(As, Bs):
        t = np.tensordot(E, B, (1, 0))
        E = np.tensordot(np.conj(A), t, ([0, 1], [0, 1]))
    return E[0, 0]


def right_canon(As):
    As = [a.copy() for a in As]
    for i in range(len(As) - 1, 0, -1):
        l, d, r = As[i].shape
        q, rr = np.linalg.qr(As[i].reshape(l, d*r).T)
        As[i] = q.T.reshape(-1, d, r)
        As[i - 1] = np.tensordot(As[i - 1], rr.T, (2, 0))
    return As


def compress(As, chi=None, cutoff=0.0):
    """Right-canonical copy truncated from the left, centre on the last
    site moved back to site 0 (right-canonical again). Returns (As,
    discarded weights by bond)."""
    As = right_canon(As)
    n = len(As)
    disc = [0.0]*(n - 1)
    for i in range(n - 1):
        l, d, r = As[i].shape
        u, s, vh = _svd(As[i].reshape(l*d, r))
        k, disc[i] = _cut(s, chi, cutoff)
        As[i] = u[:, :k].reshape(l, d, k)
        As[i + 1] = np.tensordot(s[:k, None]*vh[:k], As[i + 1], (1, 0))
    return right_canon(As), disc


def maxbond(As):
    return max(a.shape[2] for a in As[:-1])


def scale(As, f):
    out = [a.copy() for a in As]
    out[0] = out[0]*f
    return out


# ----------------------------------------------------------- environments
def envL_H(E, A, W, Abra=None):
    Abra = A if Abra is None else Abra
    t = np.tensordot(E, A, (2, 0))
    t = np.tensordot(t, W, ([1, 2], [0, 2]))
    return np.tensordot(np.conj(Abra), t, ([0, 1], [0, 2])).transpose(0, 2, 1)


def envR_H(E, A, W, Abra=None):
    Abra = A if Abra is None else Abra
    t = np.tensordot(A, E, (2, 2))
    t = np.tensordot(t, W, ([1, 3], [2, 3]))
    return np.tensordot(np.conj(Abra), t, ([1, 2], [3, 1])).transpose(0, 2, 1)


def envL_2(E, A, W):
    t = np.tensordot(E, A, (3, 0))
    t = np.tensordot(t, W, ([2, 3], [0, 2]))
    t = np.tensordot(t, W, ([1, 3], [0, 2]))
    return np.tensordot(np.conj(A), t, ([0, 1], [0, 3])).transpose(0, 3, 2, 1)


def envR_2(E, A, W):
    t = np.tensordot(A, E, (2, 3))
    t = np.tensordot(t, W, ([1, 4], [2, 3]))
    t = np.tensordot(t, W, ([4, 2], [2, 3]))
    return np.tensordot(np.conj(A), t, ([1, 2], [4, 1])).transpose(0, 3, 2, 1)


def envL_b(E, X, B):
    t = np.tensordot(E, B, (1, 0))
    return np.tensordot(np.conj(X), t, ([0, 1], [0, 1]))


def envR_b(E, X, B):
    t = np.tensordot(B, E, (2, 1))
    return np.tensordot(np.conj(X), t, ([1, 2], [1, 2]))


def mv2_H(EL, ER, W1, W2, th):
    t = np.tensordot(EL, th, (2, 0))
    t = np.tensordot(t, W1, ([1, 2], [0, 2]))
    t = np.tensordot(t, W2, ([4, 1], [0, 2]))
    return np.tensordot(t, ER, ([1, 4], [2, 1]))


def mv2_H2(EL, ER, W1, W2, th):
    t = np.tensordot(EL, th, (3, 0))
    t = np.tensordot(t, W1, ([2, 3], [0, 2]))
    t = np.tensordot(t, W1, ([1, 4], [0, 2]))
    t = np.tensordot(t, W2, ([3, 1], [0, 2]))
    t = np.tensordot(t, W2, ([3, 4], [0, 2]))
    return np.tensordot(t, ER, ([1, 5, 3], [3, 1, 2]))


def mv1_H(EL, ER, W, th):
    t = np.tensordot(EL, th, (2, 0))
    t = np.tensordot(t, W, ([1, 2], [0, 2]))
    return np.tensordot(t, ER, ([1, 3], [2, 1]))


def mv1_H2(EL, ER, W, th):
    t = np.tensordot(EL, th, (3, 0))
    t = np.tensordot(t, W, ([2, 3], [0, 2]))
    t = np.tensordot(t, W, ([1, 3], [0, 2]))
    return np.tensordot(t, ER, ([1, 4, 2], [3, 1, 2]))


def expect_H(Ws, As, Bs=None):
    """<A|H|B> (B = A by default)."""
    Bs = As if Bs is None else Bs
    E = np.ones((1, 1, 1))
    for A, B, W in zip(As, Bs, Ws):
        E = envL_H(E, B, W, Abra=A)
    return E[0, 0, 0]


def expect_H2(Ws, As):
    E = np.ones((1, 1, 1, 1))
    for A, W in zip(As, Ws):
        E = envL_2(E, A, W)
    return E[0, 0, 0, 0]


# ------------------------------------------------------------ local solves
def cg(matvec, rhs, x0, tol=1e-10, maxiter=200, stats=None):
    """ddmrg._local_solve with counters."""
    x = x0
    r = rhs - matvec(x)
    p = r
    rs = np.vdot(r, r).real
    bn = np.vdot(rhs, rhs).real**0.5
    if bn == 0.0:
        return np.zeros_like(rhs)
    it, conv = 0, False
    for _ in range(maxiter):
        if rs**0.5 <= tol*bn:
            conv = True
            break
        Ap = matvec(p)
        denom = np.vdot(p, Ap).real
        if denom == 0.0:
            break
        alpha = rs/denom
        x = x + alpha*p
        r = r - alpha*Ap
        rs_new = np.vdot(r, r).real
        p = r + (rs_new/rs)*p
        rs = rs_new
        it += 1
    if not conv and rs**0.5 <= tol*bn:
        conv = True
    if stats is not None:
        stats["solves"] += 1
        stats["matvecs"] += it + 1
        stats["capped"] += (not conv)
        stats["maxres"] = max(stats["maxres"], rs**0.5/bn)
    return x


def dense_matrix(matvec, shape, dtype):
    D = int(np.prod(shape))
    M = np.zeros((D, D), dtype)
    e = np.zeros(D, dtype)
    for k in range(D):
        e[k] = 1.0
        M[:, k] = matvec(e.reshape(shape)).ravel()
        e[k] = 0.0
    return M


def local_solve(matvec, rhs, x0, solver, stats, tol=1e-10, maxiter=200,
                dense_max=1300):
    shape = rhs.shape
    D = rhs.size
    if solver == "exact" and D <= dense_max:
        M = dense_matrix(matvec, shape, np.result_type(rhs, x0))
        M = 0.5*(M + M.conj().T)
        try:
            sol = sla.solve(M, rhs.ravel(), assume_a="pos")
        except Exception:
            sol = np.linalg.lstsq(M, rhs.ravel(), rcond=None)[0]
        stats["solves"] += 1
        return sol.reshape(shape)
    if solver == "exact":
        return cg(matvec, rhs, x0, 1e-12, 20000, stats)
    return cg(matvec, rhs, x0, tol, maxiter, stats)


# ------------------------------------------------------------------ sweeps
class CV:
    """W(x) = <x|H^2|x> - 2c<x|H|x> + (c^2+eta^2)<x|x> - 2Re<b|x> on MPS.
    x is kept with its centre on one site; b is any MPS."""

    def __init__(self, Ws, b, c, eta=ETA):
        self.Ws, self.b, self.c, self.eta = Ws, b, c, eta
        self.a0 = c*c + eta*eta
        self.n = len(Ws)
        self.stats = self._zero()
        self.log = []

    @staticmethod
    def _zero():
        return dict(solves=0, matvecs=0, capped=0, maxres=0.0)

    def start(self, x0):
        """x0 right-canonical with its centre on site 0."""
        self.x = right_canon(x0)
        n = self.n
        self.RH = {n: np.ones((1, 1, 1))}
        self.R2 = {n: np.ones((1, 1, 1, 1))}
        self.Rb = {n: np.ones((1, 1))}
        for i in range(n - 1, 0, -1):
            self._right(i)
        self.LH = {0: np.ones((1, 1, 1))}
        self.L2 = {0: np.ones((1, 1, 1, 1))}
        self.Lb = {0: np.ones((1, 1))}

    def _right(self, i):
        A, W = self.x[i], self.Ws[i]
        self.RH[i] = envR_H(self.RH[i + 1], A, W)
        self.R2[i] = envR_2(self.R2[i + 1], A, W)
        self.Rb[i] = envR_b(self.Rb[i + 1], A, self.b[i])

    def _left(self, i):
        A, W = self.x[i], self.Ws[i]
        self.LH[i + 1] = envL_H(self.LH[i], A, W)
        self.L2[i + 1] = envL_2(self.L2[i], A, W)
        self.Lb[i + 1] = envL_b(self.Lb[i], A, self.b[i])

    def ops2(self, i):
        Ws, c, a0 = self.Ws, self.c, self.a0
        LH, RH, L2, R2 = self.LH[i], self.RH[i + 2], self.L2[i], self.R2[i + 2]

        def H(v):
            return mv2_H(LH, RH, Ws[i], Ws[i + 1], v)

        def M(v):
            return (mv2_H2(L2, R2, Ws[i], Ws[i + 1], v) - 2.0*c*H(v) + a0*v)
        t = np.tensordot(self.Lb[i], self.b[i], (1, 0))
        t = np.tensordot(t, self.b[i + 1], (2, 0))
        rhs = np.tensordot(t, self.Rb[i + 2], (3, 1))
        return M, H, rhs

    def ops1(self, i):
        Ws, c, a0 = self.Ws, self.c, self.a0
        LH, RH, L2, R2 = self.LH[i], self.RH[i + 1], self.L2[i], self.R2[i + 1]

        def H(v):
            return mv1_H(LH, RH, Ws[i], v)

        def M(v):
            return mv1_H2(L2, R2, Ws[i], v) - 2.0*c*H(v) + a0*v
        t = np.tensordot(self.Lb[i], self.b[i], (1, 0))
        rhs = np.tensordot(t, self.Rb[i + 1], (2, 1))
        return M, H, rhs

    def dense2(self, i):
        Ws, c, a0 = self.Ws, self.c, self.a0
        LH, RH, L2, R2 = self.LH[i], self.RH[i + 2], self.L2[i], self.R2[i + 2]
        W1, W2 = Ws[i], Ws[i + 1]
        Hm = np.einsum("awk,wosv,vptx,bxl->aopbkstl", LH, W1, W2, RH,
                       optimize=True)
        X = np.einsum("auwk,wmsx->aumksx", L2, W1, optimize=True)
        Y = np.einsum("aumksx,uomy->aoyksx", X, W1, optimize=True)
        X = np.einsum("aoyksx,xntz->aoyksntz", Y, W2, optimize=True)
        Y = np.einsum("aoyksntz,ypnq->aopqkstz", X, W2, optimize=True)
        M2 = np.einsum("aopqkstz,bqzl->aopbkstl", Y, R2, optimize=True)
        D = int(np.prod(M2.shape[:4]))
        return (M2.reshape(D, D) - 2.0*c*Hm.reshape(D, D)
                + a0*np.eye(D))

    def dense1(self, i):
        Ws, c, a0 = self.Ws, self.c, self.a0
        LH, RH, L2, R2 = self.LH[i], self.RH[i + 1], self.L2[i], self.R2[i + 1]
        W = Ws[i]
        Hm = np.einsum("awk,wosv,bvl->aobksl", LH, W, RH, optimize=True)
        X = np.einsum("auwk,wmsx->aumksx", L2, W, optimize=True)
        Y = np.einsum("aumksx,uomy->aoyksx", X, W, optimize=True)
        M2 = np.einsum("aoyksx,byxl->aobksl", Y, R2, optimize=True)
        D = int(np.prod(M2.shape[:3]))
        return (M2.reshape(D, D) - 2.0*c*Hm.reshape(D, D)
                + a0*np.eye(D))

    def solve(self, i, sites, M, rhs, x0, solver, tol, maxiter,
              dense_max=4200):
        if solver == "exact" and rhs.size <= dense_max:
            Mm = self.dense2(i) if sites == 2 else self.dense1(i)
            Mm = 0.5*(Mm + Mm.conj().T)
            self.stats["solves"] += 1
            try:
                sol = sla.solve(Mm, rhs.ravel(), assume_a="pos")
            except Exception:
                sol = np.linalg.lstsq(Mm, rhs.ravel(), rcond=None)[0]
            return sol.reshape(rhs.shape)
        if solver == "exact":
            return cg(M, rhs, x0, 1e-12, 20000, self.stats)
        return cg(M, rhs, x0, tol, maxiter, self.stats)

    @staticmethod
    def Wloc(M, rhs, th):
        return float(np.vdot(th, M(th)).real - 2*np.vdot(rhs, th).real)

    def _split(self, th, chi, cutoff, direction, M, H, rhs, mix=None,
               noise=0.0, i=None):
        """Truncate the two-site tensor. mix: dict of weights for the
        extra targets "b" (P[b]) and "hx" ((H_eff - c) theta), mixed into
        the reduced density matrix of the side that is kept. noise: White's
        correction with the environment of H."""
        l, d1, d2, r = th.shape
        if not mix and noise == 0.0:
            u, s, vh = _svd(th.reshape(l*d1, d2*r))
            k, disc = _cut(s, chi, cutoff)
            if direction == "right":
                return (u[:, :k].reshape(l, d1, k),
                        (s[:k, None]*vh[:k]).reshape(k, d2, r), disc)
            return ((u[:, :k]*s[:k]).reshape(l, d1, k),
                    vh[:k].reshape(k, d2, r), disc)
        targets = [(1.0, th)]
        nx = np.linalg.norm(th)
        if mix:
            if mix.get("b", 0):
                targets.append((mix["b"], rhs*(nx/max(np.linalg.norm(rhs),
                                                       1e-300))))
            if mix.get("hx", 0):
                hx = H(th) - self.c*th
                targets.append((mix["hx"], hx*(nx/max(np.linalg.norm(hx),
                                                       1e-300))))
        if direction == "right":
            rho = sum(w*(t.reshape(l*d1, -1) @ t.reshape(l*d1, -1).conj().T)
                      for w, t in targets)
            if noise:
                t = np.tensordot(self.LH[i], th, (2, 0))
                t = np.tensordot(t, self.Ws[i], ([1, 2], [0, 2]))
                t = t.transpose(0, 3, 4, 1, 2).reshape(l*d1, -1)
                rr = t @ t.conj().T
                rho = rho + noise*rr*(np.trace(rho).real/np.trace(rr).real)
            w, v = np.linalg.eigh(rho)
            o = np.argsort(-w)
            k = min(chi, len(w))
            U = v[:, o[:k]]
            rest = U.conj().T @ th.reshape(l*d1, d2*r)
            disc = 1.0 - np.linalg.norm(rest)**2/nx**2
            return U.reshape(l, d1, k), rest.reshape(k, d2, r), disc
        rho = sum(w*(t.reshape(-1, d2*r).T @ t.reshape(-1, d2*r).conj())
                  for w, t in targets)
        if noise:
            t = np.tensordot(th, self.RH[i + 2], (3, 2))
            t = np.tensordot(t, self.Ws[i + 1], ([2, 4], [2, 3]))
            t = t.transpose(0, 1, 3, 4, 2).reshape(-1, d2*r)
            rr = t.T @ t.conj()
            rho = rho + noise*rr*(np.trace(rho).real/np.trace(rr).real)
        w, v = np.linalg.eigh(rho)
        o = np.argsort(-w)
        k = min(chi, len(w))
        V = v[:, o[:k]]                      # (d2*r, k)
        rest = th.reshape(l*d1, d2*r) @ V.conj()
        disc = 1.0 - np.linalg.norm(rest)**2/nx**2
        return rest.reshape(l, d1, k), V.T.reshape(k, d2, r), disc

    def sweep2(self, chi, cutoff=1e-10, solver="cg", tol=1e-10, maxiter=200,
               mix=None, noise=0.0):
        """One sweep (right then left) of two-site updates. Returns a dict
        with W after the sweep (of the truncated state), the sum over the
        bonds of the W lost by each truncation, and the largest discarded
        weight."""
        n = self.n
        self.stats = self._zero()
        lossW, maxdisc, sumdisc, Wend = 0.0, 0.0, 0.0, None
        seq = [(i, "right") for i in range(n - 1)] + \
              [(i, "left") for i in range(n - 2, -1, -1)]
        for i, direction in seq:
            M, H, rhs = self.ops2(i)
            th0 = np.tensordot(self.x[i], self.x[i + 1], (2, 0))
            th = self.solve(i, 2, M, rhs, th0, solver, tol, maxiter)
            Wsol = self.Wloc(M, rhs, th)
            A, B, disc = self._split(th, chi, cutoff, direction, M, H, rhs,
                                     mix, noise, i)
            tht = np.tensordot(A, B, (2, 0))
            Wtr = self.Wloc(M, rhs, tht)
            lossW += Wtr - Wsol
            maxdisc = max(maxdisc, disc)
            sumdisc += disc
            self.x[i], self.x[i + 1] = A, B
            if direction == "right":
                self._left(i)
            else:
                self._right(i + 1)
            Wend = Wtr
        out = dict(W=Wend, lossW=lossW, maxdisc=maxdisc, sumdisc=sumdisc,
                   chi=maxbond(self.x), **self.stats)
        self.log.append(out)
        return out

    def sweep1(self, solver="cg", tol=1e-10, maxiter=200):
        """One sweep of one-site updates at fixed bonds: W never rises.
        The centre must be on site 0, and is there again on exit."""
        n = self.n
        self.stats = self._zero()
        W = None
        for i in range(n - 1):
            M, H, rhs = self.ops1(i)
            th = self.solve(i, 1, M, rhs, self.x[i], solver, tol, maxiter)
            l, d, r = th.shape
            q, rr = np.linalg.qr(th.reshape(l*d, r))
            self.x[i] = q.reshape(l, d, -1)
            self.x[i + 1] = np.tensordot(rr, self.x[i + 1], (1, 0))
            self._left(i)
        for i in range(n - 1, 0, -1):
            M, H, rhs = self.ops1(i)
            th = self.solve(i, 1, M, rhs, self.x[i], solver, tol, maxiter)
            W = self.Wloc(M, rhs, th)
            l, d, r = th.shape
            q, rr = np.linalg.qr(th.reshape(l, d*r).T)
            self.x[i] = q.T.reshape(-1, d, r)
            self.x[i - 1] = np.tensordot(self.x[i - 1], rr.T, (2, 0))
            self._right(i)
        out = dict(W=W, chi=maxbond(self.x), **self.stats)
        self.log.append(out)
        return out

    def W(self):
        """The functional of the current x, from full contractions."""
        x = self.x
        q = (expect_H2(self.Ws, x).real - 2*self.c*expect_H(self.Ws, x).real
             + self.a0*overlap(x, x).real)
        return float(q - 2*overlap(self.b, x).real)

    def weight(self, W=None):
        W = self.W() if W is None else W
        return -W/(np.pi*self.eta)


# ------------------------------------------------- Galerkin (linear solve)
def gmres(matvec, rhs, x0, tol=1e-8, maxiter=400, stats=None):
    """Full GMRES (no restart) on flat complex vectors, modified
    Gram-Schmidt, stops at ||rhs - A x|| <= tol ||rhs||."""
    shape = rhs.shape
    bn = np.linalg.norm(rhs)
    if bn == 0:
        return np.zeros_like(rhs)
    r = (rhs - matvec(x0)).ravel()
    beta = np.linalg.norm(r)
    if beta <= tol*bn:
        if stats is not None:
            stats["solves"] += 1
        return x0
    V = [r/beta]
    Hh = np.zeros((maxiter + 1, maxiter), complex)
    k_used, res = 0, beta
    for k in range(maxiter):
        w = matvec(V[k].reshape(shape)).ravel()
        for j in range(k + 1):
            h = np.vdot(V[j], w)
            Hh[j, k] = h
            w = w - h*V[j]
        hn = np.linalg.norm(w)
        Hh[k + 1, k] = hn
        k_used = k + 1
        if (k + 1) % 5 == 0 or hn == 0 or k == maxiter - 1:
            e1 = np.zeros(k_used + 1, complex)
            e1[0] = beta
            yv, *_ = np.linalg.lstsq(Hh[:k_used + 1, :k_used], e1, rcond=None)
            res = np.linalg.norm(Hh[:k_used + 1, :k_used] @ yv - e1)
            if res <= tol*bn or hn == 0:
                break
        V.append(w/hn)
    upd = sum(V[j]*yv[j] for j in range(k_used))
    if stats is not None:
        stats["solves"] += 1
        stats["matvecs"] += k_used + 1
        stats["capped"] += int(res > tol*bn)
        stats["maxres"] = max(stats["maxres"], res/bn)
    return x0 + upd.reshape(shape)


def lanczos_fom(Hmv, z, rhs, x0, tol=1e-8, maxiter=3000, check=10,
                stats=None):
    """(z - H) x = rhs for a Hermitian H given by its matvec, by Lanczos on
    the residual of x0 and the Galerkin solution in the Krylov space, in
    two passes (no basis stored, no orthogonalization). Stops when the
    residual |beta_k c_k| is below tol ||rhs||. Im z != 0 keeps every
    projected system regular."""
    bn = np.linalg.norm(rhs)
    if bn == 0:
        return np.zeros_like(rhs)
    r0 = rhs - (z*x0 - Hmv(x0)) if x0 is not None else rhs
    n0 = np.linalg.norm(r0)
    if n0 <= tol*bn:
        if stats is not None:
            stats["solves"] += 1
        return x0
    q = r0/n0
    qm = np.zeros_like(q)
    al, be = [], []
    beta, K, est = 0.0, None, np.inf
    for k in range(maxiter):
        w = Hmv(q) - beta*qm
        a = float(np.vdot(q, w).real)
        w = w - a*q
        al.append(a)
        beta = float(np.linalg.norm(w))
        be.append(beta)
        if (k + 1) % check == 0 or beta < 1e-13*abs(z):
            cvec = _tri_solve(al, be[:-1], z)
            est = abs(beta*cvec[-1])*n0
            if est <= tol*bn or beta < 1e-13*abs(z):
                K = k + 1
                break
        qm, q = q, w/beta
    if K is None:
        K = maxiter
        cvec = _tri_solve(al, be[:K - 1], z)
        est = abs(be[K - 1]*cvec[-1])*n0
    cvec = cvec*n0
    upd = np.zeros(rhs.shape, complex)
    q = r0/n0
    qm = np.zeros_like(q)
    beta = 0.0
    for k in range(K):
        upd = upd + cvec[k]*q
        if k == K - 1:
            break
        w = Hmv(q) - beta*qm - al[k]*q
        beta = be[k]
        qm, q = q, w/beta
    if stats is not None:
        stats["solves"] += 1
        stats["matvecs"] += 2*K
        stats["capped"] += int(est > tol*bn)
        stats["maxres"] = max(stats["maxres"], est/bn)
    return upd if x0 is None else x0 + upd


class GK:
    """(c + i eta - H) y = B|gs> by Galerkin sweeps on an MPS y, the local
    operator from the environments of H alone. The weight is
    -Im<B gs|y>/pi. basis="real" keeps every tensor but the centre real,
    by truncating with the sum of the reduced density matrices of Re y
    and Im y (the two targets of Jeckelmann's DDMRG that carry the
    correction vector); basis="complex" is the plain SVD of y."""

    def __init__(self, Ws, Bgs, c, eta=ETA, basis="complex"):
        self.Ws, self.b, self.c, self.eta = Ws, Bgs, c, eta
        self.z = c + 1j*eta
        self.n = len(Ws)
        self.basis = basis
        self.stats = CV._zero()
        self.log = []

    def start(self, y0):
        self.x = right_canon(y0)
        n = self.n
        self.RH = {n: np.ones((1, 1, 1))}
        self.Rb = {n: np.ones((1, 1))}
        for i in range(n - 1, 0, -1):
            self._right(i)
        self.LH = {0: np.ones((1, 1, 1))}
        self.Lb = {0: np.ones((1, 1))}

    def _right(self, i):
        self.RH[i] = envR_H(self.RH[i + 1], self.x[i], self.Ws[i])
        self.Rb[i] = envR_b(self.Rb[i + 1], self.x[i], self.b[i])

    def _left(self, i):
        self.LH[i + 1] = envL_H(self.LH[i], self.x[i], self.Ws[i])
        self.Lb[i + 1] = envL_b(self.Lb[i], self.x[i], self.b[i])

    def ops2(self, i):
        Ws, z = self.Ws, self.z
        LH, RH = self.LH[i], self.RH[i + 2]

        def H(v):
            return mv2_H(LH, RH, Ws[i], Ws[i + 1], v)

        def A(v):
            return z*v - H(v)
        t = np.tensordot(self.Lb[i], self.b[i], (1, 0))
        t = np.tensordot(t, self.b[i + 1], (2, 0))
        rhs = np.tensordot(t, self.Rb[i + 2], (3, 1))
        return A, H, rhs

    def ops1(self, i):
        Ws, z = self.Ws, self.z
        LH, RH = self.LH[i], self.RH[i + 1]

        def H(v):
            return mv1_H(LH, RH, Ws[i], v)

        def A(v):
            return z*v - H(v)
        t = np.tensordot(self.Lb[i], self.b[i], (1, 0))
        rhs = np.tensordot(t, self.Rb[i + 1], (2, 1))
        return A, H, rhs

    def solve(self, i, sites, A, rhs, x0, solver, tol, maxiter,
              dense_max=4200):
        if solver == "exact" and rhs.size <= dense_max:
            if sites == 2:
                Hm = np.einsum("awk,wosv,vptx,bxl->aopbkstl", self.LH[i],
                               self.Ws[i], self.Ws[i + 1], self.RH[i + 2],
                               optimize=True)
            else:
                Hm = np.einsum("awk,wosv,bvl->aobksl", self.LH[i],
                               self.Ws[i], self.RH[i + 1], optimize=True)
            D = rhs.size
            self.stats["solves"] += 1
            return np.linalg.solve(self.z*np.eye(D) - Hm.reshape(D, D),
                                   rhs.ravel().astype(complex)).reshape(rhs.shape)
        if solver == "exact":
            return gmres(A, rhs, x0.astype(complex), 1e-12, 3000, self.stats)
        if solver == "gmres":
            return gmres(A, rhs, x0.astype(complex), tol, maxiter, self.stats)
        Hmv = self._H2 if sites == 2 else self._H1
        self._i = i
        return lanczos_fom(Hmv, self.z, rhs, x0, tol, maxiter,
                           stats=self.stats)

    def _H2(self, v):
        i = self._i
        return mv2_H(self.LH[i], self.RH[i + 2], self.Ws[i], self.Ws[i + 1], v)

    def _H1(self, v):
        i = self._i
        return mv1_H(self.LH[i], self.RH[i + 1], self.Ws[i], v)

    def _split(self, th, chi, cutoff, direction):
        l, d1, d2, r = th.shape
        m = th.reshape(l*d1, d2*r)
        if self.basis == "complex":
            u, s, vh = _svd(m)
            k, disc = _cut(s, chi, cutoff)
            if direction == "right":
                return (u[:, :k].reshape(l, d1, k),
                        (s[:k, None]*vh[:k]).reshape(k, d2, r), disc)
            return ((u[:, :k]*s[:k]).reshape(l, d1, k),
                    vh[:k].reshape(k, d2, r), disc)
        R, I = m.real, m.imag
        if self.basis == "imag":        # the basis follows x = Im y alone
            R = np.zeros_like(I)
        if direction == "right":
            w, v = np.linalg.eigh(R @ R.T + I @ I.T)
            o = np.argsort(-w)
            w = np.maximum(w[o], 0)
            k, disc = _cut(np.sqrt(w), chi, cutoff)
            U = v[:, o[:k]]
            return U.reshape(l, d1, k), (U.T @ m).reshape(k, d2, r), disc
        w, v = np.linalg.eigh(R.T @ R + I.T @ I)
        o = np.argsort(-w)
        w = np.maximum(w[o], 0)
        k, disc = _cut(np.sqrt(w), chi, cutoff)
        V = v[:, o[:k]]
        return (m @ V).reshape(l, d1, k), V.T.reshape(k, d2, r), disc

    def sweep2(self, chi, cutoff=1e-10, solver="lanczos", tol=1e-8,
               maxiter=3000):
        n = self.n
        self.stats = CV._zero()
        maxdisc, sumdisc, est, dtr = 0.0, 0.0, None, 0.0
        seq = [(i, "right") for i in range(n - 1)] + \
              [(i, "left") for i in range(n - 2, -1, -1)]
        for i, direction in seq:
            A, H, rhs = self.ops2(i)
            th0 = np.tensordot(self.x[i], self.x[i + 1], (2, 0))
            th = self.solve(i, 2, A, rhs, th0, solver, tol, maxiter)
            a, bb, disc = self._split(th, chi, cutoff, direction)
            tht = np.tensordot(a, bb, (2, 0))
            e_sol = -np.vdot(rhs, th).imag/np.pi
            est = -np.vdot(rhs, tht).imag/np.pi
            dtr = max(dtr, abs(est - e_sol))
            maxdisc = max(maxdisc, disc)
            sumdisc += disc
            self.x[i], self.x[i + 1] = a, bb
            if direction == "right":
                self._left(i)
            else:
                self._right(i + 1)
        out = dict(A=est, maxdisc=maxdisc, sumdisc=sumdisc, dtrunc=dtr,
                   chi=maxbond(self.x), **self.stats)
        self.log.append(out)
        return out

    def sweep1(self, solver="gmres", tol=1e-8, maxiter=400):
        n = self.n
        self.stats = CV._zero()
        est = None
        real = self.basis == "real"
        for i in range(n - 1):
            A, H, rhs = self.ops1(i)
            th = self.solve(i, 1, A, rhs, self.x[i], solver, tol, maxiter)
            l, d, r = th.shape
            m = th.reshape(l*d, r)
            if real:
                q, _ = np.linalg.qr(np.concatenate([m.real, m.imag], axis=1))
                q = q[:, :min(q.shape[1], r)] if q.shape[1] > r else q
                # the r leading directions of span(Re, Im), by weight
                w, v = np.linalg.eigh(m.real @ m.real.T + m.imag @ m.imag.T)
                q = v[:, np.argsort(-w)[:r]]
                rr = q.T @ m
            else:
                q, rr = np.linalg.qr(m)
            self.x[i] = q.reshape(l, d, -1)
            self.x[i + 1] = np.tensordot(rr, self.x[i + 1], (1, 0))
            self._left(i)
        for i in range(n - 1, 0, -1):
            A, H, rhs = self.ops1(i)
            th = self.solve(i, 1, A, rhs, self.x[i], solver, tol, maxiter)
            est = -np.vdot(rhs, th).imag/np.pi
            l, d, r = th.shape
            m = th.reshape(l, d*r)
            if real:
                w, v = np.linalg.eigh(m.real.T @ m.real + m.imag.T @ m.imag)
                q = v[:, np.argsort(-w)[:l]]            # (d*r, l)
                rr = m @ q
                self.x[i] = q.T.reshape(-1, d, r)
                self.x[i - 1] = np.tensordot(self.x[i - 1], rr, (2, 0))
            else:
                q, rr = np.linalg.qr(m.T)
                self.x[i] = q.T.reshape(-1, d, r)
                self.x[i - 1] = np.tensordot(self.x[i - 1], rr.T, (2, 0))
            self._right(i)
        out = dict(A=est, chi=maxbond(self.x), **self.stats)
        self.log.append(out)
        return out

    def weight(self):
        return float(-overlap(self.b, self.x).imag/np.pi)

    def weight2(self):
        """The stationary estimator -Im[2 b^T y - y^T (z - H) y]/pi, for a
        real H and a real B|gs> (transposes, no conjugation). Its error is
        quadratic in the error of y; its difference to weight() is
        Im[y^T r]/pi, r the residual: the dual-weighted residual of
        weight() with y itself as the adjoint solution."""
        y = self.x
        yc = [np.conj(a) for a in y]
        J = (2*overlap(self.b, y) - self.z*overlap(yc, y)
             + expect_H(self.Ws, yc, y))
        return float(-J.imag/np.pi)
