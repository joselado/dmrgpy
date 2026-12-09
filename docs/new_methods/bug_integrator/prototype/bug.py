"""Augmented (first order) and midpoint (second order) BUG integrators for
an MPS, on plain NumPy arrays, following Kapas et al. arXiv:2609.12848
Sec. II B and II C (core on an inner bond, left and right bases updated
independently, Galerkin step of the core, truncation). Prototype only.

Conventions: an MPS is (As, C, Bs, n): As[0..n-1] left-canonical arrays
(Dl, d, Dr), C the core matrix on bond n, Bs[0..N-n-1] right-canonical
arrays for sites n..N-1. An MPO is a list of (wl, d_out, d_in, wr) arrays.
A step applies exp(h G) with G the generator (G = -iH for real time).
"""
import numpy as np

RANK_TOL = 1e-13   # relative singular value kept in a basis augmentation
COUNT = {"matvec": 0}


# ---------- environments and local actions ----------
def left_env(L, bra, W, ket):
    # L[a,w,b] (a bra bond, b ket bond), bra/ket (a,s,c), W[w,t,s,v]
    # -> L'[c,v,d]
    X = np.tensordot(L, ket, axes=([2], [0]))           # a,w,s,d
    X = np.tensordot(X, W, axes=([1, 2], [0, 2]))       # a,d,t,v
    X = np.tensordot(bra.conj(), X, axes=([0, 1], [0, 2]))  # c,d,v
    return X.transpose(0, 2, 1)


def right_env(R, bra, W, ket):
    # R[a,v,b] (a bra right bond), bra/ket (c,s,a) -> R'[c,w,d]
    X = np.tensordot(ket, R, axes=([2], [2]))           # d,s,a,v
    X = np.tensordot(W, X, axes=([2, 3], [1, 3]))       # w,t,d,a
    out = np.tensordot(bra.conj(), X, axes=([1, 2], [1, 3]))  # c,w,d
    return out


def act1(L, W, R, K):
    COUNT["matvec"] += 1
    X = np.tensordot(L, K, axes=([2], [0]))             # a,w,s,d
    X = np.tensordot(X, W, axes=([1, 2], [0, 2]))       # a,d,t,v
    return np.tensordot(X, R, axes=([1, 3], [2, 1]))    # a,t,c


def act0(L, R, C):
    COUNT["matvec"] += 1
    X = np.tensordot(L, C, axes=([2], [0]))             # a,w,d
    return np.tensordot(X, R, axes=([1, 2], [1, 2]))    # a,c


def expmv(apply, v, h, m=40, tol=1e-12):
    """exp(h A) v by Arnoldi, splitting h until the a-posteriori estimate
    is below tol times the norm of the result."""
    def one(v, h):
        beta = np.linalg.norm(v)
        if beta == 0:
            return v, True
        n = v.size
        mm = min(m, n)
        V = np.zeros((mm + 1, n), complex)
        H = np.zeros((mm + 1, mm), complex)
        V[0] = v.reshape(-1) / beta
        for j in range(mm):
            w = apply(V[j].reshape(v.shape)).reshape(-1)
            for _ in range(2):
                c = V[:j + 1].conj() @ w
                w = w - c @ V[:j + 1]
                H[:j + 1, j] += c
            H[j + 1, j] = np.linalg.norm(w)
            from scipy.linalg import expm
            E = expm(h * H[:j + 1, :j + 1])[:, 0]
            err = abs(H[j + 1, j] * h * E[-1]) * beta
            res = beta * (E @ V[:j + 1])
            if H[j + 1, j] < 1e-14 * max(1, abs(H[:j+1,:j+1]).max()) or \
                    err < tol * max(np.linalg.norm(res), 1e-300):
                return res.reshape(v.shape), True
            V[j + 1] = w / H[j + 1, j]
        return res.reshape(v.shape), False
    k = 1
    while True:
        x, ok = v, True
        for _ in range(k):
            x, ok1 = one(x, h / k)
            ok = ok and ok1
            if not ok:
                break
        if ok or k > 256:
            return x
        k *= 2


# ---------- gauges ----------
def rq(T):
    """T (a,s,b) = Cprev(a,y) Bl(y,s,b) with Bl right-canonical."""
    a, s, b = T.shape
    Q, R = np.linalg.qr(T.reshape(a, s * b).T)
    return R.T, Q.T.reshape(-1, s, b)


def ql(T):
    """T (a,s,b) = Al(a,s,y) C(y,b) with Al left-canonical."""
    a, s, b = T.shape
    Q, R = np.linalg.qr(T.reshape(a * s, b))
    return Q.reshape(a, s, -1), R


def svd_trunc(M, maxdim, cutoff):
    U, S, Vh = np.linalg.svd(M, full_matrices=False)
    w = S ** 2 / max(np.sum(S ** 2), 1e-300)
    keep = len(S)
    tail = np.cumsum(w[::-1])[::-1]          # weight from k on
    while keep > 1 and tail[keep - 1] < cutoff:
        keep -= 1
    keep = min(keep, maxdim)
    disc = float(np.sum(w[keep:]))
    return U[:, :keep], S[:keep], Vh[:keep], disc


def unit(X):
    n = np.linalg.norm(X)
    return X / n if n > 0 else X


def span(M):
    """Orthonormal basis of the column span of M, rank revealing."""
    U, S, _ = np.linalg.svd(M, full_matrices=False)
    r = max(1, int(np.sum(S > RANK_TOL * S[0]))) if S[0] > 0 else 1
    return U[:, :r]


# ---------- basis updates ----------
def ones3():
    return np.ones((1, 1, 1), complex)


def update_left(As, C, Bs, Ws, h, keep=()):
    """New left bases for sites 0..n-1: K(t0) and exp(hG)K(t0) of each
    site, stacked along the right bond and orthonormalized. Returns the
    new tensors and the left environments built from them."""
    n = len(As)
    # move the core to the left end: right-canonical tensors of the left part
    Bl = [None] * n
    Cc = C
    for i in range(n - 1, -1, -1):
        T = np.tensordot(As[i], Cc, axes=([2], [0]))
        Cc, Bl[i] = rq(T)
    # old right environments
    allB = Bl + Bs
    N = len(allB)
    R = [None] * (N + 1)
    R[N] = ones3()
    for k in range(N - 1, -1, -1):
        R[k] = right_env(R[k + 1], allB[k], Ws[k], allB[k])
    L = [ones3()]
    At = []
    Ms = [np.ones((1, 1), complex) for _ in keep]   # <new|kept> overlaps
    for i in range(n):
        K0 = np.tensordot(Cc, Bl[i], axes=([1], [0]))       # a~,s,y
        K1 = expmv(lambda X: act1(L[i], Ws[i], R[i + 1], X), K0, h)
        a, s, y = K0.shape
        blocks = [unit(K0), unit(K1)] + [np.tensordot(M, X[i], axes=([1], [0]))
                                         for M, X in zip(Ms, keep)]
        Kt = np.concatenate(blocks, axis=2)
        Q = span(Kt.reshape(a * s, Kt.shape[2]))
        A = Q.reshape(a, s, -1)
        At.append(A)
        Cc = np.tensordot(A.conj(), K0, axes=([0, 1], [0, 1]))  # r,y
        Ms = [np.tensordot(A.conj(), np.tensordot(M, X[i], axes=([1], [0])),
                           axes=([0, 1], [0, 1])) for M, X in zip(Ms, keep)]
        L.append(left_env(L[i], A, Ws[i], A))
    return At, L


def update_right(As, C, Bs, Ws, h, keep=()):
    n = len(As)
    m = len(Bs)
    Ar = [None] * m
    Cc = C
    for j in range(m):
        T = np.tensordot(Cc, Bs[j], axes=([1], [0]))
        Ar[j], Cc = ql(T)
    allA = As + Ar
    N = n + m
    L = [None] * (N + 1)
    L[0] = ones3()
    for k in range(N):
        L[k + 1] = left_env(L[k], allA[k], Ws[k], allA[k])
    R = [None] * (m + 1)
    R[m] = ones3()
    Bt = [None] * m
    Ms = [np.ones((1, 1), complex) for _ in keep]   # (kept, new) overlaps
    for j in range(m - 1, -1, -1):
        k = n + j
        K0 = np.tensordot(Ar[j], Cc, axes=([2], [0]))       # y,s,b~
        K1 = expmv(lambda X: act1(L[k], Ws[k], R[j + 1], X), K0, h)
        y, s, b = K0.shape
        blocks = [unit(K0), unit(K1)] + [np.tensordot(X[j], M, axes=([2], [0]))
                                         for M, X in zip(Ms, keep)]
        Mt = np.concatenate(blocks, axis=0)
        Mt = Mt.reshape(Mt.shape[0], s * b)
        Q = span(Mt.conj().T)                                # (s b, r)
        B = Q.conj().T.reshape(-1, s, b)
        Bt[j] = B
        Cc = np.tensordot(K0, B.conj(), axes=([1, 2], [1, 2]))  # y,r
        Ms = [np.tensordot(np.tensordot(X[j], M, axes=([2], [0])), B.conj(),
                           axes=([1, 2], [1, 2])) for M, X in zip(Ms, keep)]
        R[j] = right_env(R[j + 1], B, Ws[k], B)
    return Bt, R


def overlap_left(new, old):
    E = np.ones((1, 1), complex)
    for a, b in zip(new, old):
        E = np.tensordot(E, b, axes=([1], [0]))             # a~,s,b
        E = np.tensordot(a.conj(), E, axes=([0, 1], [0, 1]))  # r,b'
    return E


def overlap_right_(new, old):
    # E[r_new, y_old] = <new right basis | old right basis>
    E = np.ones((1, 1), complex)
    for a, b in zip(new[::-1], old[::-1]):
        X = np.tensordot(b, E, axes=([2], [1]))             # y,s,r
        E = np.tensordot(a.conj(), X, axes=([1, 2], [1, 2]))  # r',y
    return E


# ---------- truncation back to the mixed gauge ----------
def retruncate(At, Cn, Bt, maxdim, cutoff):
    U, S, Vh, d0 = svd_trunc(Cn, maxdim, cutoff)
    At = list(At)
    Bt = list(Bt)
    At[-1] = np.tensordot(At[-1], U, axes=([2], [0]))
    Bt[0] = np.tensordot(Vh, Bt[0], axes=([1], [0]))
    disc = d0
    # left part: truncate from the center outwards, then back
    Cc = np.diag(S).astype(complex)
    for i in range(len(At) - 1, 0, -1):
        T = np.tensordot(At[i], Cc, axes=([2], [0]))
        a, s, b = T.shape
        U2, S2, Vh2, d = svd_trunc(T.reshape(a, s * b), maxdim, cutoff)
        disc += d
        At[i] = Vh2.reshape(-1, s, b)           # right-canonical now
        Cc = U2 * S2
    At[0] = np.tensordot(At[0], Cc, axes=([2], [0]))
    # At[0] is the center; QR back to the right
    for i in range(len(At) - 1):
        A, R = ql(At[i])
        At[i] = A
        At[i + 1] = np.tensordot(R, At[i + 1], axes=([1], [0]))
    A, Cleft = ql(At[-1])
    At[-1] = A
    # right part, with the weights of the core
    Cc = Cleft
    for j in range(len(Bt) - 1):
        T = np.tensordot(Cc, Bt[j], axes=([1], [0]))
        a, s, b = T.shape
        U2, S2, Vh2, d = svd_trunc(T.reshape(a * s, b), maxdim, cutoff)
        disc += d
        Bt[j] = U2.reshape(a, s, -1)
        Cc = S2[:, None] * Vh2
    Bt[-1] = np.tensordot(Cc, Bt[-1], axes=([1], [0]))
    for j in range(len(Bt) - 1, 0, -1):
        Cp, B = rq(Bt[j])
        Bt[j] = B
        Bt[j - 1] = np.tensordot(Bt[j - 1], Cp, axes=([2], [0]))
    Cright, B = rq(Bt[0])
    Bt[0] = B
    C = Cright
    return At, C, Bt, disc


# ---------- the integrators ----------
def core_step(As, C, Bs, At, L, Bt, R, Ws, h):
    OA = overlap_left(At, As)
    OB = overlap_right_(Bt, Bs)
    C0 = OA @ C @ OB.T
    n = len(As)
    return expmv(lambda X: act0(L[n], R[0], X), C0, h)


PRED_RETAIN = False   # retention inside the midpoint predictor
RETAIN = True    # keep the old bases explicitly (2608.16994, Prop. 1 and 2)


def bug_step(state, Ws, h, maxdim, cutoff):
    As, C, Bs = state
    At, L = update_left(As, C, Bs, Ws, h, keep=(As,) if RETAIN else ())
    Bt, R = update_right(As, C, Bs, Ws, h, keep=(Bs,) if RETAIN else ())
    C1 = core_step(As, C, Bs, At, L, Bt, R, Ws, h)
    At, C1, Bt, disc = retruncate(At, C1, Bt, maxdim, cutoff)
    return (At, C1, Bt), disc


def midpoint_step(state, Ws, h, maxdim, cutoff):
    As, C, Bs = state
    # predictor: augmented step of h/2, not truncated beyond the rank
    global RETAIN
    saved, RETAIN = RETAIN, PRED_RETAIN
    half, _ = bug_step(state, Ws, h / 2, 10 ** 9, 0.0)
    RETAIN = saved
    Ah, Ch, Bh = half
    At, L = update_left(Ah, Ch, Bh, Ws, h / 2, keep=(As,))
    Bt, R = update_right(Ah, Ch, Bh, Ws, h / 2, keep=(Bs,))
    C1 = core_step(As, C, Bs, At, L, Bt, R, Ws, h)
    At, C1, Bt, disc = retruncate(At, C1, Bt, maxdim, cutoff)
    return (At, C1, Bt), disc


# ---------- helpers ----------
def from_product(vectors, n):
    As = [v.reshape(1, -1, 1).astype(complex) for v in vectors[:n]]
    Bs = [v.reshape(1, -1, 1).astype(complex) for v in vectors[n:]]
    nl = np.prod([np.linalg.norm(v) for v in vectors])
    As = [a / np.linalg.norm(a) for a in As]
    Bs = [b / np.linalg.norm(b) for b in Bs]
    return As, np.array([[nl]], complex), Bs


def from_arrays(arrays, n):
    """Mixed gauge at bond n from arbitrary site arrays."""
    Ms = [np.array(a, complex) for a in arrays]
    for i in range(len(Ms) - 1, n, -1):
        Cp, B = rq(Ms[i])
        Ms[i] = B
        Ms[i - 1] = np.tensordot(Ms[i - 1], Cp, axes=([2], [0]))
    Cp, Ms[n] = rq(Ms[n])
    Ms[n - 1] = np.tensordot(Ms[n - 1], Cp, axes=([2], [0]))
    for i in range(n - 1):
        A, R = ql(Ms[i])
        Ms[i] = A
        Ms[i + 1] = np.tensordot(R, Ms[i + 1], axes=([1], [0]))
    A, C = ql(Ms[n - 1])
    Ms[n - 1] = A
    return Ms[:n], C, Ms[n:]


def to_arrays(state):
    As, C, Bs = state
    out = list(As) + list(Bs)
    out[len(As)] = np.tensordot(C, out[len(As)], axes=([1], [0]))
    return out


def dense(state):
    v = None
    for A in to_arrays(state):
        v = A if v is None else np.tensordot(v, A, axes=([v.ndim - 1], [0]))
    return v.reshape(-1)


def mpo_dense(Ws):
    M = None
    for W in Ws:
        if M is None:
            M = W[0]                       # t,s,v
            M = M.transpose(2, 0, 1)        # v,t,s
        else:
            X = np.tensordot(M, W, axes=([0], [0]))   # T,S,t,s,v
            T, S = X.shape[0], X.shape[1]
            d = W.shape[1]
            X = X.transpose(4, 0, 2, 1, 3).reshape(W.shape[3], T * d, S * d)
            M = X
    return M[0]


def bonds(state):
    return [a.shape[2] for a in to_arrays(state)[:-1]]
