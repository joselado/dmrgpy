"""GMRES over the reals, for the two linear systems of the ESR steady state
(coupled.py, floquet.py): the equations hold rho_{-1} = rho_1^dag, so they
are linear over the real numbers and not over the complex ones."""
import numpy as np

# GMRES ends when the preconditioned residual is below TOL of the
# preconditioned right-hand side, or when it no longer falls below FLOOR of
# it (the rounding floor); above FLOOR the caller is told so
TOL = 1e-13
FLOOR = 1e-9
MAX_STEPS = 400


def gmres(apply, precondition, b, steps=MAX_STEPS):
    """(x, residual): the solution of apply(x) = b for arrays x and b of real
    or complex numbers, by full GMRES on precondition(apply(x)) =
    precondition(b) with the real inner product Re<x, y>; residual is that of
    the preconditioned equation, relative to its right-hand side"""
    def flat(x):
        x = np.asarray(x)
        return x.view(float).ravel() if np.iscomplexobj(x) else x.ravel()
    shape, dt = b.shape, b.dtype
    def back(v):
        v = np.ascontiguousarray(v)
        return (v.view(complex) if dt.kind == "c" else v).reshape(shape)
    r = flat(precondition(b)).copy()
    beta = np.linalg.norm(r)
    if beta == 0.:
        return np.zeros(shape, dtype=dt), 0.
    steps = min(int(steps), r.size)
    Q = np.empty((min(16, steps + 1), r.size)) # grows by a factor 2
    Q[0] = r/beta
    H = np.zeros((steps + 1, steps))
    # the Hessenberg matrix is made triangular by Givens rotations as it grows
    cs, sn = np.zeros(steps), np.zeros(steps)
    g = np.zeros(steps + 1)
    g[0] = beta
    n, best, stuck = 0, beta, 0
    for j in range(steps):
        w = flat(precondition(apply(back(Q[j])))).copy()
        size = np.linalg.norm(w)
        B = Q[:j + 1]
        for _ in range(2):
            c = B @ w
            w = w - c @ B
            H[:j + 1, j] += c
        h = np.linalg.norm(w)
        H[j + 1, j] = h
        for i in range(j):
            x, y = H[i, j], H[i + 1, j]
            H[i, j], H[i + 1, j] = cs[i]*x + sn[i]*y, cs[i]*y - sn[i]*x
        rho = np.hypot(H[j, j], H[j + 1, j])
        if rho == 0.: break
        cs[j], sn[j] = H[j, j]/rho, H[j + 1, j]/rho
        H[j, j], H[j + 1, j] = rho, 0.
        g[j + 1], g[j] = -sn[j]*g[j], cs[j]*g[j]
        n = j + 1
        res = abs(g[n])
        stuck = 0 if res < 0.5*best else stuck + 1
        best = min(best, res)
        if (res <= TOL*beta or h <= 1e-15*size
                or (res <= FLOOR*beta and stuck > 5)):
            break
        if j + 1 == len(Q):
            Q = np.concatenate([Q, np.empty_like(Q)])
        Q[j + 1] = w/h
    y = np.linalg.solve(H[:n, :n], g[:n]) if n else np.zeros(0)
    x = y @ Q[:n] if n else 0.*r
    return back(x), abs(g[n])/beta
