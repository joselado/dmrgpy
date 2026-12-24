"""Dense eigenproblems of the small projected matrices, with a retry.

LAPACK can fail to converge on a finite matrix. Its QR iteration then
starts again from a unitary similarity Q^dagger A Q of the same matrix,
whose rounding is the one of the eigensolver itself, eps*||A||, so the
levels and the vectors lose nothing. A matrix with NaN or infinite entries
is refused in words instead: numpy.linalg.eigh() does not look for them,
and answers with NaN or with "Eigenvalues did not converge"."""

import numpy as np

RETRIES = 3


def eig(A):
    """np.linalg.eig(A) with the retry"""
    return _solve("eig", np.asarray(A))


def eigh(A):
    """np.linalg.eigh(A) with the retry"""
    return _solve("eigh", np.asarray(A))


def _solve(name, A):
    if not np.all(np.isfinite(A)):
        raise np.linalg.LinAlgError("the projected matrix, %dx%d, has NaN or "
                "infinite entries" % A.shape)
    f = getattr(np.linalg, name)
    try:
        return f(A)
    except np.linalg.LinAlgError as e:
        error = e
    rng = np.random.default_rng(0)  # the global state stays as it is
    for _ in range(RETRIES):
        G = rng.normal(size=A.shape)
        if np.iscomplexobj(A): G = G + 1j * rng.normal(size=A.shape)
        Q = np.linalg.qr(G)[0]  # real for a real A, whose pairs stay conjugate
        B = Q.conj().T @ A @ Q
        if name == "eigh": B = (B + B.conj().T) / 2
        try:
            w, V = f(B)
        except np.linalg.LinAlgError:
            continue
        return w, Q @ V
    raise error
