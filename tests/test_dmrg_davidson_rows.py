"""The Davidson solve of pyitensor/dmrg.py keeps its basis in preallocated
row stores and grows its Rayleigh matrix by one column per step. These
tests hold it against the earlier form, which rebuilt the basis with
column_stack and the full V^H A V at every step, kept here as the
reference: the same steps, the same Ritz value to rounding, and a real
solve that stays real."""

import numpy as np
import pytest

from dmrgpy.pyitensor import backend as bk
from dmrgpy.pyitensor import dmrg as dm


def _reference_davidson(matvec, x0, diag, niter, rtol, hdiag=None, vtol=None):
    """_davidson_ground_state as it was before the row stores."""
    xp = np
    nx = float(np.linalg.norm(x0))
    hdiag = diag if hdiag is None else hdiag
    dscale = float(np.max(np.abs(hdiag))) if hdiag.size else 0.0
    V = [x0 / nx]
    AV = [matvec(V[0])]
    theta_prev = None
    for k in range(niter):
        Vm, AVm = xp.column_stack(V), xp.column_stack(AV)
        M = Vm.conj().T @ AVm
        w, s = np.linalg.eigh((M + M.conj().T) / 2)
        theta = float(w[0])
        s0 = s[:, 0]
        u = Vm @ s0
        r = AVm @ s0 - theta * u
        scale = max(abs(theta), dscale)
        rn = float(np.linalg.norm(r))
        if k == niter - 1 or not rn > rtol * scale:
            break
        if (vtol is not None and theta_prev is not None
                and abs(theta - theta_prev) < vtol * scale):
            break
        theta_prev = theta
        floor = 1e-12 * scale if scale > 0 else 1.0
        den = diag - theta
        den = xp.where(xp.abs(den) < floor, floor, den)
        t = r / den
        nt0 = float(np.linalg.norm(t))
        for _ in range(2):
            t = t - Vm @ (Vm.conj().T @ t)
        nt = float(np.linalg.norm(t))
        if not nt > 1e-10 * nt0:
            t = r
            nt0 = rn
            for _ in range(2):
                t = t - Vm @ (Vm.conj().T @ t)
            nt = float(np.linalg.norm(t))
            if not nt > 1e-10 * nt0:
                break
        V.append(t / nt)
        AV.append(matvec(V[-1]))
    return theta, u / np.linalg.norm(u)


def _problem(n, real, seed):
    rng = np.random.default_rng(seed)
    A = rng.standard_normal((n, n))
    if not real:
        A = A + 1j * rng.standard_normal((n, n))
    H = (A + A.conj().T) / 2 + np.diag(np.linspace(-3, 3, n))
    x0 = rng.standard_normal(n) + (0 if real else 1j * rng.standard_normal(n))
    return H, x0


def _counted(H):
    calls = [0]

    def matvec(v):
        calls[0] += 1
        return H @ v
    return matvec, calls


@pytest.mark.parametrize("real", [False, True])
@pytest.mark.parametrize("niter,rtol,vtol", [(4, 1e-12, 1e-14),
                                             (20, 1e-8, None)])
def test_same_steps_and_ritz_value_as_the_full_product(real, niter, rtol,
                                                       vtol):
    for seed in range(3):
        H, x0 = _problem(120, real, seed)
        diag = np.real(np.diag(H)).copy()
        mv_new, n_new = _counted(H)
        mv_ref, n_ref = _counted(H)
        with bk.real_arithmetic(real):
            th, u = dm._davidson_ground_state(mv_new, x0, diag, niter, rtol,
                                              vtol=vtol)
        th_ref, u_ref = _reference_davidson(mv_ref, x0, diag, niter, rtol,
                                            vtol=vtol)
        assert n_new[0] == n_ref[0]
        assert th == pytest.approx(th_ref, abs=1e-12 * abs(th_ref))
        assert abs(abs(np.vdot(u, u_ref)) - 1) < 1e-10
        assert abs(np.linalg.norm(u) - 1) < 1e-13


def test_a_real_solve_stays_real_and_a_complex_one_complex():
    H, x0 = _problem(60, True, 7)
    diag = np.diag(H).copy()
    with bk.real_arithmetic():
        _, u = dm._davidson_ground_state(lambda v: H @ v, x0, diag, 8, 1e-12)
    assert u.dtype == np.float64
    Hc = H + 0j
    with bk.real_arithmetic():
        _, uc = dm._davidson_ground_state(lambda v: Hc @ v, x0, diag, 8, 1e-12)
    assert uc.dtype == np.complex128
    # outside real arithmetic the stores are complex, as the engine is
    _, u2 = dm._davidson_ground_state(lambda v: H @ v, x0 + 0j, diag, 8,
                                      1e-12)
    assert u2.dtype == np.complex128
