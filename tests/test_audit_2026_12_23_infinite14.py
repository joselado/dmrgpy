"""Infinite chains on "python": the window of a polarized chain in large
units against the free magnon, and the mixture of a state and its complex
conjugate that VUMPS in float64 can end in."""
import numpy as np
import pytest
from scipy.integrate import quad
from scipy.special import jv

from dmrgpy import infinitechain
from dmrgpy.pyitensor import backend as bk
from dmrgpy.pyitensor import idmrg_window, vumps, vumps_ms


# -- the window of a product state -------------------------------------------

@pytest.mark.parametrize("n", [1, 2])
def test_window_of_a_polarized_chain_in_large_units(n):
    """H = s sum_i [-(Sx Sx + Sy Sy) - 3 Sz]: one flipped spin moves with
    E(k) = s (3 - cos k), so <Sx_x(t) Sx_0> = i^|x| J_|x|(s t) e^{-3ist}/4.
    In these units the noise opens a direction on one side of the bond only,
    and the iteration after it has no unit cell."""
    s, D = 3e4, 2
    ic = infinitechain.Infinite_Spin_Chain(["1/2"] * n, itensor_version="python")
    ic.gs_method, ic.maxm, ic.etol = "idmrg", D, 1e-10 * s
    H = 0
    for i in range(n):
        for name in ("Sx", "Sy"):
            H = H - s * (ic.get_operator(name, i) * ic.get_operator(
                name, (i + 1) % n, group=(i + 1) // n))
        H = H - 3 * s * ic.get_operator("Sz", i)
    ic.set_hamiltonian(H)
    assert ic.gs_energy() / s == pytest.approx(-1.5, abs=1e-9)
    assert ic.converged
    xs, dt, nt = [-1, 0, 1, 2], 0.2, 6
    _t, _x, S = idmrg_window.dynamical_correlator_td(
        ic._result, 12 // n, "Sx", "Sx", dt=dt / s, nt=nt, cutoff=1e-10,
        maxdim=20, x_values=xs)
    t = dt * np.arange(nt)[:, None]
    x = np.abs(xs)[None, :]
    exact = 1j ** x * jv(x, t) * np.exp(-3j * t) / 4
    assert np.allclose(np.reshape(S, (nt, len(xs))), exact, atol=5e-4)


# -- a real state that is the mixture of a state and its conjugate -----------

def _isometry(rng, D, d, cplx):
    A = rng.standard_normal((D * d, D))
    if cplx:
        A = A + 1j * rng.standard_normal((D * d, D))
    return np.linalg.qr(A)[0].reshape(D, d, D)


def _bond_matrix(A):
    """Hermitian C with C C^dag the right fixed point of the transfer map."""
    D = A.shape[0]
    E = np.einsum("lpr,LpR->lLrR", A, A.conj()).reshape(D * D, D * D)
    w, v = np.linalg.eig(E)
    r = v[:, np.argmin(abs(w - 1))].reshape(D, D)
    r = r / np.trace(r)
    w, v = np.linalg.eigh((r + r.conj().T) / 2)
    return (v * np.sqrt(np.clip(w, 0, None))) @ v.conj().T


def _direct_sum(A, B):
    (D, d, _), (E, _, _) = A.shape, B.shape
    T = np.zeros((D + E, d, D + E), dtype=np.result_type(A, B))
    T[:D, :, :D], T[D:, :, D:] = A, B
    return T


@pytest.mark.parametrize("D", [3, 6])
def test_mixture_of_a_state_and_its_conjugate_is_recognized(D):
    """Against tensors whose number of fixed points is known. The mixture is
    written in a real basis and rotated, so that no block is left to see."""
    rng = np.random.default_rng(D)

    def real(X):
        return np.block([[X.real, -X.imag], [X.imag, X.real]])
    A = _isometry(rng, 2 * D, 3, False)
    assert not vumps._is_mixture([A], np.real(_bond_matrix(A)))
    B = _isometry(rng, D, 3, True)
    C = _bond_matrix(B)
    assert not vumps._is_mixture([B], C)
    O = np.linalg.qr(rng.standard_normal((2 * D, 2 * D)))[0]
    M = np.stack([O.T @ real(B[:, p]) @ O for p in range(3)], axis=1)
    assert vumps._is_mixture([M], O.T @ real(C) @ O / np.sqrt(2))
    # the two branches side by side, complex
    assert vumps._is_mixture([_direct_sum(B, B.conj())],
                             _direct_sum(C[:, None], C.conj()[:, None])[:, 0])
    # two real states, as up and down: a float64 state may be this one
    A1, A2 = _isometry(rng, D, 3, False), _isometry(rng, D, 3, False)
    C1, C2 = (np.real(_bond_matrix(X))[:, None] for X in (A1, A2))
    assert not vumps._is_mixture([_direct_sum(A1, A2)],
                                 _direct_sum(C1, C2)[:, 0])


@pytest.mark.parametrize("weight", [1.0, 1e-3])
def test_spare_copies_of_a_state_are_no_mixture(weight):
    """One state on twice or three times the bond it needs, in a rotated
    basis, and a mixture written with such copies."""
    rng = np.random.default_rng(4)

    def copies(A, C, m):
        w = np.diag(weight ** np.arange(m))
        D = m * A.shape[0]
        return (np.einsum("lpr,ab->laprb", A, np.eye(m)).reshape(
            D, A.shape[1], D), np.kron(C, w / np.linalg.norm(w)))
    up = np.zeros((1, 2, 1))
    up[0, 0, 0] = 1.0
    A = _isometry(rng, 3, 3, False)
    for X, c in ((up, np.eye(1)), (A, np.real(_bond_matrix(A)))):
        for m in (2, 3):
            M, C = copies(X, c, m)
            O = np.linalg.qr(rng.standard_normal(C.shape))[0]
            assert not vumps._is_mixture(
                [np.einsum("al,apb,br->lpr", O, M, O)], O.T @ C @ O)
            assert not vumps._is_mixture([M.astype(complex)], C)
    B = _isometry(rng, 2, 3, True)
    C = _bond_matrix(B)

    def real(X):
        return np.block([[X.real, -X.imag], [X.imag, X.real]])
    M = np.stack([real(B[:, p]) for p in range(3)], axis=1)
    assert vumps._is_mixture(*(lambda A, C: ([A], C))(
        *copies(M, real(C) / np.sqrt(2), 2)))


@pytest.mark.parametrize("n", [1, 3])
def test_order_along_y_above_the_checked_bond_dimensions(n, monkeypatch):
    """-4 Sy Sy - 2 g Sz, with the order hidden from the complex solves of the
    small bond dimensions, as if it set in only above them. The float64 state
    is then the mixture with <Sy> = 0, for the exact (1-g^2)^(1/8)/2."""
    g, check, D = 0.5, 2, 4
    monkeypatch.setattr(vumps, "_REAL_MIN_D", D)
    monkeypatch.setattr(vumps, "_REAL_CHECK_D", check)
    ramp, found = vumps._climb_ramp, []
    is_mixture = vumps._is_mixture

    def hidden(rungs, rung, real_rung, *rest):
        def small(D_cur, prev, low):
            if D_cur > check:
                return rung(D_cur, prev, low)
            with bk.real_arithmetic():
                return real_rung(D_cur, prev, low)
        return ramp(rungs, small, real_rung, *rest)

    def spy(*a):
        found.append(is_mixture(*a))
        return found[-1]
    monkeypatch.setattr(vumps, "_climb_ramp", hidden)
    monkeypatch.setattr(vumps, "_is_mixture", spy)
    monkeypatch.setattr(vumps_ms, "_climb_ramp", hidden)
    ic = infinitechain.Infinite_Spin_Chain(["1/2"] * n, itensor_version="python")
    ic.gs_method, ic.maxm = "vumps", D
    H = 0
    for i in range(n):
        H = H - 4 * (ic.get_operator("Sy", i) * ic.get_operator(
            "Sy", (i + 1) % n, group=(i + 1) // n))
        H = H - 2 * g * ic.get_operator("Sz", i)
    ic.set_hamiltonian(H)
    e = ic.gs_energy()
    assert found == [True, False]
    exact = -quad(lambda k: np.sqrt(1 + g * g + 2 * g * np.cos(k)),
                  0, np.pi)[0] / np.pi
    assert e == pytest.approx(exact, abs=1e-5)
    assert abs(ic.vev("Sy", 0)) == pytest.approx((1 - g ** 2) ** 0.125 / 2,
                                                 abs=1e-3)
