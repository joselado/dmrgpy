"""Infinite chains without rank-4 transfer tensors: the VUMPS environments,
the iDMRG fixed points and the window closure act on the site tensors, and
must give the numbers of the explicit transfer matrices and of exact
solutions (transverse-field Ising chain, free fermions)."""
import functools

import numpy as np
import pytest

from dmrgpy import cppext, infinitechain
from dmrgpy.pyitensor import idmrg, idmrg_excitations, vumps
from dmrgpy.pyitensor.index import Index
from dmrgpy.pyitensor.tensor import ITensor

needs_v3 = pytest.mark.skipif(not cppext.available(3),
                              reason="mpscpp3 extension not compiled")


def _crandn(rng, *shape):
    return rng.normal(size=shape) + 1j * rng.normal(size=shape)


# -- the environments of the grouped VUMPS against dense transfer matrices --

def _transfer(A, M=None):
    """E[l,L,r,R] of one site, with an operator M[i,o] on the ket."""
    ket = A if M is None else np.einsum("io,lir->lor", M, A)
    return np.einsum("lpr,LpR->lLrR", ket, A.conj())


def _trace_one(vec, D):
    x = vec.reshape(D, D)
    return x / np.trace(x)


@pytest.mark.parametrize("D", [5, 11])
def test_python_environments_match_the_dense_transfer_matrix(D):
    """D=5 is solved on a dense matrix and D=11 iteratively."""
    d, npend = 3, 2
    rng = np.random.default_rng(3)
    AL = np.linalg.qr(_crandn(rng, D * d, D))[0].reshape(D, d, D)
    AR = np.linalg.qr(_crandn(rng, D * d, D))[0].T.reshape(D, d, D)
    W = np.zeros((2 + npend, d, d, 2 + npend), dtype=complex)
    S, F = idmrg_excitations._S_IDX, idmrg_excitations._F_IDX

    def herm():
        m = _crandn(rng, d, d)
        return m + m.conj().T
    W[S, :, :, F] = herm()
    for p in range(2, 2 + npend):
        W[S, :, :, p], W[p, :, :, F] = herm(), herm()

    one = np.eye(D, dtype=complex)
    n = D * D

    # left: X[l,L] -> sum X E, the right fixed point of AL closes it
    T = _transfer(AL).reshape(n, n)
    w, v = np.linalg.eig(T)
    r = _trace_one(v[:, np.argmax(abs(w))], D)
    src = np.einsum("lL,lLrR->rR", one, _transfer(AL, W[S, :, :, F]))
    for p in range(2, 2 + npend):
        x = np.einsum("lL,lLrR->rR", one, _transfer(AL, W[S, :, :, p]))
        src = src + np.einsum("lL,lLrR->rR", x, _transfer(AL, W[p, :, :, F]))
    e = np.trace(r.conj() @ src).real
    proj = np.outer(one.reshape(-1), r.conj().T.reshape(-1))
    GL = np.linalg.solve(np.eye(n) - T.T + proj, (src - e * one).reshape(-1))
    e_new, src_new = vumps._energy_density_and_source_from_left(AL, W, r)
    assert e_new == pytest.approx(e, abs=1e-10)
    assert np.allclose(src_new, src, atol=1e-10)
    GL_new = vumps._solve_left_environment(AL, W, r, src_new, e_new)
    assert np.allclose(GL_new.reshape(-1), GL, atol=1e-8)

    # right: X[r,R] -> sum E X, the left fixed point of AR closes it
    T = _transfer(AR).reshape(n, n)
    w, v = np.linalg.eig(T.T)
    l = _trace_one(v[:, np.argmax(abs(w))], D)
    src = np.einsum("lLrR,rR->lL", _transfer(AR, W[S, :, :, F]), one)
    for p in range(2, 2 + npend):
        x = np.einsum("lLrR,rR->lL", _transfer(AR, W[p, :, :, F]), one)
        src = src + np.einsum("lLrR,rR->lL", _transfer(AR, W[S, :, :, p]), x)
    e = np.trace(l.conj() @ src).real
    proj = np.outer(one.reshape(-1), l.conj().T.reshape(-1))
    GR = np.linalg.solve(np.eye(n) - T + proj, (src - e * one).reshape(-1))
    e_new, src_new = vumps._energy_density_and_source_from_right(AR, W, l)
    assert e_new == pytest.approx(e, abs=1e-10)
    assert np.allclose(src_new, src, atol=1e-10)
    GR_new = vumps._solve_right_environment(AR, W, l, src_new, e_new)
    assert np.allclose(GR_new.reshape(-1), GR, atol=1e-8)


# -- the grouped VUMPS against the exact transverse-field Ising chain -------

def _ising_exact(g, r):
    """(energy per site, <Sz_0 Sz_r>) of H = -sum X X - g sum Z, g > 1."""
    k = 2 * np.pi * np.arange(4096) / 4096
    eps = np.sqrt(1 + g ** 2 - 2 * g * np.cos(k))
    phase = (g - np.exp(1j * k)) / eps

    def G(n):
        return np.mean(np.exp(1j * k * n) * phase).real
    return -np.mean(eps), (G(0) ** 2 - G(r) * G(-r)) / 4


@pytest.mark.parametrize("itensor_version,D", [
    ("python", 12), pytest.param(3, 17, marks=needs_v3)])
def test_vumps_above_the_dense_size_matches_the_exact_ising_chain(
        itensor_version, D):
    g = 1.2
    ic = infinitechain.Infinite_Spin_Chain(["1/2"],
                                           itensor_version=itensor_version)
    ic.gs_method = "vumps"
    ic.maxm, ic.maxiter, ic.vumps_nrestarts = D, 40, 1
    ic.set_hamiltonian(-4.0 * ic.SxC[0] * ic.SxR[0] - 2.0 * g * ic.SzC[0])
    assert float(np.real(ic.gs_energy())) == pytest.approx(
        _ising_exact(g, 1)[0], abs=1e-6)
    for r in (1, 2, 4):
        assert complex(ic.correlator("Sz", 0, "Sz", r)) == pytest.approx(
            _ising_exact(g, r)[1], abs=1e-4)


# -- iDMRG of v3 against free fermions --------------------------------------

T1, T2, T3 = 1.0, 0.4, 0.1


def _one_body(L=200, phi=0.0):
    """(<Cdag_i C_j>, energy per site) of the half-filled dimerized ring of
    L cells. The T1 bond carries the phase exp(i phi), which T3 between the
    first sites of two cells makes a real flux."""
    h = np.zeros((2 * L, 2 * L), dtype=complex)
    for n in range(L):
        a, b, a2 = 2 * n, 2 * n + 1, (2 * n + 2) % (2 * L)
        h[a, b] += T1 * np.exp(1j * phi)
        h[b, a2] += T2
        h[a, a2] += T3
    h = h + h.conj().T
    w, v = np.linalg.eigh(h)
    occ = v[:, w < 0]
    return occ.conj() @ occ.T, np.sum(w[w < 0]) / (2 * L)


@functools.lru_cache(maxsize=None)
def _dimerized(phi, maxm=12):
    ic = infinitechain.Infinite_Many_Body_Chain([0, 0], itensor_version=3)
    ic.gs_method = "idmrg"
    ic.maxm, ic.maxiter = maxm, 40
    c = [ic.get_operator("C", i, "C") for i in range(2)]
    cd = [ic.get_operator("Cdag", i, "C") for i in range(2)]
    cR, cdR = ic.get_operator("C", 0, "R"), ic.get_operator("Cdag", 0, "R")
    z = np.exp(1j * phi)
    ic.set_hamiltonian(T1 * z * cd[0] * c[1] + T1 * np.conj(z) * cd[1] * c[0]
                       + T2 * (cd[1] * cR + cdR * c[1])
                       + T3 * (cd[0] * cR + cdR * c[0]))
    ic.gs_energy()
    return ic


@needs_v3
@pytest.mark.parametrize("phi", [0.0, np.pi / 2])
def test_v3_idmrg_static_observables_match_free_fermions(phi):
    """maxm=12 is above the size where the transfer matrix is
    diagonalized as a dense matrix. The phase makes the wavefunction
    complex."""
    ic = _dimerized(phi)
    P, e = _one_body(phi=phi)
    i0 = 200
    assert float(np.real(ic.e0)) == pytest.approx(e, abs=1e-5)
    for p in range(2):
        assert complex(ic.vev("N", p)) == pytest.approx(
            P[i0 + p, i0 + p], abs=1e-4)
        for r in (1, 2, 3, 5):
            assert complex(ic.correlator("Cdag", p, "C", r)) == pytest.approx(
                P[i0 + p, i0 + p + r], abs=1e-4)


@needs_v3
def test_v3_window_closure_matches_free_fermions():
    """S(x,t=0) = <Cdag_x C_0>, closed over a window whose bonds inside a
    cell and between cells may differ."""
    ic = _dimerized(np.pi / 2)
    P, _e = _one_body(phi=np.pi / 2)
    i0, xs = 200, [-3, -2, -1, 0, 1, 2, 3]
    _t, _x, S = ic._session3.td_dynamical_correlator_window(
        4, "Cdag", "C", 0.1, 1, xs, 40, 1e-10, 50, False, 0)
    assert np.allclose(np.array(S).reshape(-1),
                       [P[i0 + x, i0] for x in xs], atol=1e-4)


# -- the noise term of the growth loop --------------------------------------

def test_noise_split_keeps_the_leading_states_of_both_density_matrices():
    """U and V span the leading eigenvectors of rho + noise*drho of their own
    side, for a complex wavefunction, so that theta = U S V still reads V as
    the right states and not as their conjugates."""
    rng = np.random.default_rng(5)
    d, chan, keep, noise = 5, 3, 2, 0.3
    iL, iR = Index(d), Index(d)
    wL, wR = Index(chan), Index(chan)
    th = _crandn(rng, d, d)
    WL, WR = _crandn(rng, d, d, chan), _crandn(rng, d, d, chan)
    U, _S, V, _purity = idmrg._noise_perturbed_split(
        ITensor((iL, iR), th), [iL], [iR], 0.0, keep, noise,
        None, None, None, ITensor((iL, iL.prime(), wL), WL),
        None, None, None, ITensor((iR, iR.prime(), wR), WR))

    def projector(theta, W):
        """on the group of the first index of theta"""
        rho = theta @ theta.conj().T
        t = np.einsum("iow,ij->ojw", W, theta).reshape(d, -1)
        drho = t @ t.conj().T
        rho = rho / np.trace(rho) + noise * drho / np.trace(drho)
        v = np.linalg.eigh(rho)[1][:, -keep:]
        return v @ v.conj().T

    u, v = np.asarray(U.array), np.asarray(V.array).T
    assert np.allclose(u @ u.conj().T, projector(th, WL), atol=1e-10)
    assert np.allclose(v @ v.conj().T, projector(th.T, WR), atol=1e-10)
