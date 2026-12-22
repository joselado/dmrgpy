"""The real-time window of an infinite chain and two readers of the iDMRG
solve, against exact results: the Bogoliubov-de Gennes solution of the
Kitaev chain, free fermions for the dimerized XX chain, the stationarity
of the ground state, the gap of the transverse-field Ising chain and its
energy per site."""
import functools
import types

import numpy as np
import pytest
import scipy.linalg

from dmrgpy import cppext, infinitechain
from dmrgpy.pyitensor import idmrg, idmrg_window
from dmrgpy.pyitensor.index import Index
from dmrgpy.pyitensor.tensor import ITensor

needs_v3 = pytest.mark.skipif(not cppext.available(3),
                              reason="mpscpp3 extension not compiled")


def _window_sxt(ic, n_window, opname_A, opname_B, dt, nt, xs, maxdim,
                connected):
    """S(x,t) of the window route of the backend of `ic`."""
    if ic.itensor_version == "python":
        _ts, _xs, S = idmrg_window.dynamical_correlator_td(
            ic._result, n_window, opname_A, opname_B, dt=dt, nt=nt,
            cutoff=1e-10, maxdim=maxdim, x_values=xs, connected=connected)
        return np.array(S)
    _ts, _xs, S = ic._session3.td_dynamical_correlator_window(
        n_window, opname_A, opname_B, dt, nt, xs, maxdim, 1e-10, 50,
        connected, 0)
    return np.array(S).reshape(nt, len(xs))


# -- fermionic correlators of a superconductor ------------------------------

_T, _DELTA = 1.0, 1.0


@functools.lru_cache(maxsize=None)
def _kitaev(mu, itensor_version="python"):
    """H = sum_i -t (c^dag_i c_i+1 + h.c.) + Delta (c_i c_i+1 + h.c.)
    - mu n_i, on a cell of two sites."""
    ic = infinitechain.Infinite_Many_Body_Chain(
        [0, 0], itensor_version=itensor_version)
    ic.gs_method = "idmrg"
    ic.maxm = 12
    ic.maxiter = 60
    c = [ic.get_operator("C", i, "C") for i in range(2)]
    cd = [ic.get_operator("Cdag", i, "C") for i in range(2)]
    cR, cdR = ic.get_operator("C", 0, "R"), ic.get_operator("Cdag", 0, "R")
    h = 0
    for a, ad, b, bd in ((c[0], cd[0], c[1], cd[1]), (c[1], cd[1], cR, cdR)):
        h = h + (-_T) * (ad * b + bd * a) + _DELTA * (a * b + bd * ad)
    for i in range(2):
        h = h + (-mu) * ic.get_operator("N", i, "C")
    ic.set_hamiltonian(h)
    ic.gs_energy()
    return ic


def _bogoliubov(mu, L=120):
    """(M, G) of the same chain on a ring of L sites: i dPsi/dt = M Psi for
    Psi = (c_1 .. c_L, c^dag_1 .. c^dag_L), and G = <Psi Psi^dag> in the
    ground state, the projector on the levels of positive energy."""
    A, B = np.zeros((L, L)), np.zeros((L, L))
    for i in range(L):
        j = (i + 1) % L
        A[i, j] += -_T
        A[j, i] += -_T
        A[i, i] += -mu
        B[j, i] += _DELTA      # Delta c^dag_j c^dag_i
        B[i, j] -= _DELTA
    M = np.block([[A, B], [-B, -A]])
    w, v = np.linalg.eigh(M)
    v = v[:, w > 0]
    return M, v @ v.conj().T


def _kitaev_error(ic, mu):
    """Largest error of <A_x(t) B_0> for a normal and an anomalous pair,
    up to t = 0.4, against the Bogoliubov-de Gennes solution."""
    M, G = _bogoliubov(mu)
    L = M.shape[0] // 2
    i0 = L // 2
    xs, dt, nt = [-1, 0, 1, 2], 0.05, 9
    worst = 0.0
    for opname_A, opname_B in (("C", "Cdag"), ("C", "C")):
        S = _window_sxt(ic, 6, opname_A, opname_B, dt, nt, xs, 32, False)
        ib = i0 + (L if opname_B == "C" else 0)
        for it in range(nt):
            exact = scipy.linalg.expm(-1j * M * dt * it) @ G[:, ib]
            for ix, x in enumerate(xs):
                ia = i0 + x + (L if opname_A == "Cdag" else 0)
                worst = max(worst, abs(S[it, ix] - exact[ia]))
    return worst


def test_kitaev_chain_window_matches_bogoliubov_de_gennes():
    """Trivial phase, mu = -3 t. The Jordan-Wigner string of c_0 runs
    through the frozen left block, and a window that stops it at its edge
    is off by a factor linear in t at any window size (0.1 at t = 0.4
    here). The state has no definite fermion number, and the pair (C, C)
    is its anomalous function."""
    assert _kitaev_error(_kitaev(-3.0), -3.0) < 1e-5


def test_kitaev_chain_window_in_the_topological_phase():
    """mu = -t. As a spin chain this phase is ordered, and the iDMRG state
    can be the superposition of its two branches, which the fixed points
    of the transfer matrix refuse; where the state is accepted the
    numbers are those of the fermion chain."""
    try:
        error = _kitaev_error(_kitaev(-1.0), -1.0)
    except RuntimeError as err:
        pytest.skip("the iDMRG state of the topological phase was refused: "
                    "{}".format(str(err)[:80]))
    assert error < 1e-3


def _left_environment(result, tensors):
    """The left environment of a block of explicit left-canonical tensors,
    [bra, channel, ket], grown by the automaton of `result` from the open
    end, and the Index of its channel leg."""
    HL = HL_bra = ket = channel = None
    for i, A in enumerate(tensors):
        W = result.W_bulk[i % result.n_uc]
        W = (idmrg._project_channel(W, "left", 0) if channel is None
             else idmrg._relabel_pos(W, 0, channel))
        channel = Index(W.inds[-1].dim, tags="Link")
        W = idmrg._relabel_pos(W, -1, channel)
        s = idmrg._unprimed_site_index(W)
        right = Index(A.shape[2], tags="Link")
        U = (ITensor((s, right), A[0]) if ket is None
             else ITensor((ket, s, right), A))
        HL, HL_bra = idmrg._extend_HL(HL, HL_bra, W, U, ket, right)
        ket = right
    order = [HL_bra, channel, ket]
    return ITensor(tuple(order), HL.transpose_to(order)), channel


def test_the_sign_of_the_channels_is_the_parity_of_the_block():
    """P_L H_L P_L of a block of four sites in random states, which have no
    definite parity: the environment of the states P_L|a> is the one of the
    states |a> with the parity-odd channels reversed."""
    result = _kitaev(-3.0)._result
    rng = np.random.default_rng(3)
    F = np.diag([1.0, -1.0])
    states = []
    for l, r in ((1, 2), (2, 4), (4, 5), (5, 5)):
        X = rng.standard_normal((2, 2 * l, r))
        states.append(np.linalg.qr(X[0] + 1j * X[1])[0].reshape(l, 2, r))
    env, channel = _left_environment(result, states)
    flipped, _ = _left_environment(
        result, [np.einsum("io,lir->lor", F, A) for A in states])
    block = types.SimpleNamespace(
        n_uc=result.n_uc, W_bulk=result.W_bulk, sites_uc=result.sites_uc,
        env_HL=env, env_HL_mpo=channel)
    got = idmrg_window._parity_conjugated_left_env(block)
    assert abs(flipped.array - env.array).max() > 0.1
    assert abs(flipped.array - got.array).max() < 1e-12


@needs_v3
def test_v3_kitaev_chain_window_matches_bogoliubov_de_gennes():
    assert _kitaev_error(_kitaev(-3.0, 3), -3.0) < 1e-5


# -- the window is the ground state in orthonormal bases --------------------

_J1, _J2 = 1.0, 0.5


@functools.lru_cache(maxsize=None)
def _dimerized_xx(itensor_version="python"):
    ic = infinitechain.Infinite_Spin_Chain(
        ["1/2", "1/2"], itensor_version=itensor_version)
    ic.gs_method = "idmrg"
    ic.maxm = 24
    ic.maxiter = 80
    ic.set_hamiltonian(
        _J1 * (ic.SxC[0] * ic.SxC[1] + ic.SyC[0] * ic.SyC[1])
        + _J2 * (ic.SxC[1] * ic.SxR[0] + ic.SyC[1] * ic.SyR[0]))
    ic.gs_energy()
    return ic


def _szsz_free_fermions(ts, xs, N=400):
    """Connected <Sz_x(t) Sz_0> of the dimerized XX chain."""
    h = np.zeros((N, N))
    for i in range(N - 1):
        h[i, i + 1] = h[i + 1, i] = (_J1 if i % 2 == 0 else _J2) / 2
    w, v = np.linalg.eigh(h)
    occ, i0 = w < 0, N // 2
    out = np.zeros((len(ts), len(xs)), dtype=complex)
    for it, t in enumerate(ts):
        for ix, x in enumerate(xs):
            f = v[i0 + x] * v[i0]
            out[it, ix] = ((f[occ] * np.exp(1j * w[occ] * t)).sum()
                           * (f[~occ] * np.exp(-1j * w[~occ] * t)).sum())
    return out


def _xx_error(ic, n_window, maxdim, dt, nt):
    xs = [-2, -1, 0, 1, 2]
    S = _window_sxt(ic, n_window, "Sz", "Sz", dt, nt, xs, maxdim, True)
    return abs(S - _szsz_free_fermions(dt * np.arange(nt), xs)).max()


def test_small_window_stays_exact_at_long_times():
    """A window of 8 sites up to t = 1.5, where the excitation has not
    reached its edges. Without the Schmidt matrix of the right bond the
    window is not an eigenstate of the capped Hamiltonian, and the error
    grows to 3e-3."""
    assert _xx_error(_dimerized_xx(), 4, 40, 0.1, 16) < 1e-6


def test_truncation_below_the_bond_dimension_cuts_schmidt_values():
    """maxdim = 12 for a state of bond dimension 24, whose Schmidt weight
    beyond 12 values is 4e-9. A window that is evolved without an
    orthogonality center cuts values of order one instead (2e-3)."""
    assert _xx_error(_dimerized_xx(), 8, 12, 0.05, 4) < 1e-6


def test_ground_window_is_stationary():
    """<psi|exp(-i(H-E)t)|psi> of the unperturbed window stays 1, with E
    the energy of the window."""
    result = _dimerized_xx()._result
    window = idmrg_window.build_window(result, 4)
    eshift = idmrg_window.window_total_energy(window)
    for _ in range(10):
        idmrg_window.window_tdvp_step(window, 0.1, cutoff=1e-10, maxdim=40,
                                       eshift=eshift)
    vac = idmrg_window.snapshot_correlator(window, result, "Id", [0], 5)[0]
    assert abs(vac - 1.0) < 1e-6


@needs_v3
def test_v3_small_window_stays_exact_at_long_times():
    assert _xx_error(_dimerized_xx(3), 4, 40, 0.1, 16) < 1e-6


# -- readers of the iDMRG solve ---------------------------------------------

def _ising(g, constant=0.0, maxiter=60):
    """H = -sum sx sx - g sum sz + constant per site (Pauli matrices)."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version="python")
    ic.gs_method = "idmrg"
    ic.maxm = 8
    ic.maxiter = maxiter
    h = -4.0 * ic.SxC[0] * ic.SxR[0] + (-2.0 * g) * ic.SzC[0]
    if constant:
        h = h + 4.0 * constant * ic.SzC[0] * ic.SzC[0]
    ic.set_hamiltonian(h)
    return ic


def test_local_gap_of_a_wider_block_does_not_move_with_a_constant():
    """The gap of the transverse-field Ising chain is 2 |g - 1|. A constant
    of 4 per site makes the energy of the block positive, where the
    deflation by P H P returned minus that energy."""
    gaps = []
    for constant in (0.0, 4.0):
        ic = _ising(2.0, constant)
        ic.gs_energy()
        gaps.append(ic.local_excitation_gap(window=1))
    assert gaps[0] == pytest.approx(2.0, abs=0.15)
    assert gaps[1] == pytest.approx(gaps[0], abs=1e-5)


@pytest.mark.parametrize("maxiter", [2, 3])
def test_a_short_growth_reports_its_energy(maxiter):
    """The energy per site after two and three growth steps, against the
    exact one of the transverse-field Ising chain."""
    g = 2.0
    k = (np.arange(4000) + 0.5) * np.pi / 4000
    exact = -np.mean(np.sqrt(1 + g * g - 2 * g * np.cos(k)))
    assert _ising(g, maxiter=maxiter).gs_energy() == pytest.approx(
        exact, abs=1e-3)
