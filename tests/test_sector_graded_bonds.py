"""The bond bases of a sector state on itensor_version="python" are graded
by the charges of the sector (pyitensor/grading.py).

A conserved sector on "python" is dense storage plus a charge penalty,
which holds the state in its sector but not the bases of its bonds. The
dense SVD of a two-site tensor rotates every group of equal singular
values, the Schmidt values of a symmetric state are degenerate across
charge blocks (a spin multiplet holds every S^z), and the truncation cuts
through such a group: the kept left basis is then not closed under the
charge. Measured before the fix on the head of the NRG hand-over (one
spin on 7 Wilson sites, Nf = 8, 2Sz = 0, maxm 64, 20 sweeps), with
bond_leak below: 4.1e-5 at JK = 0.3 lambda_factor(4), 9.5e-7 at 0.4 and
1.3e-6 at 0.5, and nrgmps.head_tail_poles stopped at graded_basis or at
the check of the start shell. Since the fix every variational solve of a
sector ends with the pass of grading.py (Chain._grade), which brings the
state to a form with charge eigenstates as bond bases, and the leak is at
the rounding (1e-13).

bond_leak shares no code with grading.py: it reads the site tensors.
"""
import copy

import numpy as np
import pytest

from dmrgpy import nrgmps, spinchain, ysr
from dmrgpy.pyitensor import backend as bk
from dmrgpy.pyitensor import chain as pychain
from dmrgpy.pyitensor import grading as gr
from dmrgpy.pyitensor import sector as sectortk
from dmrgpy.pyitensor.chain import _mps_arrays_lpr
from dmrgpy.pyitensor.mpsalgebra import inner
from dmrgpy.pyitensor.sites import SiteX

LEAK_TOL = 1e-10  # 1e-13 measured, against 1e-6 to 4e-5 before the fix


def bond_leak(session, psi):
    """How far the left bond bases of psi are from closed under the
    charges of the sector of session: the largest ||(1 - P) Q |k>||^2
    over the bonds, the conserved charges Q of the block left of the
    bond and the left Schmidt vectors |k>, P being the projector on the
    left basis. Zero when every left basis is spanned by charge
    eigenstates. Computed as (P Q^2 P - (P Q P)^2)_kk from the site
    tensors, with Q and Q^2 carried from bond to bond."""
    names = tuple(k for k, _ in session.sector)
    psi = psi.copy()
    psi.normalize()
    Ms = [np.asarray(bk.to_host(M)) for M in _mps_arrays_lpr(psi)]
    X = Ms[0]
    Q1 = [np.zeros((1, 1)) for _ in names]
    Q2 = [np.zeros((1, 1)) for _ in names]
    worst = 0.0
    for b in range(len(Ms) - 1):
        a, d, r = X.shape
        U, S, Vh = np.linalg.svd(X.reshape(a*d, r), full_matrices=False)
        A = U.reshape(a, d, -1)
        X = np.tensordot(S[:, None]*Vh, Ms[b + 1], axes=(1, 0))
        q = np.array([session.sites.state_charge(b + 1, st, names)
                      for st in range(1, d + 1)], dtype=float)
        for k in range(len(names)):
            qs = q[:, k][None, :, None]
            QA = np.tensordot(Q1[k], A, axes=(1, 0))
            T1 = QA + qs*A
            T2 = np.tensordot(Q2[k], A, axes=(1, 0)) + 2*qs*QA + qs**2*A
            Q1[k] = np.tensordot(A.conj(), T1, axes=([0, 1], [0, 1]))
            Q2[k] = np.tensordot(A.conj(), T2, axes=([0, 1], [0, 1]))
            leak = np.real(np.diag(Q2[k] - Q1[k] @ Q1[k]))
            worst = max(worst, float(np.max(leak)))
    return worst


def heisenberg(n, maxm, nsweeps=8):
    sc = spinchain.Spin_Chain([2]*n)
    sc.setup_python()
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i]*sc.Sx[i + 1] + sc.Sy[i]*sc.Sy[i + 1] \
            + sc.Sz[i]*sc.Sz[i + 1]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = maxm, nsweeps
    return sc


def nrg_head(jf):
    fc = ysr.spin_chain_on_metal(1, 7, JK=jf*ysr.lambda_factor(4.0),
                                 Lambda=4.0, itensor_version="python")
    fc.maxm, fc.nsweeps = 64, 20
    return fc


@pytest.mark.parametrize("jf", [0.3])
def test_the_nrg_head_is_graded_and_hands_over(jf, monkeypatch):
    """The chain of tests/test_nrgmps.py at jf=0.3. Before the
    fix the hand-over raised at 0.3 (the start shell 2.6e-2 off its
    blocks), at 0.4 (2S^z of the left basis 2.6e-8 off an integer) and
    at 0.5 on the parent commit (N off by 1.7e-6). The pass that grades
    the state removes its weight outside the sector and nothing else."""
    seen = {}
    settle = pychain.Chain._settle_in_sector

    def spy(self, wf, where, record=None):
        raw = wf.copy()  # the tensors of the sweeps, kept
        settle(self, wf, where, record)
        # by session: the solve makes clones of the chain too
        seen[id(self)] = raw, self._grading().last_loss
    monkeypatch.setattr(pychain.Chain, "_settle_in_sector", spy)
    fc = nrg_head(jf)
    c = copy.deepcopy(fc)
    c.set_conserved_sector(Nf=8, Sz=0)
    e = c.gs_energy()
    s = c._session
    assert s._grading().is_graded(s.wf0)
    assert bond_leak(s, s.wf0) < LEAK_TOL
    assert s._sector_deviation(s.wf0) < 1e-12
    raw, loss = seen[id(s)]
    raw.normalize()
    assert loss < 1e-8
    assert abs(inner(raw, s.wf0))**2/inner(s.wf0, s.wf0).real > 1.0 - 1e-8
    assert inner(raw, s.H, raw).real == pytest.approx(e, abs=1e-8)
    # the same state through the hand-over
    c.promote_to_dense()
    c.head_sector = dict(Nf=8, Sz=0)
    sh, ex = nrgmps.handover_shell(c, 2, Lambda=4.0)
    assert sh.info["chi"] == 64
    assert sh.info["off_block"] < 1e-8
    Nop, Szop = nrgmps.block_charges(c, 3)
    nrgmps.graded_basis(ex.block_matrix(Nop, 3), ex.block_matrix(Szop, 3),
                        tol=1e-10)  # GRADE_TOL is 1e-8
    # symmetric="auto" closes the basis under the flip at every 2Sz since
    # 2026-12-13, and the cut of this truncated head goes through spin
    # multiplets, so the hand-over joins a few flipped directions (64 to
    # 73 states over three couplings and three seeds)
    with pytest.warns(RuntimeWarning, match=r"holds \d+ states"):
        r = nrgmps.head_tail_poles(c, m=4, keep=200, task=False, solved=True)
    assert 64 <= r.chi <= 2*64
    assert 0.0 < r.missing_weight < 0.05*r.sum_rule


def test_a_cut_through_a_multiplet_keeps_the_bases_graded():
    """A Heisenberg chain at 2Sz = 0 with maxm far below its Schmidt
    rank: every cut goes through spin multiplets (2.8e-4 before the
    fix)."""
    sc = heisenberg(12, maxm=10)
    sc.set_conserved_sector(Sz=0)
    e = sc.gs_energy()
    s = sc._session
    assert max(M.shape[2] for M in _mps_arrays_lpr(s.wf0)) == 10
    assert s._grading().is_graded(s.wf0)
    assert bond_leak(s, s.wf0) < LEAK_TOL
    # truncated, so above the exact -5.142090632841 and close to it
    assert -5.1420907 < e < -5.13


@pytest.mark.filterwarnings("ignore:the DMRG ground state did not converge")
@pytest.mark.filterwarnings("ignore:excited_states. state")
def test_excited_states_and_the_cbe_route_end_graded():
    """The excited states the session solves, and the purified ones, which
    are sums of them split by the dense SVD (maxm cuts both here). The
    one-site CBE sweeps never split a two-site tensor, and their state is
    graded by the same pass."""
    for purify in (False, True):
        sc = heisenberg(8, maxm=12)
        sc.set_conserved_sector(Sz=0)
        energies, wfs = sc.get_excited_states(n=2, purify=purify)
        s = sc._session
        g = s._grading()
        assert len(wfs) == 2
        for w in wfs:
            assert g.is_graded(w.cpp_handle)
            assert bond_leak(s, w.cpp_handle) < LEAK_TOL
    cb = heisenberg(8, maxm=30)
    cb.dmrg_method = "CBE"
    cb.set_conserved_sector(Sz=0)
    e = cb.gs_energy()
    s = cb._session
    assert s._grading().is_graded(s.wf0)
    assert bond_leak(s, s.wf0) < LEAK_TOL
    ref = heisenberg(8, maxm=30)
    ref.set_conserved_sector(Sz=0)
    assert e == pytest.approx(ref.gs_energy(mode="ED"), abs=1e-7)


def test_grade_is_a_change_of_gauge_for_a_state_of_the_sector():
    """A graded state moved with dense SVDs loses its labels and keeps its
    span. grade() gives the labels back without changing the state, its
    norm or its centre, and refuses a state of another sector untouched."""
    sc = heisenberg(10, maxm=12)
    sc.set_conserved_sector(Sz=0)
    sc.gs_energy()
    s = sc._session
    g = s._grading()
    psi = s.wf0.copy()
    assert g.is_graded(psi) and psi.center == 1
    psi = psi*(0.3 - 0.4j)  # a norm of 1/2 and a phase, to be kept
    moved = psi.copy()
    moved.position(10)
    moved.position(4)
    assert not g.is_graded(moved)
    assert g.grade(moved)
    assert g.is_graded(moved) and moved.center == 4
    assert g.last_loss < 1e-12
    assert inner(psi, moved) == pytest.approx(inner(psi, psi), abs=1e-12)
    assert inner(moved, moved).real == pytest.approx(0.25*inner(s.wf0, s.wf0).real,
                                                     rel=1e-12)
    assert bond_leak(s, moved) < LEAK_TOL
    # a state of 2Sz = 2 has no weight at 2Sz = 0
    other = heisenberg(10, maxm=12)
    other.set_conserved_sector(Sz=2)
    other.gs_energy()
    wf = other._session.wf0.copy()
    before = [wf.A(i) for i in range(1, 11)]
    assert not g.grade(wf)
    assert g.last_loss == pytest.approx(1.0, abs=1e-12)
    assert all(wf.A(i) is before[i - 1] for i in range(1, 11))


def _block_matrix(rng):
    """A 12 x 14 matrix that is block diagonal after a permutation, three
    blocks, with singular values that are equal across the blocks."""
    sizes = [(5, 4), (3, 6), (4, 4)]
    svals = [[1.0, 0.5, 0.25], [1.0, 0.5, 0.25], [1.0, 0.25]]
    rkey = rng.permutation(np.repeat([7, -2, 30], [m for m, _ in sizes]))
    ckey = rng.permutation(np.repeat([7, -2, 30], [n for _, n in sizes]))
    M = np.zeros((12, 14), dtype=complex)
    for key, (m, n), sv in zip([7, -2, 30], sizes, svals):
        U, _ = np.linalg.qr(rng.standard_normal((m, m))
                            + 1j*rng.standard_normal((m, m)))
        V, _ = np.linalg.qr(rng.standard_normal((n, n))
                            + 1j*rng.standard_normal((n, n)))
        k = len(sv)
        rows, cols = np.nonzero(rkey == key)[0], np.nonzero(ckey == key)[0]
        M[np.ix_(rows, cols)] = (U[:, :k]*np.array(sv)) @ V[:, :k].conj().T
    return M, rkey, ckey


def _check_block_svd():
    rng = np.random.default_rng(5)
    M, rkey, ckey = _block_matrix(rng)
    dust = 1e-3*rng.standard_normal(M.shape)
    dust[rkey[:, None] == ckey[None, :]] = 0.0  # only outside the blocks
    out = {}
    for maxdim in (None, 4):
        U, Vh, s, keep, discarded, rep = gr.block_svd(
            bk.asarray(M + dust), rkey, ckey, cutoff=0.0, maxdim=maxdim)
        U, Vh = np.asarray(bk.to_host(U)), np.asarray(bk.to_host(Vh))
        assert s[:8] == pytest.approx([1, 1, 1, .5, .5, .25, .25, .25],
                                      abs=1e-13)
        assert keep == (4 if maxdim else len(s))
        # every kept vector lives in one block, with exact zeros elsewhere
        for k in range(keep):
            key = rkey[rep[k]]
            assert not np.any(U[rkey != key, k])
            assert not np.any(Vh[k, ckey != key])
        assert U.conj().T @ U == pytest.approx(np.eye(keep), abs=1e-13)
        assert Vh @ Vh.conj().T == pytest.approx(np.eye(keep), abs=1e-13)
        out[maxdim] = (U*s[:keep]) @ Vh
        if maxdim:  # the cut goes through the group at 0.5
            assert discarded == pytest.approx(
                (0.25 + 3*0.0625)/np.sum(s**2), rel=1e-12)
    # the dust outside the blocks is dropped, the blocks are reproduced
    assert out[None] == pytest.approx(M, abs=1e-13)
    return out


def test_block_svd_keeps_every_vector_in_one_block():
    _check_block_svd()


def _sector_state(sites, sector):
    psi = sectortk.sector_mps(sites, sector, 6, seed=1)
    psi.position(3)
    return psi


def _vec(psi, sites):
    T = psi.A(1)
    for i in range(2, psi.length() + 1):
        T = T*psi.A(i)
    arr = T.transpose_to([sites.si(i) for i in range(1, psi.length() + 1)])
    return np.asarray(bk.to_host(arr)).reshape(-1)


def test_the_grading_runs_on_jax():
    """block_svd and Grading.grade under backend.set_backend("jax"),
    against the NumPy run and against the dense vector of the state."""
    pytest.importorskip("jax", reason="the JAX backend needs jax installed")
    res = {}
    try:
        for name in ("numpy", "jax"):
            bk.set_backend(name)
            full = _check_block_svd()[None]
            sites = SiteX([2]*6, conserved=["Sz"])
            sector = [("Sz", 0)]
            g = gr.Grading(sites, sector)
            psi = _sector_state(sites, sector)
            v0 = _vec(psi, sites)
            assert not g.is_graded(psi)
            assert g.grade(psi) and g.is_graded(psi) and psi.center == 3
            v1 = _vec(psi, sites)
            assert v1 == pytest.approx(v0, abs=1e-12)
            res[name] = (full, v1)
    finally:
        bk.set_backend("numpy")
        bk.set_pad_bonds(None)
        bk.set_jit("auto")
    assert res["jax"][0] == pytest.approx(res["numpy"][0], abs=1e-12)
    assert np.abs(np.vdot(res["jax"][1], res["numpy"][1])) == \
        pytest.approx(np.vdot(res["numpy"][1], res["numpy"][1]).real,
                      abs=1e-10)
