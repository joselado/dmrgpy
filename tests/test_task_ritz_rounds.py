"""TASK with expand_rounds="auto" (pyitensor/task.py, expansion_rounds):
from the second round on, the expansion of the tangent space is fed by the
residuals of the Ritz vectors that carry the curve, and the rounds stop
when the curve on es stops moving. The integer rounds of expand_bonds
feed only B|GS> and H P B|GS>, and once those are inside the space they
add nothing more. The change of the curve between the last two rounds is
the certificate of the expansion; it does not see the error of the ground
state itself (docs/task_sketched_expansion_plan.md), which the guard on the
state reads from its energy variance (task.state_guard).

The reference is a Lanczos of the exact sparse Hamiltonian from its exact
ground state, with full reorthogonalization, at the broadening of TASK.
"""
import warnings

import numpy as np
import pytest
import scipy.sparse.linalg as sla

from dmrgpy import cppext, fermionchain, spinchain, taskdmrg
from dmrgpy.pyitensor import task

DELTA = 0.1
ES = np.linspace(-0.5, 6.0, 131)


def j1j2(n, version, maxm, J2=0.3):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i]*sc.Sx[i + 1] + sc.Sy[i]*sc.Sy[i + 1] \
            + sc.Sz[i]*sc.Sz[i + 1]
    for i in range(n - 2):
        h = h + J2*(sc.Sx[i]*sc.Sx[i + 2] + sc.Sy[i]*sc.Sy[i + 2]
                    + sc.Sz[i]*sc.Sz[i + 2])
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps, sc.cutoff = maxm, 12, 1e-12
    return sc


def hubbard(norb, version, maxm, U=2.0):
    """The Hubbard chain at half filling on Spinful_Fermionic_Chain, whose
    up and down orbitals sit on interleaved sites, so every hopping skips
    a site."""
    fc = fermionchain.Spinful_Fermionic_Chain(norb, itensor_version=version)
    h = 0
    for i in range(norb - 1):
        h = h + fc.Cdagup[i]*fc.Cup[i + 1] + fc.Cdagdn[i]*fc.Cdn[i + 1]
    h = h + h.get_dagger()
    for i in range(norb):
        h = h + U*(fc.Nup[i] - 0.5)*(fc.Ndn[i] - 0.5)
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps, fc.cutoff = maxm, 16, 1e-12
    return fc


def exact_curve(chain, B, nsteps=300, delta=DELTA):
    """<GS|B^dag delta(w - H + E0) B|GS> on ES, broadened by delta, from the
    sparse matrices of the chain's ED object."""
    ed = chain.get_ED_obj()
    H = ed.get_operator(chain.hamiltonian).tocsr()
    e, v = sla.eigsh(H, k=2, which="SA", tol=1e-13)
    o = np.argsort(e)
    e, v = e[o], v[:, o]
    assert e[1] - e[0] > 1e-6  # a unique ground state
    g = v[:, 0]
    b = ed.get_operator(B).tocsr() @ g
    b = b - g*np.vdot(g, b)
    nb = np.linalg.norm(b)
    Q, al, be = [b/nb], [], []
    for _ in range(nsteps):
        w = H @ Q[-1] - e[0]*Q[-1]
        al.append(np.vdot(Q[-1], w).real)
        for _ in range(2):
            for q in Q:
                w = w - q*np.vdot(q, w)
        bb = np.linalg.norm(w)
        if bb < 1e-12:
            break
        be.append(bb)
        Q.append(w/bb)
    m = len(al)
    ws, U = np.linalg.eigh(np.diag(al) + np.diag(be[:m - 1], 1)
                           + np.diag(be[:m - 1], -1))
    lor = delta/(np.pi*((ES[:, None] - ws[None, :])**2 + delta**2))
    return lor @ (nb**2*np.abs(U[0])**2)


def task_curve(chain, B, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        _, y, info = chain.get_dynamical_correlator(
            submode="TASK", name=(B.get_dagger(), B), es=ES, delta=DELTA,
            nkry=100, return_poles=True, **kw)
    return np.real(y), info


def error(y, ref):
    return np.max(np.abs(y - ref))/np.max(np.abs(ref))


@pytest.mark.parametrize("version", ["python", 3])
def test_ritz_rounds_reach_ed_where_the_old_feeds_stall(version):
    """The middle spin of a 12-site J1-J2 chain at maxm=8. Plain TASK is
    0.27 of the peak off the exact curve, and the integer rounds of the
    expansion stop at 0.14 after any number of rounds, since B|GS> and
    H b are then inside the space (2103 to 2267 of 4095 states). The Ritz
    feeds reach 9.4e-4, the error of the state itself (the exact spectrum
    of B on the truncated state is 8.4e-4 off), at 3071 states, so the
    space is not full: what moves the curve is the feed."""
    sc = j1j2(12, version, 8)
    sc.gs_energy()
    B = sc.Sz[6]
    ref = exact_curve(sc, B)
    plain, _ = task_curve(sc, B, variance=False)
    rounds, _ = task_curve(sc, B, expand_bonds=8, expand_rounds=4)
    auto, info = task_curve(sc, B, expand_bonds=8, expand_rounds="auto")
    assert error(plain, ref) > 0.2
    assert error(rounds, ref) > 0.1
    assert error(auto, ref) < 2e-3
    r = info["rounds"]
    assert r["converged"] and r["change"] < task.EXPAND_TOL
    assert info["dimension"] < 4095


@pytest.mark.parametrize("version", ["python", 3])
def test_ritz_rounds_on_the_interleaved_hubbard_chain(version):
    """c^dag_up of a middle orbital of the Hubbard chain of 6 orbitals
    (U = 2, every hopping skips a site) at maxm=20: plain TASK is 1.2e-2
    of the peak off the exact curve, and the rounds give 3.2e-3, the error
    of the state itself, on both backends and over three solves each.
    This is the second model of the agreement with ED; two integer rounds
    reach the same here, so the feed itself is pinned by the J1-J2 test
    above only."""
    fc = hubbard(6, version, 20)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        fc.gs_energy()
    B = fc.Cdagup[3]
    ref = exact_curve(fc, B)
    plain, _ = task_curve(fc, B, variance=False)
    auto, info = task_curve(fc, B, expand_bonds=16, expand_rounds="auto")
    assert error(plain, ref) > 8e-3
    assert error(auto, ref) < 5e-3
    r = info["rounds"]
    assert r["converged"] and r["change"] < task.EXPAND_TOL


@pytest.mark.parametrize("version", ["python", 3])
@pytest.mark.parametrize("model", ["j1j2", "hubbard"])
def test_ritz_rounds_at_16_sites(model, version):
    """16 sites, where the rounds fill 26879 or 20479 of 65535 states. On
    the J1-J2 chain at maxm=16 plain TASK is 9.5e-2 of the peak off, two
    integer rounds 5.2e-2, and the rounds 2.2e-4; on the Hubbard chain of 8
    orbitals at maxm=32 plain TASK is 2.3e-2 off and the rounds 1.3e-3,
    where the exact spectrum of B on the state is 7.1e-4 off ("python",
    d22), and two integer rounds give 2.6e-3, so on this model the case
    checks the agreement, not the feed. Full suite only."""
    if model == "j1j2":
        chain = j1j2(16, version, 16)
        B = chain.Sz[8]
        kw, bound = dict(expand_bonds=16), 1e-3
    else:
        chain = hubbard(8, version, 32)
        B = chain.Cdagup[4]
        kw, bound = dict(expand_bonds=16), 4e-3
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        chain.gs_energy()
    ref = exact_curve(chain, B)
    plain, _ = task_curve(chain, B, variance=False)
    auto, info = task_curve(chain, B, expand_rounds="auto", **kw)
    assert error(plain, ref) > 1.5e-2
    assert error(auto, ref) < bound
    assert info["rounds"]["converged"]
    assert info["dimension"] < 65535


@pytest.mark.parametrize("version", ["python", 3])
def test_a_small_expand_bonds_does_not_certify_a_bad_curve(version):
    """A round adds at most k directions per bond and moves the curve by
    about what they can, so the stop of the rounds follows k
    (task.EXPAND_FULL_BONDS). The middle spin of a 16-site J1-J2 chain at
    maxm=16: with one tolerance for every k the rounds ended converged
    0.042 off ED at k = 2, after a last change of 5.5e-3, where k = 16
    reaches 1.5e-4. Now the call is within 1e-2 or warns."""
    sc = j1j2(16, version, 16)
    sc.gs_energy()
    B = sc.Sz[8]
    ref = exact_curve(sc, B)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        _, y, info = sc.get_dynamical_correlator(
            submode="TASK", name=(B.get_dagger(), B), es=ES, delta=DELTA,
            nkry=100, return_poles=True, expand_bonds=2,
            expand_rounds="auto")
    if error(np.real(y), ref) > 1e-2:
        assert not info["rounds"]["converged"]
        assert taskdmrg.TaskRoundsWarning in [type(x.message) for x in w]


def test_the_certificate_does_not_see_the_state():
    """The end orbital of a 12-site interleaved Hubbard chain at maxm=16,
    where the state is the limit: the exact spectrum of B on the truncated
    state (pad_bonds="full", the whole Hilbert space) is 2.5e-2 to 5.9e-2
    of the peak off the exact curve over ten solves on both backends. The
    rounds converge, with a change of 5e-6 to 4.3e-3 between the last two,
    and their curve stays at the error of the state, 6 to 5000 times that
    change. So the change certifies the expansion, and it is not an error
    bound."""
    fc = hubbard(6, "python", 16)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        fc.gs_energy()
    B = fc.Cdagup[0]
    ref = exact_curve(fc, B)
    floor, _ = task_curve(fc, B, pad_bonds="full")
    auto, info = task_curve(fc, B, expand_bonds=16, expand_rounds="auto")
    r = info["rounds"]
    assert r["converged"] and r["change"] < task.EXPAND_TOL
    assert error(floor, ref) > task.EXPAND_TOL
    assert error(auto, ref) > max(3*r["change"], task.EXPAND_TOL)
    assert abs(error(auto, ref) - error(floor, ref)) < 0.2*error(floor, ref)
    assert r["state_ok"] is False  # the guard on the state sees it


@pytest.mark.parametrize("version", ["python", 3])
@pytest.mark.parametrize("model", ["hubbard", "j1j2"])
def test_the_rounds_warn_on_a_state_they_cannot_cure(model, version):
    """The guard on the ground state (task.state_guard), one case per
    side. On the interleaved Hubbard chain of 6 orbitals at maxm=8 the
    rounds converge on the exact spectrum of B on the truncated state,
    0.22 of the peak off the exact curve, and before the guard the call
    was silent (v3, three of three solves). The guard reads the energy
    variance of the state, which must equal <H^2> - <H>^2 of the chain's
    own state, and the call warns. On the J1-J2 chain at maxm=8 the
    rounds cure the curve, 0.27 off plain, to below 2e-3, and the call
    stays silent."""
    if model == "hubbard":
        c = hubbard(6, version, 8)
        B = c.Cdagup[3]
    else:
        c = j1j2(12, version, 8)
        B = c.Sz[6]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        c.gs_energy()
    ref = exact_curve(c, B)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        _, y, info = c.get_dynamical_correlator(
            submode="TASK", name=(B.get_dagger(), B), es=ES, delta=DELTA,
            nkry=100, return_poles=True, expand_bonds=16,
            expand_rounds="auto")
    kinds = [type(x.message) for x in w]
    r = info["rounds"]
    H = c.hamiltonian
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        variance = np.real(c.vev(H*H) - c.vev(H)**2)
    assert r["state_variance"] == pytest.approx(variance, rel=1e-6)
    if model == "hubbard":
        assert error(np.real(y), ref) > 0.1
        assert r["converged"]  # the rounds alone would be silent
        assert taskdmrg.TaskRoundsWarning in kinds
        assert r["state_ok"] is False and r["warning"] is not None
    else:
        assert error(np.real(y), ref) < 2e-3
        assert taskdmrg.TaskRoundsWarning not in kinds
        assert taskdmrg.TaskPoleWarning not in kinds
        assert r["state_ok"] is True and r["warning"] is None


@pytest.mark.parametrize("version", ["python", 3])
def test_the_rounds_warn_on_a_lanczos_that_has_not_converged(version):
    """The Krylov check of the rounds (task.krylov_change). On the
    Hubbard chain of 6 orbitals at U = 8 and maxm=16 the rounds fill most
    of the Hilbert space, where the variance of a pole cannot see the
    Lanczos error, and at delta = 0.05 a Lanczos of 60 steps leaves the
    curve about 0.1 of the peak off ED: the call warns. At nkry=300 the
    curve is at the error of the state, 1.4e-3, and the check passes."""
    fc = hubbard(6, version, 16, U=8.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        fc.gs_energy()
    B = fc.Cdagup[3]
    ref = exact_curve(fc, B, delta=0.05)
    out = {}
    for nkry in (60, 300):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            _, y, info = fc.get_dynamical_correlator(
                submode="TASK", name=(B.get_dagger(), B), es=ES, delta=0.05,
                nkry=nkry, return_poles=True, expand_bonds=16,
                expand_rounds="auto")
        out[nkry] = (error(np.real(y), ref), info["rounds"],
                     [type(x.message) for x in w])
    err, r, kinds = out[60]
    assert err > 1e-2
    assert r["krylov_ok"] is False and r["state_ok"] is True
    assert taskdmrg.TaskRoundsWarning in kinds
    err, r, kinds = out[300]
    assert err < 5e-3
    assert r["krylov_ok"] is True and r["state_ok"] is True
    assert taskdmrg.TaskRoundsWarning not in kinds


def test_a_pair_the_symmetry_forbids_is_not_warned():
    """Cdag_up with Cdag_dn on the Hubbard chain: the conserved S^z puts
    A^dag|GS> and B|GS> in different sectors, so the correlator is exactly
    zero, and on a poor state (maxm=8) the curve of the rounds is noise
    with weights of single poles that cancel. It is marked vanishing and
    not warned, while its certificate stays as it is: the guard on the
    state still fails there."""
    fc = hubbard(6, "python", 8)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        fc.gs_energy()
    A, B = fc.Cdagup[2], fc.Cdagdn[3]
    ed = fc.get_ED_obj()
    H = ed.get_operator(fc.hamiltonian).tocsr()
    e, v = sla.eigsh(H, k=1, which="SA", tol=1e-13)
    g = v[:, 0]
    a = ed.get_operator(A.get_dagger()).tocsr() @ g
    b = ed.get_operator(B).tocsr() @ g
    for x in (b, H @ b, H @ (H @ b)):
        assert abs(np.vdot(a, x)) < 1e-12
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        _, y, info = fc.get_dynamical_correlator(
            submode="TASK", name=(A, B), es=ES, delta=DELTA, nkry=100,
            return_poles=True, expand_bonds=16, expand_rounds="auto")
    r = info["rounds"]
    assert np.max(np.abs(y)) < 1e-4/(np.pi*DELTA)
    assert r["vanishing"] is True and r["state_ok"] is False
    assert taskdmrg.TaskRoundsWarning not in [type(x.message) for x in w]


def _random_mps(dims, chis, seed=3):
    rng = np.random.default_rng(seed)
    bonds = [1] + list(chis) + [1]
    return [rng.normal(size=(bonds[l], d, bonds[l + 1]))
            for l, d in enumerate(dims)]


def _state(Ms):
    psi = np.ones((1, 1))
    for M in Ms:
        psi = np.tensordot(psi, M, axes=(1, 0)).reshape(-1, M.shape[2])
    return psi.ravel()


@pytest.mark.parametrize("complex_h", [False, True])
def test_the_two_site_variance_is_that_of_dense_vectors(complex_h):
    """||P^{2perp} H|T>||^2 of a stack of two complex tangent vectors, with
    H|T> a dense vector and the two-site projector of every bond written
    out from the isometries: A on the left of the bond, B on its right,
    and nothing of the kept spaces of A_l and B_{l+1}."""
    rng = np.random.default_rng(8)
    dims, chis = [2, 3, 2, 2, 3], [2, 4, 4, 3]
    rand = lambda *sh: rng.normal(size=sh) + 1j*rng.normal(size=sh)
    ws_, Ws = [1, 3, 3, 3, 3, 1], []
    for l, d in enumerate(dims):
        X = rand(ws_[l], d, d, ws_[l + 1])
        X = X if complex_h else X.real
        Ws.append(0.5*(X + X.conj().transpose(0, 2, 1, 3)))
    ts = task.TangentSpace(_random_mps(dims, chis), Ws)
    n, L = int(np.prod(dims)), len(dims)
    H = np.ones((1, 1, 1))
    for W in Ws:                            # W[left, out, in, right]
        H = np.einsum("abw,wcdz->acbdz", H, W)
        H = H.reshape(H.shape[0]*H.shape[1], -1, H.shape[-1])
    H = H[:, :, 0]
    V = np.array([ts.flat(ts.gauge([rand(*a.shape) for a in ts.As]))
                  for _ in range(2)])
    ref = np.zeros(2)
    for k in range(2):
        T = ts.unflat(V[k])
        v = H @ sum(_state(ts.As[:l] + [T[l]] + ts.Bs[l + 1:]).reshape(n)
                    for l in range(L))
        for l in range(L - 1):
            left, right = np.ones((1, 1)), np.ones((1, 1))
            for A in ts.As[:l]:
                left = np.einsum("xa,asb->xsb", left, A)
                left = left.reshape(-1, A.shape[2])
            for B in ts.Bs[:l + 1:-1]:
                right = np.einsum("asb,by->asy", B, right)
                right = right.reshape(B.shape[0], -1)
            a, d = ts.As[l].shape[:2]
            c = ts.Bs[l + 1].shape[2]*dims[l + 1]
            y = np.einsum("xa,xsy,by->asb", left.conj(),
                          v.reshape(left.shape[0], -1, right.shape[1]),
                          right.conj()).reshape(a*d, c)
            A = ts.As[l].reshape(a*d, -1)
            B = ts.Bs[l + 1].reshape(-1, c)
            y = y - A @ (A.conj().T @ y)
            y = y - (y @ B.conj().T) @ B
            ref[k] += np.linalg.norm(y)**2
    assert min(ref) > 1e-3
    assert ts.two_site_variances(V) == pytest.approx(ref, rel=1e-10)


def test_a_ritz_feed_keeps_the_state_and_adds_its_residual():
    """A random MPS and a random Hermitian MPO: a Ritz vector of
    P(H-E0)P fed to expand() adds directions, the state, E0 and both gauge
    relations do not change, and the two-site part of its residual, which
    is what the feed asks for, falls once its directions are in the space
    (the Ritz vector of the larger space at the same pole)."""
    rng = np.random.default_rng(5)
    dims, chis = [2, 3, 3, 2, 3, 2], [2, 3, 3, 3, 2]
    Ms = _random_mps(dims, chis)
    ws_ = [1, 3, 3, 3, 3, 3, 1]
    Ws = []
    for l, d in enumerate(dims):
        X = rng.normal(size=(ws_[l], d, d, ws_[l + 1]))
        Ws.append(0.5*(X + X.transpose(0, 2, 1, 3)))
    Wb = [np.eye(d).reshape(1, d, d, 1) for d in dims]
    Wb[2] = rng.normal(size=(1, 3, 3, 1))
    t0 = task.TangentSpace(Ms, Ws)
    ts = task.TangentSpace(Ms, Ws)
    ws, wt, U, (store, m) = task.poles(ts, ts.project_operator(Wb), 30)
    k = int(np.argmax(np.abs(wt)))
    T = task.ritz_vector((ts, store, m), U[:, k])
    before = ts.two_site_variance(T)/ts.norm(T)**2
    added = ts.expand(4, [], feeds=(), extra=[T])
    assert sum(added) > 0
    assert ts.e0 == pytest.approx(t0.e0, abs=1e-12)
    for A, Bt in zip(ts.As, ts.Bs):
        a, d, b = A.shape
        X = A.reshape(a*d, b)
        assert np.allclose(X.conj().T @ X, np.eye(b), atol=1e-12)
        Y = Bt.reshape(Bt.shape[0], -1)
        assert np.allclose(Y @ Y.conj().T, np.eye(Bt.shape[0]), atol=1e-12)
    ref = _state(t0.Cs[:1] + t0.Bs[1:])
    for l in range(len(Ms)):
        got = _state(ts.As[:l] + [ts.Cs[l]] + ts.Bs[l + 1:])
        assert np.max(np.abs(got - ref)) < 1e-12
    w2, wt2, U2, (store2, m2) = task.poles(ts, ts.project_operator(Wb), 30)
    k2 = int(np.argmin(np.abs(w2 - ws[k])))
    T2 = task.ritz_vector((ts, store2, m2), U2[:, k2])
    assert ts.two_site_variance(T2)/ts.norm(T2)**2 < before


def test_the_rounds_need_one_curve():
    """expand_rounds="auto" stops on the curve of one correlator: get_poles
    needs es and delta for it, and a route that has no such curve (a
    spectrum of several operators) refuses it before any solve."""
    sc = j1j2(6, "python", 8)
    with pytest.raises(ValueError):
        taskdmrg.get_poles(sc, name=(sc.Sz[2], sc.Sz[2]), expand_bonds=4,
                           expand_rounds="auto")
    with pytest.raises(ValueError):
        task.spectrum_from_arrays([], [], [], 10, expand_bonds=4,
                                  expand_rounds="auto")


@pytest.mark.parametrize("version", ["python", 3])
def test_an_operator_that_annihilates_the_state_gives_zero(version):
    """Cdag on a full sector: no pole, and no variance to take"""
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the v3 extension")
    n, es = 4, np.linspace(-3, 3, 7)
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.set_hamiltonian(sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
                           for i in range(n-1)))
    fc.set_conserved_sector(Nf=n)
    for pair in ((fc.C[1], fc.Cdag[1]),
                 (fc.Cdag[2]*fc.C[1], fc.Cdag[1]*fc.C[2])):
        y = fc.get_dynamical_correlator(name=pair, submode="TASK", es=es,
                                        delta=0.5)[1]
        assert np.max(np.abs(y)) == 0.0
