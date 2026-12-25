"""The default TASK spectrum converges its own Lanczos
(pyitensor/task.py, KrylovCheck): the steps needed go as the band width
over delta, and a fixed number of them leaves a curve that is off and that
moves with the random start of the ground state. The certificate of the
many-body density of states covers the error of its moments."""
import warnings

import numpy as np
import pytest
import scipy.sparse.linalg as sla

from dmrgpy import cppext, fermionchain, manybodydos, spinchain
from dmrgpy.taskdmrg import TaskRoundsWarning

BACKENDS = [pytest.param(3, marks=pytest.mark.skipif(
                not cppext.available(3), reason="v3 extension not built")),
            "python"]
ES, DELTA = np.linspace(-1, 9, 201), 0.05
_REF = {} # the ED curves of the Hubbard chain, by the site of the source


def _hubbard(version, n=6, U=8.0):
    c = fermionchain.Spinful_Fermionic_Chain(n, itensor_version=version)
    hop = sum(c.Cdagup[i]*c.Cup[i+1] + c.Cdagdn[i]*c.Cdn[i+1]
              for i in range(n-1))
    c.set_hamiltonian(-1.0*(hop + hop.get_dagger())
                      + sum(U*c.Nup[i]*c.Ndn[i] - U/2*(c.Nup[i] + c.Ndn[i])
                            for i in range(n)))
    return c


def _exact(c, A, B):
    """Im part of the resolvent <A (w - H + E0 + i delta)^-1 B> of ED"""
    ed = c.get_ED_obj()
    D = lambda O: ed.get_operator(O).tocsr()
    H = D(c.hamiltonian)
    e, v = sla.eigsh(H, k=1, which="SA", tol=1e-13)
    b, a = D(B) @ v[:, 0], D(A).conj().T @ v[:, 0]
    Q, al, be = np.zeros((401, len(b)), dtype=complex), [], []
    Q[0] = b/np.linalg.norm(b)
    for k in range(400):
        w = H @ Q[k]
        al.append(np.vdot(Q[k], w).real)
        for _ in range(2):
            w = w - Q[:k+1].T @ (Q[:k+1].conj() @ w)
        be.append(np.linalg.norm(w))
        if be[-1] < 1e-9:
            break
        Q[k+1] = w/be[-1]
    m = len(al)
    ws, U = np.linalg.eigh(np.diag(al) + np.diag(be[:m-1], 1)
                           + np.diag(be[:m-1], -1))
    wt = (U.T @ (Q[:m].conj() @ a)).conj()*U[0]*np.linalg.norm(b)
    return np.sum(wt*DELTA/np.pi/((ES[:, None] - ws + e[0])**2 + DELTA**2), 1)


def _hubbard_ref(c, j):
    if j not in _REF:
        _REF[j] = _exact(c, c.Cup[3], c.Cdagup[j])
    return _REF[j]


@pytest.mark.parametrize("version", BACKENDS)
def test_default_task_converges_its_lanczos(version):
    """Hubbard chain of 6 sites at U = 8, whose ground state is exact here:
    100 steps left up to 8e-3 of the peak, different in every solve, and
    5e-3 on the pair of two sites."""
    c = _hubbard(version)
    for j in (3, 2):
        A, B = c.Cup[3], c.Cdagup[j]
        ref = _hubbard_ref(c, j)
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            _, y = c.get_dynamical_correlator(
                name=(A, B), es=ES, delta=DELTA, submode="TASK")
        assert np.max(np.abs(y - ref)) < 1e-3*np.max(np.abs(ref))


def test_task_warns_on_too_few_lanczos_steps():
    """nkry of the caller is kept, and is not silent where it is too small;
    in a space that holds every state no variance sees it."""
    c = _hubbard("python")
    A, B = c.Cup[3], c.Cdagup[3]
    ref = _hubbard_ref(c, 3)
    with pytest.warns(TaskRoundsWarning, match="nkry"):
        _, y = c.get_dynamical_correlator(name=(A, B), es=ES, delta=DELTA,
                                          submode="TASK", nkry=60)
    assert np.max(np.abs(y - ref)) > 1e-2*np.max(ref.real)


@pytest.mark.parametrize("version", BACKENDS)
def test_default_task_on_a_magnon_with_a_small_bound(version):
    """One magnon on 5 spins: the error of the one-site
    tangent space is 2.9e-2 of the peak where its bound is below 0.1."""
    r = np.random.default_rng(185)
    n = int(r.integers(5, 8))
    r.integers(1, 3), r.choice(3)
    s = float(r.choice([.1, .5]))
    J, b = .6 + r.random(n), r.normal(size=n)*s
    dz = float(r.choice([.7, 0., 1.]))
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    c.maxm, c.nsweeps = 40, 12
    c.set_hamiltonian(sum(J[i]*(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                                + dz*c.Sz[i]*c.Sz[i+1]) for i in range(n-1))
                      + sum(b[i]*c.Sz[i] for i in range(n)))
    ed = c.get_ED_obj()
    D = lambda O: ed.get_operator(O).toarray()
    H, m = D(c.hamiltonian), np.real(np.diag(D(sum(c.Sz))))
    k = np.nonzero(abs(m + n/2 - 1) < 1e-9)[0]
    e, u = np.linalg.eigh(H[np.ix_(k, k)])
    x = np.zeros(2**n, complex)
    x[k] = u[:, 0]
    f, U = np.linalg.eigh(H)
    c.set_conserved_sector(Sz=2 - n)
    es = np.linspace(-6, 6, 121)
    for i in range(n):
        for O in (c.Sx[i], c.Sz[i]):
            wt = abs(U.conj().T @ D(O) @ x)**2
            ref = (0.6/np.pi/((es[:, None] - f + e[0])**2 + 0.36)) @ wt
            y = c.get_dynamical_correlator(name=(O, O), es=es, delta=0.6,
                                           submode="TASK")[1]
            assert np.max(abs(y - ref)) < 1e-2*ref.max()


@pytest.mark.parametrize("seed", [5070, 5002])
def test_default_task_reads_every_pole_of_a_broad_line(seed):
    """S_x on one magnon, delta 0.6: a pole that the one-site tangent space
    misplaces lies inside the line of an exact one (2.7e-2 of the peak off
    at a bound of 1e-22), or its bound is just above 0.03 (1.4e-2 off)."""
    r = np.random.default_rng(seed)
    n = int(r.integers(5, 8))
    r.integers(1, 3), r.choice(3)
    s = float(r.choice([.1, .5]))
    J, b = .6 + r.random(n), r.normal(size=n)*s
    dz = float(r.choice([.7, 0., 1.]))
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    c.maxm, c.nsweeps = 40, 12
    c.set_hamiltonian(sum(J[i]*(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                                + dz*c.Sz[i]*c.Sz[i+1]) for i in range(n-1))
                      + sum(b[i]*c.Sz[i] for i in range(n)))
    O = c.Sx[int(r.integers(0, n))]
    ed = c.get_ED_obj()
    D = lambda O: ed.get_operator(O).toarray()
    H, m = D(c.hamiltonian), np.real(np.diag(D(sum(c.Sz))))
    k = np.nonzero(abs(m + n/2 - 1) < 1e-9)[0]
    e, u = np.linalg.eigh(H[np.ix_(k, k)])
    x = np.zeros(2**n, complex)
    x[k] = u[:, 0]
    f, U = np.linalg.eigh(H)
    c.set_conserved_sector(Sz=2 - n)
    es = np.linspace(-6, 6, 121)
    ref = (0.6/np.pi/((es[:, None] - f + e[0])**2 + 0.36)) @ (
        abs(U.conj().T @ D(O) @ x)**2)
    y = c.get_dynamical_correlator(name=(O, O), es=es, delta=0.6,
                                   submode="TASK")[1]
    assert np.max(abs(y - ref)) < 5e-3*ref.max()


@pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")
@pytest.mark.parametrize("seed,m", [(17, 64), (511, 64)])
def test_dos_certificate_covers_the_error_of_the_moments(seed, m):
    """Random fermion chains whose moments are 18 times the doubling gap
    off ED, since the gap sees the first half of them only."""
    if not cppext.available(3):
        pytest.skip("v3 extension not built")
    r = np.random.default_rng(seed)
    n = int(r.integers(6, 9))
    r.integers(0, 3)
    c = fermionchain.Fermionic_Chain(n, itensor_version=3)
    h = 0
    for i in range(n-1):
        t = 1 + .3*r.normal()
        h = h - t*(c.Cdag[i]*c.C[i+1] + c.Cdag[i+1]*c.C[i])
        h = h + r.normal()*c.N[i]*c.N[i+1]
    for i in range(n):
        h = h + r.normal()*c.N[i]
    c.set_hamiltonian(h)
    c.maxm, c.kpmmaxm = 60, m
    with pytest.warns(manybodydos.DOSWarning):
        _, _, info = c.get_dos(delta=0.4, method="purification", info=True)
    e = np.linalg.eigvalsh(c.get_ED_obj().get_operator(h).toarray())
    centre, scale = manybodydos._axis(*info["band"], 0.4)
    exact = manybodydos._cheb_mean((e - centre)/scale, info["nmoments"])
    assert np.max(np.abs(info["moments"] - exact)) < info["certificate"]
