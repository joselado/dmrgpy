"""Real-time METTS when the terms of H skip a site, many operators measured
on one METTS sample, the factors of the purification anneal, and an MPO of
other sites handed to a v3 session."""
import numpy as np
import pytest
import scipy.linalg as sla

from _helpers import julia_live_param
from dmrgpy import cppext, spinchain, thermal, timedependent
from dmrgpy.mps import MPS

needs_v3 = pytest.mark.skipif(not cppext.available(3),
                              reason="v3 extension not compiled")
V3 = pytest.param(3, marks=needs_v3)
BACKENDS = ["python", V3]


def _dot(sc, i, j):
    return sc.Sx[i]*sc.Sx[j] + sc.Sy[i]*sc.Sy[j] + sc.Sz[i]*sc.Sz[j]


def _dense(sc, op):
    M = sc.get_ED_obj().MO2matrix(op)
    return np.array(M.todense() if hasattr(M, "todense") else M)


# ------------------------------------------------- real time, skipped sites

def _magnon(version, maxm=None):
    """(C(t), the dense thermal trace) of <S+_0(t) S-_0> on two interleaved
    chains (coupling i, i+2 only) in a field above saturation, where every
    sample is the polarized state: the return amplitude of one magnon"""
    n, T, nt, dt = 6, 0.05, 16, 0.15
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    if maxm is not None: sc.maxm = maxm
    h = sum(_dot(sc, i, i+2) for i in range(n-2)) - 4.*sum(sc.Sz)
    sc.set_hamiltonian(h)
    A, B = sc.Sx[0] + 1j*sc.Sy[0], sc.Sx[0] - 1j*sc.Sy[0]
    ts, c, _ = sc.metts_dynamical_correlator(
        (A, B), T, nt=nt, dt=dt, nsamples=2, nwarmup=0,
        basis_ops=("Sx", "Sz"), seed=5, itime="tdvp", dbeta_half_step=0.1)
    e, u = np.linalg.eigh(_dense(sc, h))
    p = np.exp(-(e-e[0])/T)
    p = p/p.sum()
    W = p[:, None]*(u.conj().T@_dense(sc, A)@u)*(u.conj().T@_dense(sc, B)@u).T
    exact = np.array([np.sum(W*np.exp(1j*(e[:, None]-e[None, :])*t))
                      for t in dt*np.arange(nt)])
    return np.asarray(c), exact


@pytest.mark.parametrize("version", BACKENDS + [julia_live_param()])
def test_magnon_hopping_over_a_site(version):
    c, exact = _magnon(version)
    assert abs(exact[-1]) < 0.8  # the magnon leaves the site
    assert np.max(np.abs(c - exact)) < 1e-3


def test_magnon_hopping_over_a_site_with_padded_bonds():
    """Bonds of a fixed width hold zero directions: their dimension does not
    say that the state has room for the magnon"""
    from dmrgpy.pyitensor import backend as bk
    try:
        bk.set_pad_bonds(8)
        c, exact = _magnon("python", maxm=8)
    finally:
        bk.set_pad_bonds(None)
    assert np.max(np.abs(c - exact)) < 1e-3


def test_evolution_of_a_padded_start():
    """The same for a real-time evolution: a flipped spin that hops from
    site 0 to site 2, <Sz_0(t)> against the exact evolution"""
    from scipy.linalg import expm
    from dmrgpy.pyitensor import backend as bk
    try:
        bk.set_pad_bonds(8)
        sc = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version="python")
        sc.maxm = 8
        h = -sum(_dot(sc, i, i+2) for i in range(4)) + 2.*sum(sc.Sz)
        sc.set_hamiltonian(h)
        wf = sc.Sx[0]*sc.get_gs()
        wf = wf*(1./np.sqrt(wf.dot(wf).real))
        ts, sz = timedependent.evolve_and_measure(sc, operator=sc.Sz[0],
                                               h=h, wf=wf, nt=20, dt=0.1)
    finally:
        bk.set_pad_bonds(None)
    # one flip on the sites 0, 2, 4: -(1/2) hopping and its diagonal
    H = np.array([[0.5, -0.5, 0.], [-0.5, 1., -0.5], [0., -0.5, 0.5]])
    exact = [abs(expm(-1j*t*H)[0, 0])**2 - 0.5 for t in ts]
    assert np.max(np.abs(np.real(sz) - exact)) < 1e-3


# --------------------------------------------- many operators on one sample

def _inhomogeneous(version, n=6):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = sum((1. + 0.1*i)*_dot(sc, i, i+1) for i in range(n-1))
    h = h + sum(0.3*(i+1)/n*sc.Sz[i] + 0.2*sc.Sx[i] for i in range(n))
    sc.set_hamiltonian(h)
    return sc


def _operators(sc):
    """(all operators, positions of the ones that are compared)"""
    n = sc.ns
    ops = [sc.Sz[i] for i in range(n)]
    ops += [sc.Sz[i]*sc.Sz[j] for i in range(n) for j in range(i+1, n)]
    special = [
        0.7*_dot(sc, 1, 4) - 0.2*_dot(sc, 0, 5) + 0.3,
        sc.Sx[2]*sc.Sy[2] + 0.5*sc.Sy[3]*sc.Sx[0],  # one site, and unordered
        sc.Sy[4]*sc.Sx[4]*sc.Sz[1],                 # two sites, three factors
        sc.Sz[0]*sc.Sz[2]*sc.Sz[5],                 # three sites: an MPO
    ]
    return ops + special, [0, 5, 8, 20] + list(range(len(ops), len(ops)+4))


@pytest.mark.parametrize("version", BACKENDS)
def test_many_operators_equal_one_at_a_time(version):
    """A long list is read off one sweep per sample, a single operator
    through its MPO; at one seed the samples are the same"""
    sc = _inhomogeneous(version)
    ops, compared = _operators(sc)
    kw = dict(T=0.8, nsamples=3, nwarmup=1, dbeta_half_step=0.1, seed=3,
              itime="tdvp")
    many = sc.metts_vev(ops, **kw)
    for k in compared:
        mean, err = sc.metts_vev(ops[k], **kw)
        assert abs(many[k][0] - mean) < 1e-9
        assert abs(many[k][1] - err) < 1e-9
    # both routes ran in the list
    from dmrgpy.pyitensor.metts import local_sweep
    from dmrgpy.pyitensor.sites import SiteX
    sweep = local_sweep(SiteX([2]*sc.ns), [op.to_terms() for op in ops])
    assert set(range(len(ops))) - set(sweep.served) == {len(ops)-1}


def test_many_operators_in_worker_processes():
    sc = _inhomogeneous("python", n=4)
    ops = [sc.Sz[i]*sc.Sz[j] for i in range(4) for j in range(i+1, 4)]
    kw = dict(T=1.0, nsamples=4, nwarmup=1, dbeta_half_step=0.25, seed=2,
              itime="tdvp", njobs=2)
    many, one = sc.metts_vev(ops, **kw), sc.metts_vev(ops[2], **kw)
    assert abs(many[2][0] - one[0]) < 1e-9
    assert abs(many[2][1] - one[1]) < 1e-9


def test_many_operators_on_jax():
    pytest.importorskip("jax", reason="needs jax")
    from dmrgpy.pyitensor import backend as bk
    out = []
    try:
        for name in ("numpy", "jax"):
            bk.set_backend(name)
            sc = _inhomogeneous("python", n=4)
            ops = [sc.Sz[i]*sc.Sz[j] for i in range(4) for j in range(i+1, 4)]
            out.append(np.array([m for m, _ in sc.metts_vev(
                ops, T=1.0, nsamples=1, nwarmup=0, dbeta_half_step=0.25,
                seed=2, itime="tdvp")]))
    finally:
        bk.set_backend("numpy")
    assert np.max(np.abs(out[0] - out[1])) < 1e-9


# ------------------------------------------------------ purification anneal

@pytest.mark.parametrize("version", BACKENDS)
def test_anneal_is_the_imaginary_time_evolution(version):
    """anneal() on a state against the dense exp(-H/2T), and against the
    same factors applied as symbolic operators"""
    n, T = 6, 0.7
    sc = _inhomogeneous(version, n=n)
    h = sc.hamiltonian
    M = _dense(sc, h)
    ev = np.linalg.eigvalsh(M)
    s = sc._session
    wf = MPS(sc, cpp_handle=s.product_mps(
        [[1.+0j, 0j] if i % 2 == 0 else [0j, 1.+0j] for i in range(n)]))
    got = thermal.anneal(sc, h, wf, T, erange=(ev[0], ev[-1]))
    x = np.zeros(2**n)
    x[np.argmax(np.diag(_dense(sc, sum((-1)**i*sc.Sz[i]
                                       for i in range(n)))).real)] = 1.
    x = sla.expm(-M/(2*T))@x
    x = x/np.linalg.norm(x)
    for op in (h, sc.Sz[2], sc.Sx[1]*sc.Sx[4]):
        assert got.aMb(op, got).real == pytest.approx(
            np.vdot(x, _dense(sc, op)@x).real, abs=1e-5)
    # the symbolic operators, each application building its own MPO
    nst = int(np.ceil((ev[-1]-ev[0])/(2*T)/2. - 1e-9))
    eref = 0.5*(ev[0]+ev[-1])
    ref = wf.normalize()
    for _ in range(nst):
        for r in thermal.taylor_exp_roots(8):
            a = 1./(2*T)/nst/r
            ref = ((1.+a*eref) - a*h)*ref
        ref = ref.normalize()
    assert abs(got.dot(ref)) == pytest.approx(1., abs=1e-9)


# ---------------------------------------------- an MPO of another site set

@needs_v3
def test_v3_session_refuses_an_mpo_of_other_sites():
    """The solve with such an MPO aborted the process"""
    a = _inhomogeneous(3)
    b = _inhomogeneous(3)
    e = np.linalg.eigvalsh(_dense(a, a.hamiltonian))[0]
    H = a.toMPO(a.hamiltonian)
    with pytest.raises(ValueError):
        b._session.set_hamiltonian_mpo(H.cpp_handle)
    assert b.gs_energy() == pytest.approx(e, abs=1e-6)
    a.set_hamiltonian(H)
    assert a.gs_energy() == pytest.approx(e, abs=1e-6)
    # products and sums keep the sites
    c = _inhomogeneous(3)
    K = c.toMPO(c.hamiltonian)
    c.set_hamiltonian(K*K + 20.0*K)  # its lowest level is that of K
    assert c.gs_energy() == pytest.approx(e**2 + 20.*e, abs=1e-5)
