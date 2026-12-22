"""Imaginary-time evolution under an H with a large constant, the TDVP sweep
that skips the exponentials that cancel at the ends of a chain, METTS of a
non-Hermitian H, and METTS samples that the operator annihilates."""
import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import cppext, multioperator, spinchain
from dmrgpy.pyitensor import clik, tdvp
from dmrgpy.pyitensor.mpsalgebra import inner, randomMPS

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 extension not compiled"))
BACKENDS = ["python", V3]


def _heisenberg(sc):
    return sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
               for i in range(sc.ns-1))


def _chain(version, n, spin="S=1/2", D=0., C=0.):
    """(chain, H without the constant) of a Heisenberg chain with a single-ion
    term D and a constant C"""
    sc = spinchain.Spin_Chain([spin]*n, itensor_version=version)
    h = _heisenberg(sc)
    if D: h = h + sum(D*sc.Sz[i]*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h + C*multioperator.identity() if C else h)
    return sc, h


def _dense(sc, op):
    M = sc.get_ED_obj().MO2matrix(op)
    return np.array(M.todense() if hasattr(M, "todense") else M)


# ------------------------------------------- a constant in H changes nothing

@pytest.mark.parametrize("C", [1000., -1000.])
@pytest.mark.parametrize("coeff", [-0.025, 0.025, -0.02-0.01j])
def test_local_exponential_with_a_constant(coeff, C):
    rng = np.random.default_rng(1)
    A = rng.standard_normal((60, 60)) + 1j*rng.standard_normal((60, 60))
    A = A + A.conj().T
    A = A*4./np.abs(np.linalg.eigvalsh(A)).max()
    v = rng.standard_normal(60) + 0j
    got = tdvp._lanczos_expm_multiply(lambda x: A@x + C*x, v, coeff, niter=30)
    exact = np.exp(coeff*C)*(sla.expm(coeff*A)@v)
    assert np.linalg.norm(got - exact) < 1e-9*np.linalg.norm(exact)


@pytest.mark.parametrize("version,C,tol", [
    ("python", 0., 1e-5), ("python", 1000., 1e-5),
    ("python", 1e5, 1e-4), # e^{-tau C} is below the smallest double here
    pytest.param(3, 0., 1e-5, marks=V3.marks),
    pytest.param(3, 1000., 1e-5, marks=V3.marks)])
def test_one_metts_sample_with_a_constant(version, C, tol):
    """e^{-H/2T}|Neel>, normalized, against the dense one"""
    n, T = 6, 1.0
    sc, h = _chain(version, n, C=C)
    s = sc._session
    s.set_sweep_params(sc.maxm, sc.nsweeps, sc.cutoff, sc.noise)
    s.set_hamiltonian(sc.hamiltonian.to_terms())
    neel = s.product_mps([[1.+0j, 0j] if i % 2 else [0j, 1.+0j]
                          for i in range(n)])
    phi = s.metts_evolve(neel, T, 0.05, 30, gse_order=0)
    e = (s.overlap_aMb(phi, h.to_terms(), phi)/s.overlap(phi, phi)).real
    Hd = _dense(sc, h)
    x = np.zeros(2**n)
    x[int("01"*(n//2), 2)] = 1. # H is the same for both Neel states
    x = sla.expm(-Hd/(2*T))@x
    exact = (np.vdot(x, Hd@x)/np.vdot(x, x)).real
    assert e == pytest.approx(exact, abs=tol)


@pytest.mark.parametrize("version", BACKENDS)
def test_expansion_of_a_metts_sample_with_a_constant(version):
    """A term S0.S2 that skips site 1 needs the subspace expansion before
    the first steps, whose Krylov vectors lose every new direction to the
    cutoff when a large constant dominates H|phi>"""
    n, T = 4, 1.0
    out = []
    for C, order in ((0., 3), (2e4, 3), (0., 0)):
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
        dot = lambda i, j: (sc.Sx[i]*sc.Sx[j] + sc.Sy[i]*sc.Sy[j]
                            + sc.Sz[i]*sc.Sz[j])
        h = dot(0, 2) + dot(2, 3) + 0.8*sc.Sx[1]*sc.Sx[2]
        h = h + 0.4*sum(sc.Sx[i] for i in range(n))
        sc.set_hamiltonian(h + C*multioperator.identity() if C else h)
        s = sc._session
        s.set_sweep_params(sc.maxm, sc.nsweeps, sc.cutoff, sc.noise)
        s.set_hamiltonian(sc.hamiltonian.to_terms())
        up, down = [1.+0j, 0j], [0j, 1.+0j]
        phi = s.metts_evolve(s.product_mps([up, down, down, up]), T, 0.05, 30,
                             gse_order=order)
        out.append((s.overlap_aMb(phi, h.to_terms(), phi)
                    / s.overlap(phi, phi)).real)
    assert abs(out[2] - out[0]) > 3e-3  # the expansion matters here
    assert out[1] == pytest.approx(out[0], abs=1e-3)


@pytest.mark.parametrize("version", BACKENDS)
def test_metts_average_does_not_see_a_constant(version):
    out = []
    for C in (0., 1000.):
        sc, h = _chain(version, 4, C=C)
        out.append(sc.metts_vev(h, T=1.0, nsamples=10, nwarmup=2, seed=3,
                                itime="tdvp")[0])
    assert out[1] == pytest.approx(out[0], abs=1e-4)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("spin,D,C", [("S=1/2", 0., 100.), ("S=1", 40., 0.)])
def test_krylov_spectrum_of_positive_energies(version, spin, D, C):
    """The lowest level of the imaginary-time Krylov space: with a constant,
    and with no constant but a large easy-plane anisotropy"""
    sc, h = _chain(version, 4, spin=spin, D=D, C=C)
    ev, _, _ = sc.get_krylov_spectrum(nk=20, dt=0.5, seed=0)
    exact = np.linalg.eigvalsh(_dense(sc, h))[0]
    assert -ev[0].real - C == pytest.approx(exact, abs=1e-4)


def test_krylov_step_restores_the_norm():
    """exp(z(G+C)) has e^{z C} times the norm of exp(z G), also past the
    range of a double"""
    sc, h = _chain("python", 6)
    s = sc._session
    psi = randomMPS(s.sites, 4)
    psi.normalize()
    z, C, out = 0.5, 2000., []
    for c in (0., C):
        G = s._mpo((-1.*h + c*multioperator.identity()).to_terms())
        out.append(clik._step(psi, G, z, 1e-12, 16, 50, True, substeps=2))
    assert out[1][1] - out[0][1] == pytest.approx(z*C, abs=1e-5)
    assert abs(complex(inner(out[0][0], out[1][0]))) == pytest.approx(
        1., abs=1e-7)


# ----------------------------- the exponentials that cancel at the chain ends

def _vector(psi):
    n = psi.length()
    T = psi.A(1)
    for i in range(2, n+1): T = T*psi.A(i)
    sites = [next(ind for ind in psi.A(i).inds if ind.hastags("Site"))
             for i in range(1, n+1)]
    return np.asarray(T.transpose_to(sites)).reshape(-1)


def _matrix(H):
    n = H.length()
    T = H.A(1)
    for i in range(2, n+1): T = T*H.A(i)
    legs = [[ind for i in range(1, n+1) for ind in H.A(i).inds
             if ind.hastags("Site") and ind.plev == p] for p in (1, 0)]
    M = np.asarray(T.transpose_to(legs[0] + legs[1]))
    return M.reshape(int(round(np.sqrt(M.size))), -1)


@pytest.mark.parametrize("num_center", [2, 1])
@pytest.mark.parametrize("dt", [0.2, -0.2j, 0.1-0.1j])
@pytest.mark.parametrize("chi", [8, 16])
def test_skipping_the_full_ends_is_exact(monkeypatch, num_center, dt, chi):
    """One TDVP step with and without the exponentials that cancel, at a
    truncated and at the full bond dimension of 8 sites, where the step is
    also the exact e^{-i dt H}"""
    n = 8
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    h = _heisenberg(sc) + sum(0.3*(-1)**i*sc.Sz[i] + 0.2*sc.Sx[i]
                              for i in range(n))
    H = sc._session._mpo(h.to_terms())
    np.random.seed(2)
    psi = randomMPS(sc._session.sites, chi)
    psi.position(n)
    psi.position(1) # no bond above the full dimension
    psi.normalize()
    calls, real = [0], tdvp._lanczos_expm_multiply
    def counted(*a, **k):
        calls[0] += 1
        return real(*a, **k)
    monkeypatch.setattr(tdvp, "_lanczos_expm_multiply", counted)
    out, count = [], []
    for skip in (False, True):
        monkeypatch.setattr(tdvp, "SKIP_FULL_ENDS", skip)
        calls[0] = 0
        out.append(_vector(tdvp.tdvp_step(psi.copy(), H, dt, cutoff=0.0,
                                          maxdim=chi, num_center=num_center)))
        count.append(calls[0])
    assert count[1] < count[0]
    scale = np.linalg.norm(out[0])
    assert np.linalg.norm(out[1] - out[0]) < 1e-7*scale
    if chi == 16:
        exact = sla.expm(-1j*dt*_matrix(H))@_vector(psi)
        assert np.linalg.norm(out[1] - exact) < 1e-7*scale


# ------------------------------------------------------- the METTS samples

@pytest.mark.parametrize("version", BACKENDS)
def test_metts_refuses_a_non_hermitian_hamiltonian(version):
    sc, h = _chain(version, 4)
    sc.set_hamiltonian(h + 0.7j*sc.Sz[0])
    with pytest.raises(ValueError):
        sc.metts_vev(h, T=1.0, nsamples=2, nwarmup=1, seed=1)
    with pytest.raises(ValueError):
        sc.metts_dynamical_correlator((sc.Sz[0], sc.Sz[0]), 1.0, nt=2, dt=0.1,
                                      nsamples=2, nwarmup=1, seed=1)


@pytest.mark.parametrize("version", BACKENDS)
def test_a_sample_that_the_operator_annihilates_counts_as_zero(version):
    """<S+(t) S-> of an Ising chain in a field: S- annihilates the samples
    whose spin points down. Against the dense Lehmann sum"""
    n, T, nt, dt = 4, 0.6, 4, 0.4
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.maxm = 20
    h = sum(-1.0*sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
    h = h + sum(0.3*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h)
    A = sc.Sx[1] + 1j*sc.Sy[1]
    B = sc.Sx[1] - 1j*sc.Sy[1]
    ts, c, err = sc.metts_dynamical_correlator((A, B), T, nt=nt, dt=dt,
                                               nsamples=60, nwarmup=10, seed=5)
    e, U = np.linalg.eigh(_dense(sc, h))
    p = np.exp(-(e - e[0])/T)
    p = p/p.sum()
    a, b = [U.conj().T@_dense(sc, o)@U for o in (A, B)]
    exact = np.array([np.sum(p[:, None]*np.exp(1j*(e[:, None] - e[None, :])*t)
                             *a*b.T) for t in ts])
    assert np.all(np.isfinite(c))
    assert np.all(np.abs(c - exact) < 5*np.asarray(err))
    # an operator in small units is not one that annihilates the sample
    kw = dict(nt=2, dt=dt, nsamples=8, nwarmup=2, seed=5)
    c1 = sc.metts_dynamical_correlator((A, B), T, **kw)[1]
    c2 = sc.metts_dynamical_correlator((A, 1e-9*B), T, **kw)[1]
    assert np.max(np.abs(c2*1e9 - c1)) < 1e-5
