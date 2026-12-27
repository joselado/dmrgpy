"""Holes of the spectral functions, December 28 2026: a non-Hermitian chain
under the names of the Hermitian submodes, and the tunneling spectrum of a
chain in a sector of fixed S^z.

The references are dense matrices built here with numpy, and sum rules."""
import warnings
from functools import reduce

import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain

BACKENDS = [3, "python"]


@pytest.fixture(autouse=True)
def _quiet():
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        yield


# ---------------------------------------------------------- dense operators

def _kron(*ms): return reduce(np.kron, ms)


def _spins(n):
    """The lists Sx, Sy, Sz of n spins 1/2"""
    s = (np.array([[0, 1], [1, 0]])/2, np.array([[0, -1j], [1j, 0]])/2,
         np.diag([0.5, -0.5]))
    return [[_kron(*[m if k == i else np.eye(2) for k in range(n)])
             for i in range(n)] for m in s]


def _modes(n):
    """The annihilation operators of n fermionic modes"""
    a, f = np.array([[0, 1], [0, 0]]), np.diag([1, -1])
    return [_kron(*([f]*i + [a] + [np.eye(2)]*(n-1-i))) for i in range(n)]


def _density(h, A, B, es, delta, T=0., sector=None):
    """i(G(w+i delta) - G(w-i delta))/(2 pi). At T=0 the state is the right
    ground state of the sector (a mask) and its conjugate, at T>0 the ensemble
    of the sector; the levels in between are those of the whole space"""
    h, A, B = (np.asarray(x) for x in (h, A, B))
    m = np.ones(len(h), bool) if sector is None else sector
    e, R = np.linalg.eig(h[np.ix_(m, m)])
    e1, R1 = np.linalg.eig(h)
    L1 = np.linalg.inv(R1)
    up = np.eye(len(h))[:, m]
    if T == 0.:
        k = np.argmin(e.real)
        v = R[:, k]/np.linalg.norm(R[:, k])
        states = [(1., e[k], v.conj() @ up.T, up @ v)]
    else:
        p = np.exp(-(e - e.real.min())/T)
        states = list(zip(p/p.sum(), e, np.linalg.inv(R) @ up.T, (up @ R).T))
    out = np.zeros(len(es), complex)
    for p, x, l, r in states:
        w, d = p*(l @ A @ R1)*(L1 @ (B @ r)), e1 - x
        z = np.asarray(es)[:, None]
        out += np.sum(w*(1/(z + 1j*delta - d) - 1/(z - 1j*delta - d)), axis=1)
    return 0.5j*out/np.pi


def _spin_model(S, n, loss):
    """An XXZ chain with a Dzyaloshinskii-Moriya term and fields along z,
    which is complex and conserves S^z"""
    Sx, Sy, Sz = S
    J, D, b = (1., 0.7, 1.1), (0.8, 1.2, 0.6), (0.3, -0.2, 0.1, 0.25)
    h = 0*Sz[0]
    for i in range(n-1):
        h = h + J[i]*(Sx[i]*Sx[i+1] + Sy[i]*Sy[i+1]) + D[i]*Sz[i]*Sz[i+1] \
              + 0.4*(Sx[i]*Sy[i+1] - Sy[i]*Sx[i+1])
    for i in range(n): h = h + b[i]*Sz[i]
    return h + loss*Sz[0]


class _M(np.ndarray):
    """A dense matrix whose * is the product of operators, as in dmrgpy"""
    def __mul__(self, b): return self @ b if isinstance(b, _M) else np.multiply(self, b)


def _dense(ops): return [[np.asarray(m).astype(complex).view(_M) for m in o] for o in ops]


def _spin_chain(itensor_version, loss, sector=None, n=4):
    """(chain, dense h, dense spins, mask of the sector)"""
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=itensor_version)
    c.set_hamiltonian(_spin_model((c.Sx, c.Sy, c.Sz), n, loss))
    c.maxm, c.nsweeps, c.cutoff = 40, 12, 1e-12
    S = _dense(_spins(n))
    m = None
    if sector is not None:
        c.set_conserved_sector(Sz=sector)
        m = np.abs(np.diag(sum(S[2])).real - sector/2) < 1e-9
    return c, _spin_model(S, n, loss), S, m


def _hubbard(C, D, loss):
    """Two sites with a complex hopping, a repulsion and one lossy site"""
    (u0, d0, u1, d1), (U0, D0, U1, D1) = C, D
    t = np.exp(0.5j)
    h = t*(U0*u1 + D0*d1) + np.conj(t)*(U1*u0 + D1*d0)
    for U_, u, D_, d in ((U0, u0, D0, d0), (U1, u1, D1, d1)):
        h = h + 3.*(U_*u)*(D_*d) - 1.4*(U_*u + D_*d)
    return h + 0.2*(U0*u0) - 0.1*(D1*d1) + loss*(U0*u0 + D0*d0)


def _hubbard_chain(itensor_version, loss, sector=None):
    c = fermionchain.Spinful_Fermionic_Chain(2, itensor_version=itensor_version)
    order = lambda up, dn: [up[0], dn[0], up[1], dn[1]]
    c.set_hamiltonian(_hubbard(order(c.Cup, c.Cdn), order(c.Cdagup, c.Cdagdn), loss))
    c.maxm, c.nsweeps, c.cutoff = 40, 12, 1e-12
    C, = _dense([_modes(4)])
    D, = _dense([[x.conj().T for x in C]])
    m = None
    if sector is not None:
        c.set_conserved_sector(Nf=sector)
        m = np.abs(np.diag(sum(d*x for d, x in zip(D, C))).real - sector) < 1e-9
    return c, _hubbard(C, D, loss), (C, D), m


ES = np.linspace(-2., 3., 6)


# ------------------------------------------- non-Hermitian spectral functions

@pytest.mark.parametrize("sector", [None, 0])
@pytest.mark.parametrize("version", ["ED"] + BACKENDS)
def test_spin_spectral_function_with_loss(version, sector):
    """get_spin_spectral_function() of a lossy chain, with no keyword"""
    c, h, (X, Y, Z), m = _spin_chain(3 if version == "ED" else version, 0.2j, sector)
    if version == "ED": c.mode = "ED"
    P, M = X[0] + 1j*Y[0], X[1] - 1j*Y[1]
    P1, M0 = X[1] + 1j*Y[1], X[0] - 1j*Y[0]
    f = lambda A, B: _density(h, A, B, ES, 0.3, sector=m)
    ref = f(Z[0], Z[1]) + 0.5*(f(M0, P1) + f(P, M))
    y = c.get_spin_spectral_function(i=0, j=1, es=ES, delta=0.3)[1]
    assert np.max(np.abs(y - ref)) < 1e-5


@pytest.mark.parametrize("T", [0., 0.6])
@pytest.mark.parametrize("version", ["ED"] + BACKENDS)
def test_electron_spectral_function_with_loss(version, T):
    """get_spectral_function() of a lossy Hubbard dimer with one electron"""
    if T > 0. and version == "python": pytest.skip("the case of v3")
    c, h, (C, D), m = _hubbard_chain(3 if version == "ED" else version, 0.2j, 1)
    if version == "ED": c.mode = "ED"
    ref = (_density(h, C[0], D[2], ES, 0.3, T, m)
           + _density(h, D[2], C[0], -ES, 0.3, T, m))
    kw = dict(T=T) if T > 0. else {}
    y = c.get_spectral_function(i=0, j=1, spin="up", es=ES, delta=0.3, **kw)[1]
    assert np.max(np.abs(y - ref)) < 1e-5


@pytest.mark.parametrize("submode", [None, "TD", "SECTOR", "EX", "ED"])
@pytest.mark.parametrize("version", ["ED"] + BACKENDS)
def test_correlator_with_loss_under_every_name(version, submode):
    """The default correlator of a lossy chain, and the names of the methods
    that need a Hermitian H, are the density along the real axis"""
    if submode == "ED" and version != "ED": pytest.skip("a sum of ED")
    c, h, (X, Y, Z), _ = _spin_chain(3 if version == "ED" else version, 0.2j)
    ref = _density(h, X[0] - 1j*Y[0], X[1] + 1j*Y[1], ES, 0.3)
    kw = {} if submode is None else dict(submode=submode)
    y = c.get_dynamical_correlator(
        name=(c.Sx[0] - 1j*c.Sy[0], c.Sx[1] + 1j*c.Sy[1]), es=ES, delta=0.3,
        mode="ED" if version == "ED" else "DMRG", **kw)[1]
    assert np.max(np.abs(y - ref)) < 1e-5


@pytest.mark.parametrize("version", ["ED"] + BACKENDS)
def test_non_hermitian_kpm_at_its_own_bound(version):
    """The bound of the norm of z-H of the non-Hermitian KPM: the curve is the
    one at the same bound given by hand, and the bound holds"""
    from dmrgpy.nonhermitian.kpm import band_of_matrix, norm_bound
    c, h, _, _ = _spin_chain(3 if version == "ED" else version, 0.2j)
    h = np.asarray(h)
    e = np.linalg.eigvals(h)
    z = e[np.argmin(e.real)] + ES + 0.3j
    E_max = norm_bound(band_of_matrix(h), z)
    exact = max(np.linalg.norm(x*np.eye(len(h)) - h, 2) for x in z)
    assert exact <= E_max <= 1.5*exact
    kw = dict(name=(c.Sz[0], c.Sz[1]), es=ES, delta=0.3, submode="KPM", n=60)
    y = c.get_dynamical_correlator(mode="ED" if version == "ED" else "DMRG", **kw)[1]
    ref = c.get_dynamical_correlator(mode="ED", E_max=E_max, **kw)[1]
    assert np.max(np.abs(y - ref)) < 1e-4*np.max(np.abs(ref))


@pytest.mark.parametrize("pair", ["neutral", "charged"])
def test_sector_submode_on_ed(pair):
    """submode="SECTOR" with mode="ED" of a Hermitian chain in a sector"""
    c, h, (X, Y, Z), m = _spin_chain(3, 0., 0)
    if pair == "neutral": A, B, a, b = c.Sz[0], c.Sz[1], Z[0], Z[1]
    else:
        A, B = c.Sx[0] - 1j*c.Sy[0], c.Sx[1] + 1j*c.Sy[1]
        a, b = X[0] - 1j*Y[0], X[1] + 1j*Y[1]
    y = c.get_dynamical_correlator(name=(A, B), es=ES, delta=0.3, mode="ED",
                                   submode="SECTOR", nex=40)[1]
    assert np.max(np.abs(y - _density(h, a, b, ES, 0.3, sector=m))) < 1e-10
