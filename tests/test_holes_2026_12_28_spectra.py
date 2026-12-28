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


@pytest.mark.parametrize("version", ["ED"] + BACKENDS)
@pytest.mark.parametrize("kw", [dict(kernel="jackson"), dict(n=60),
                                dict(submode="ED", dex=1e-3),
                                dict(submode="EX", nex=40)])
def test_keywords_of_other_methods_with_loss(version, kw):
    """kernel= and n= of the KPM do not turn the default correlator of a
    lossy chain into a density of the complex plane, and dex= below the first
    level is the ground state"""
    if "dex" in kw and version != "ED": pytest.skip("a sum of ED")
    c, h, (X, Y, Z), _ = _spin_chain(3 if version == "ED" else version, 0.2j)
    y = c.get_dynamical_correlator(name=(c.Sz[0], c.Sz[1]), es=ES, delta=0.3,
                                   mode="ED" if version == "ED" else "DMRG", **kw)[1]
    assert np.max(np.abs(y - _density(h, Z[0], Z[1], ES, 0.3))) < 1e-5


@pytest.mark.parametrize("T", [0., 0.6])
def test_kernel_of_an_electron_spectral_function_with_loss(T):
    """The same for get_spectral_function, whose particle and hole parts are
    not at one point of the complex plane"""
    c, h, (C, D), m = _hubbard_chain(3, 0.2j, 1)
    ref = (_density(h, C[0], D[2], ES, 0.3, T, m)
           + _density(h, D[2], C[0], -ES, 0.3, T, m))
    y = c.get_spectral_function(i=0, j=1, spin="up", es=ES, delta=0.3, T=T,
                                kernel="jackson")[1]
    assert np.max(np.abs(y - ref)) < 1e-5


# --------------------------------------- the Kondo spectrum in an Sz sector

EV = np.array([-1.3, -0.4, 0., 0.4, 1.])
KW = dict(kB=1., site=0, Jrho_s=0.05, U=0.2, omega0=20., Gamma0=0.01)


def _heisenberg(itensor_version, sector=None):
    """Four spins with multiplets, which every S^z sector cuts"""
    c = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=itensor_version)
    c.set_hamiltonian(sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1]
                          + c.Sz[i]*c.Sz[i+1] for i in range(3)))
    c.maxm, c.nsweeps, c.cutoff = 40, 12, 1e-13
    if sector is not None: c.set_conserved_sector(Sz=sector)
    return c


def _dimer(itensor_version, sector=None):
    """The Hubbard dimer with two electrons, or with S^z fixed too"""
    c = _hubbard_chain(itensor_version, 0., 2)[0]
    if sector is not None: c.set_conserved_sector(Nf=2, Sz=sector)
    return c


@pytest.mark.parametrize("order", [2, 3, "LL"])
@pytest.mark.parametrize("model, sectors", [(_heisenberg, (-4, -2, 0, 2, 4)),
                                            (_dimer, (-2, 0, 2))])
def test_kondo_spectra_of_the_sectors_add_up(model, sectors, order):
    """dI/dV is linear in the density matrix, so the spectra of the S^z
    sectors, weighted by their partition functions, give the thermal one"""
    T, total, Z = 0.5, 0., 0.
    for s in sectors:
        c = model(3, s)
        h = c.get_ED_obj().get_hamiltonian()
        z = np.sum(np.exp(-np.linalg.eigvalsh(h.toarray())/T))
        total, Z = total + z*c.get_kondo_spectrum(EV, T=T, order=order, **KW)[1], Z + z
    ref = model(3).get_kondo_spectrum(EV, T=T, order=order, **KW)[1]
    assert total/Z == pytest.approx(ref, rel=1e-6)


def test_steps_of_a_polarized_chain():
    """The second order at T=0 in the sector of the fully polarized state,
    against the sum over the final states: this state is the highest one, so
    every step lies at a negative energy"""
    X, Y, Z = _spins(4)
    h = np.asarray(_spin_model(_dense(_spins(4)), 4, 0.))
    e, v = np.linalg.eigh(h)
    up = np.eye(16)[:, 0] # S^z_tot = 2
    e0 = (up @ h @ up).real
    w = sum(np.abs(v.conj().T @ S[0] @ up)**2 for S in (X, Y, Z))
    theta = lambda x: 0.5*(1 + np.sign(np.round(x, 9)))
    ref = [2*np.pi*(np.sum(w*(theta(x - e + e0) + theta(-x - e + e0))) + 4*0.2**2)
           for x in EV]
    c = _spin_chain(3, 0., 4)[0]
    y = c.get_kondo_spectrum(EV, T=0., order=2, **KW)[1]
    assert y == pytest.approx(np.array(ref), rel=1e-8)


@pytest.mark.parametrize("version", ["KRYLOV"] + BACKENDS)
@pytest.mark.parametrize("model, sector", [(_heisenberg, 0), (_dimer, 2)])
@pytest.mark.parametrize("T", [0., 0.5])
def test_kondo_spectrum_in_a_sector_on_every_solver(model, sector, version, T):
    """The third order in a sector of fixed S^z, against the full ED sums"""
    ref = model(3, sector).get_kondo_spectrum(EV, T=T, order=3, **KW)[1]
    if version == "KRYLOV": c, kw = model(3, sector), dict(submode="KRYLOV")
    else: c, kw = model(version, sector), dict(mode="DMRG")
    if T > 0. and version in BACKENDS: kw["p_cut"] = 1e-5
    y = c.get_kondo_spectrum(EV, T=T, order=3, **kw, **KW)[1]
    assert y == pytest.approx(ref, rel=1e-3)


@pytest.mark.parametrize("version", BACKENDS)
def test_leading_log_in_a_sector(version):
    """The flow on the DMRG eigenstates of the S^z sectors, all of them here"""
    ref = _heisenberg(3, 2).get_kondo_spectrum(EV, T=0., order="LL", **KW)[1]
    y = _heisenberg(version, 2).get_kondo_spectrum(EV, T=0., order="LL",
                                                   mode="DMRG", **KW)[1]
    assert y == pytest.approx(ref, rel=1e-5)


@pytest.mark.parametrize("kw", [dict(mode="ED"), dict(mode="ED", submode="KRYLOV"),
                                dict(mode="DMRG")])
def test_tunneling_spectra_of_a_lossy_chain_are_refused(kw):
    """The rates are between orthogonal states of real energy; ED read one
    triangle of the matrix of H and returned the numbers of another chain"""
    c = _spin_chain(3, 0.3j)[0]
    with pytest.raises(NotImplementedError):
        c.get_kondo_spectrum(EV, T=0.5, order=2, **kw, **KW)


def test_esr_of_a_lossy_chain_and_of_one_sector_is_refused():
    """The relaxation goes through spin flips, so one sector alone has no
    steady state"""
    kw = dict(tip=[0.3, 0, 1], f_ref=15., mode="ED")
    with pytest.raises(NotImplementedError):
        _spin_chain(3, 0.3j)[0].get_esr_spectrum(np.array([10., 20.]), **kw)
    with pytest.raises(ValueError, match="steady state"):
        _heisenberg(3, 0).get_esr_spectrum(np.array([10., 20.]), **kw)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("order", [2, 3])
def test_one_member_of_a_triplet(version, order):
    """The state of S^z = 1 of the lowest triplet: the other two members are
    at the same energy, in other sectors, and their steps are half open at
    zero bias"""
    c = _heisenberg(version, 2)
    y = c.get_kondo_spectrum(EV, T=0., order=order, mode="DMRG", **KW)[1]
    ed = _heisenberg(3, 2).get_kondo_spectrum(EV, T=0., order=order, **KW)[1]
    assert y == pytest.approx(ed, rel=1e-6)
    y = _heisenberg(3, 2).get_kondo_spectrum(EV, T=0., order=order,
                                             submode="KRYLOV", **KW)[1]
    assert y == pytest.approx(ed, rel=1e-6)
    if order == 3: return
    X, Y, Z = _spins(4)
    h = sum(s[i] @ s[i+1] for s in (X, Y, Z) for i in range(3))
    e, v = np.linalg.eigh(h + 1e-3*sum(Z))
    m = np.round(np.einsum("ij,ij->j", v.conj(), sum(Z) @ v).real).astype(int)
    e = np.round(e - 1e-3*m, 9)
    k = np.flatnonzero(m == 1)[0]
    w = sum(np.abs(v.conj().T @ s[0] @ v[:, k])**2 for s in (X, Y, Z))
    theta = lambda x: 0.5*(1 + np.sign(np.round(x, 8)))
    ref = [2*np.pi*(np.sum(w*(theta(x - e + e[k]) + theta(-x - e + e[k])))
                    + 4*0.2**2) for x in EV]
    assert ed == pytest.approx(np.array(ref), rel=1e-6)


@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_spectral_function_between_the_two_spins(mode):
    """A_ij of c_up and c_down^dagger is zero when S^z is conserved, on the
    axis of A_ii"""
    c = _dimer(3, 0)
    kw = dict(es=ES, delta=0.2, mode=mode)
    x, y = c.get_spectral_function(i=0, j=1, **kw)
    assert np.max(np.abs(y)) < 1e-10 and np.allclose(x, ES)
    _, y, info = c.get_spectral_function(i=0, j=1, return_poles=True, **kw)
    assert info["mu"] == pytest.approx(
        c.get_spectral_function(i=0, return_poles=True, **kw)[2]["mu"])


@pytest.mark.parametrize("sector", [None, 0])
@pytest.mark.parametrize("T", [0., 0.6])
def test_an_mpo_pair_on_ed(sector, T):
    """A pair built by toMPO() for DMRG, measured with mode="ED" """
    c, h, (X, Y, Z), mask = _spin_chain(3, 0., sector)
    (P, M), t = (X[0] + 1j*Y[0], X[1] - 1j*Y[1]), dict(T=T) if T else {}
    pair = (c.toMPO(c.Sx[0] + 1j*c.Sy[0]), c.toMPO(c.Sx[1] - 1j*c.Sy[1]))
    ref = _density(h, P, M, ES, 0.3, T, mask)
    for submode in ("ED",) if T else ("ED", "SECTOR"):
        y = c.get_dynamical_correlator(name=pair, es=ES, delta=0.3, mode="ED",
                                       submode=submode, **t)[1]
        assert np.max(np.abs(y - ref)) < 1e-10


@pytest.mark.parametrize("kw", [dict(mode="ED"), dict(mode="DMRG")])
def test_kondo_spectrum_of_one_electron_with_a_two_body_loss(kw):
    """The loss of an electron pair is zero with one electron, and the spin
    of the site keeps the electron number, so the spectrum is the one with
    no loss"""
    out = []
    for loss in (0., -0.5j):
        c = _hubbard_chain(3, 0.)[0]
        c.set_hamiltonian(c.hamiltonian + loss*sum(a*b for a, b in zip(c.Nup, c.Ndn)))
        c.set_conserved_sector(Nf=1)
        out.append(c.get_kondo_spectrum(EV, T=0., order=2, **kw, **KW)[1])
    assert out[1] == pytest.approx(out[0], rel=1e-8)


@pytest.mark.parametrize("version", BACKENDS)
def test_non_hermitian_kpm_out_of_a_sector_where_h_is_hermitian(version):
    """One electron and a two-body loss, which C^dagger reaches: the left
    ground state is the right one"""
    c = _hubbard_chain(version, 0.)[0]
    c.set_hamiltonian(c.hamiltonian - 0.5j*sum(a*b for a, b in zip(c.Nup, c.Ndn)))
    c.set_conserved_sector(Nf=1)
    kw = dict(name=(c.Cup[0], c.Cdagup[1]), es=ES, delta=0.4, submode="KPM", n=60)
    ref = c.get_dynamical_correlator(mode="ED", **kw)[1]
    y = c.get_dynamical_correlator(**kw)[1]
    assert np.max(np.abs(y - ref)) < 1e-4*np.max(np.abs(ref))


def test_an_mpo_pair_of_a_lossy_chain_on_ed():
    c, h, (X, Y, Z), _ = _spin_chain(3, 0.2j)
    y = c.get_dynamical_correlator(name=(c.toMPO(c.Sz[0]), c.toMPO(c.Sx[1])),
                                   es=ES, delta=0.3, mode="ED")[1]
    y2 = c.get_dynamical_correlator(name=(c.toMPO(c.Sz[0]), c.toMPO(c.Sz[1])),
                                    es=ES, delta=0.3, mode="ED")[1]
    assert np.max(np.abs(y - _density(h, Z[0], X[1], ES, 0.3))) < 1e-10
    assert np.max(np.abs(y2 - _density(h, Z[0], Z[1], ES, 0.3))) < 1e-10


@pytest.mark.parametrize("version", ["ED"] + BACKENDS)
@pytest.mark.parametrize("T", [0., 0.15])
def test_sum_over_the_lowest_states_that_leaves_out_lines(version, T):
    """submode="EX" warns when the states above nex change the curve, and not
    when they lie far above the frequencies asked"""
    if T > 0. and version == "python": pytest.skip("the case of v3")
    c, h, (X, Y, Z), _ = _spin_chain(3 if version == "ED" else version, 0., n=4)
    kw = dict(name=(c.Sz[0], c.Sz[0]), delta=0.1, submode="EX",
              mode="ED" if version == "ED" else "DMRG", **(dict(T=T) if T else {}))
    ref = lambda es: _density(h, Z[0], Z[0], es, 0.1, T)
    for es, nex, bad in ((np.linspace(0., 4., 9), 6, True),
                         (np.linspace(-0.5, 0.5, 9), 11, False)):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            y = c.get_dynamical_correlator(es=es, nex=nex, **kw)[1]
        error = np.max(np.abs(y - ref(es)))/np.max(np.abs(ref(es)))
        assert (error > 0.03) == bad
        assert any("raise nex" in str(x.message).lower() for x in w) == bad


@pytest.mark.parametrize("version", ["ED", 3])
@pytest.mark.parametrize("T", [0., 0.15])
def test_zero_correlator_of_the_lowest_states(version, T):
    """<S^z S^x> is zero when S^z is conserved, and no nex changes it"""
    c = _spin_chain(3, 0., n=4)[0]
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        y = c.get_dynamical_correlator(
            name=(c.Sz[0], c.Sx[1]), es=ES, delta=0.1, submode="EX", nex=6,
            mode="ED" if version == "ED" else "DMRG", **(dict(T=T) if T else {}))[1]
    assert np.max(np.abs(y)) < 1e-4
    assert not any("curve" in str(x.message) for x in w)


def test_lowest_levels_of_a_lossy_chain_that_leave_out_lines():
    """The same warning for a non-Hermitian H on ED"""
    c, h, (X, Y, Z), _ = _spin_chain(3, 0.2j)
    kw = dict(name=(c.Sz[0], c.Sz[0]), delta=0.3, mode="ED", submode="EX")
    ref = _density(h, Z[0], Z[0], ES, 0.3)
    for nex, bad in ((5, True), (16, False)):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            y = c.get_dynamical_correlator(es=ES, nex=nex, **kw)[1]
        assert (np.max(np.abs(y - ref)) > 0.03*np.max(np.abs(ref))) == bad
        assert any("raise nex" in str(x.message) for x in w) == bad
