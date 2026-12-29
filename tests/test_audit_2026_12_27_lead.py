"""The findings of docs/audit_2026_12_27_hole_hunt.md in the ground state, the
operators, the sectors and the distributions, against dense matrices."""
import warnings

import numpy as np
import pytest
from scipy.linalg import eig, eigh, expm

from dmrgpy import (entanglement, fermionchain, groundstate, mixedchain,
                    spinchain)
from dmrgpy.algebra import kpm

SX, SY = np.array([[0, 1], [1, 0]])/2., np.array([[0, -1j], [1j, 0]])/2.
SPIN = (SX, SY, np.diag([.5, -.5]))


def at(m, i, n):
    return np.kron(np.kron(np.eye(2**i), m), np.eye(2**(n-i-1)))


def fermions(n):
    """The matrices c_i of n modes"""
    c = np.array([[0, 1.], [0, 0]])
    out = []
    for i in range(n):
        m = np.eye(1)
        for k in range(n):
            m = np.kron(m, np.diag([1., -1.]) if k < i else
                        c if k == i else np.eye(2))
        out.append(m)
    return out


def xxz(c, field, zz=1., loss=0.):
    """The same spin chain from the operators of a chain, or from matrices"""
    x, y, z = c
    h = 0
    for i in range(len(x)-1):
        h = h + x[i]@x[i+1] + y[i]@y[i+1] + zz*(z[i]@z[i+1]) \
            if isinstance(x[0], np.ndarray) else \
            h + x[i]*x[i+1] + y[i]*y[i+1] + zz*z[i]*z[i+1]
    for i in range(len(x)):
        h = h + field[i]*z[i]
    return h - 1j*loss*z[0]


def dense_spins(n):
    return [[at(s, i, n) for i in range(n)] for s in SPIN]


@pytest.mark.parametrize("version", [3, "python"])
def test_a_weak_loss_of_an_mpo_is_kept(version):
    """gs_energy() of an MPO in small units has the decay rate of its terms"""
    n, u, field = 4, 1e-3, [0., .8, .1, -.2]
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    c.maxm = 16
    h = u*xxz((c.Sx, c.Sy, c.Sz), field, loss=.5)
    assert not c.is_hermitian(c.toMPO(h))
    assert c.is_hermitian(c.toMPO(u*xxz((c.Sx, c.Sy, c.Sz), field)))
    c.set_hamiltonian(c.toMPO(h))
    e = np.linalg.eigvals(xxz(dense_spins(n), field, loss=.5))
    assert c.gs_energy()/u == pytest.approx(e[np.argmin(e.real)], abs=1e-5)


@pytest.mark.parametrize("version", [3, "python"])
def test_a_long_product_of_mpos_is_judged_in_its_own_size(version):
    """H G H of 40 spins has 1e6 terms, and G a loss on one site"""
    n = 40
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    c.maxm = 20
    s = (c.Sx, c.Sy, c.Sz)
    h = c.toMPO(1e-3*xxz(s, [0.]*n))
    x = c.toMPO(1e-3*xxz(s, [.4]+[0.]*(n-1)))
    g = c.toMPO(1e-3*xxz(s, [0.]*n, loss=.3))
    assert c.is_hermitian(h*x*h)
    assert not c.is_hermitian(h*g*h)


@pytest.mark.parametrize("version", [3, "python"])
def test_an_mpo_applied_to_a_state(version):
    f = fermionchain.Fermionic_Chain(4, itensor_version=version)
    f.set_hamiltonian(sum(f.Cdag[i]*f.C[i+1]+f.Cdag[i+1]*f.C[i]
                          for i in range(3)) + .3*f.N[0])
    A = f.Cdag[2]*f.C[0] + 1j*f.N[1]
    wf = f.get_gs()
    x, y = f.applyoperator(f.toMPO(A), wf), A*wf
    assert abs((x-y).dot(x-y)) < 1e-10


@pytest.mark.parametrize("version", [3, "python"])
def test_a_state_and_a_sum_of_states(version):
    c = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=version)
    c.set_hamiltonian(xxz((c.Sx, c.Sy, c.Sz), [.3, 0., .1, .2]))
    for mode in ("DMRG", "ED"):
        w = c.get_gs(mode=mode)
        a, b = c.Sx[0]*w, c.Sy[1]*w
        s = c.mps_sum([a, b], [1., 2j])
        assert (w+s).dot(w) == pytest.approx((s+w).dot(w), abs=1e-8)
        assert (w-s).dot(a) == pytest.approx(w.dot(a)-s.dot(a), abs=1e-8)


def test_boson_number_of_a_chain_with_electrons_and_bosons():
    """submode="SECTOR" measures the sector of the ground state, whose
    numbers of bosons and of electrons are different"""
    f = mixedchain.Mixed_Spin_Fermion_Chain(["F", "B4", "F", "B4"],
                                            itensor_version="python")
    f.maxm, f.nsweeps = 40, 10
    h = -1.2*(f.Ntot[0]+f.Ntot[2]) + .3*f.Ntot[0]*f.N[1]
    for c, cd in ((f.Cup, f.Cdagup), (f.Cdn, f.Cdagdn)):
        h = h - (cd[0]*c[2]+cd[2]*c[0])
    h = h + 3.*(f.Nup[0]*f.Ndn[0]+f.Nup[2]*f.Ndn[2])
    h = h - .4*(f.Adag[1]*f.A[3]+f.Adag[3]*f.A[1])
    h = h - 1.1*(f.N[1]+f.N[3]) + f.N[1]*f.N[1]+f.N[3]*f.N[3]
    f.set_hamiltonian(h + .15*(f.Sz[0]+f.Sz[2]))
    nb, nf = (f.vev(sum(x), mode="ED").real for x in (f.N, f.Ntot))
    assert round(nb) != round(nf)
    es = np.linspace(-1., 5., 13)
    pair = dict(name=(f.N[1], f.N[1]), es=es, delta=.3)
    y = f.get_dynamical_correlator(submode="SECTOR", nex=12, **pair)[1]
    ref = f.get_dynamical_correlator(submode="INV", mode="ED", **pair)[1]
    assert np.max(np.abs(y-ref)) < 2e-2*np.max(np.abs(ref))


def test_ground_state_after_a_generalized_solve():
    """The sweeps from the generalized eigenvector leave its Sz block"""
    n, field = 4, [.3*(1+.3*i) for i in range(4)]
    e0 = np.linalg.eigvalsh(xxz(dense_spins(n), field, zz=.7))[0]
    for _ in range(8):
        c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=3)
        c.maxm, c.nsweeps = 16, 12
        c.set_hamiltonian(xxz((c.Sx, c.Sy, c.Sz), field, zz=.7))
        c.gs_energy_generalized(1.5+.4*c.Sz[0])
        assert c.gs_energy(reconverge=True) == pytest.approx(e0, abs=1e-6)


@pytest.mark.parametrize("version", [3, "python"])
def test_a_metric_that_commutes_with_h_and_is_not_positive(version):
    f = fermionchain.Fermionic_Chain(4, itensor_version=version)
    f.maxm = 16
    f.set_hamiltonian(sum(1.3*f.Cdag[i]*f.C[i+1]+.7*f.Cdag[i+1]*f.C[i]
                          for i in range(3)) - .2j*f.N[1])
    with pytest.raises(RuntimeError):
        f.gs_energy_generalized(3.5-sum(f.N))
    # and one that is positive
    c = fermions(4)
    h = sum(1.3*c[i].T@c[i+1]+.7*c[i+1].T@c[i] for i in range(3)) \
        - .2j*c[1].T@c[1]
    lam = eig(h, 5.5*np.eye(16)-sum(x.T@x for x in c), right=False)
    assert f.gs_energy_generalized(5.5-sum(f.N)) == pytest.approx(
        lam[np.argmin(lam.real)], abs=1e-4)


@pytest.mark.parametrize("version", [3, "python"])
def test_best_of_several_solves_is_a_solve(version):
    """dex= averages over the doublet of an open chain of three spins, and the
    best solve keeps its certificate"""
    n = 3
    d = dense_spins(n)
    e, v = eigh(xxz(d, [0.]*n))
    Sm = d[0][0]-1j*d[1][0]
    average = np.linalg.norm(Sm@v[:, :2])**2/2
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    c.set_hamiltonian(xxz((c.Sx, c.Sy, c.Sz), [0.]*n))
    c.get_gs(best=True, n=2)
    assert not groundstate.state_supplied(c)
    assert c.gs_energy() == pytest.approx(e[0], abs=1e-7)
    assert c.gs_certificate is not None
    es = np.linspace(-1., 4., 600)
    y = c.get_dynamical_correlator(
        name=(c.Sx[0]+1j*c.Sy[0], c.Sx[0]-1j*c.Sy[0]), es=es, delta=.05,
        dex=1e-3)[1]
    assert np.sum(y).real*(es[1]-es[0]) == pytest.approx(average, abs=1e-2)


@pytest.mark.parametrize("version", [3, "python"])
def test_levels_of_a_hamiltonian_given_in_the_call(version):
    c = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=version)
    c.maxm = 16
    field = [.2, 0., .5, -.1]
    es = c.get_nh_levels(H=xxz((c.Sx, c.Sy, c.Sz), field, loss=.4))[0]
    ref = np.linalg.eigvals(xxz(dense_spins(4), field, loss=.4))
    assert np.min(np.real(es)) == pytest.approx(np.min(ref.real), abs=1e-4)


def test_entropy_of_a_matrix_that_is_not_hermitian():
    f = fermionchain.Fermionic_Chain(3)
    f.set_hamiltonian(sum(1.4*f.Cdag[i]*f.C[i+1]+.6*f.Cdag[i+1]*f.C[i]
                          for i in range(2)) + .5*f.N[0]*f.N[1])
    with pytest.raises(ValueError):
        entanglement.get_second_order_correlation_entropy(f, T=.5, mode="ED")


def spinons(c, cd, g, k):
    h = (.9+k)*cd[0]@c[2]+(.9-k)*cd[2]@c[0]+.9*cd[1]@c[3]+.9*cd[3]@c[1]
    h = h+(.4+g)*cd[0]@c[1]@cd[3]@c[2]+.4*cd[2]@c[3]@cd[1]@c[0]
    return h+.7*cd[0]@c[0]@cd[3]@c[3]-.6*cd[0]@c[0]-cd[2]@c[2] \
        - 1.1*cd[1]@c[1]-.8*cd[3]@c[3]+.2*cd[0]@c[1]+.2*cd[1]@c[0]


class Product:
    """An operator of a chain with @ for the product"""
    def __init__(self, x): self.x = x
    def __matmul__(self, o): return Product(self.x*o.x)
    def __rmul__(self, z): return Product(z*self.x)
    def __add__(self, o): return Product(self.x+o.x)
    def __sub__(self, o): return Product(self.x-o.x)


@pytest.mark.parametrize("version,mode", [(3, "ED"), (3, "DMRG"),
                                          ("python", "DMRG")])
@pytest.mark.parametrize("g,k", [(.3, .3), (0., .25)])
def test_green_function_of_non_reciprocal_spinons(version, mode, g, k):
    """g is in the exchange, k in the hopping, which leaves the space of one
    fermion per site, so the ground state is that of a Hermitian H for g=0"""
    delta, es = .3, np.linspace(-3., 3., 5)
    c = fermions(4)
    H = spinons(c, [x.T for x in c], g, k)
    n = [np.diag(x.T@x) for x in c]
    one = np.flatnonzero((n[0]+n[1] == 1) & (n[2]+n[3] == 1))
    w, R = eig(H[np.ix_(one, one)])
    m = np.argmin(w.real)
    r, l = np.zeros(16, complex), np.zeros(16, complex)
    r[one], l[one] = R[:, m], np.linalg.inv(R)[m]
    A, B = c[2], c[1].T
    ref = [l@A@np.linalg.solve((x+1j*delta+w[m])*np.eye(16)-H, B@r)
           - l@B@np.linalg.solve((w[m]-x-1j*delta)*np.eye(16)-H, A@r)
           for x in es]
    f = fermionchain.Spinon_Chain(2, itensor_version=version)
    f.maxm = 20
    f.set_hamiltonian(spinons([Product(x) for x in f.C],
                              [Product(x) for x in f.Cdag], g, k).x)
    y = f.get_gr(i=2, j=1, es=es, delta=delta, mode=mode)[1]
    assert np.max(np.abs(y-ref)) < 1e-4


@pytest.mark.parametrize("n,mu", [(6, .1), (6, .045), (8, .3)])
def test_gaussian_state_of_nearly_degenerate_majorana_modes(n, mu):
    """The Kitaev chain, where two modes at the ends split by a small energy"""
    h = -mu*np.eye(n)-np.eye(n, k=1)-np.eye(n, k=-1)
    delta = np.eye(n, k=1)-np.eye(n, k=-1)
    f = fermionchain.Fermionic_Chain(n, itensor_version="python")
    wf = f.get_gaussian_state(h=h, delta=delta)
    H = sum(h[i, j]*f.Cdag[i]*f.C[j] for i in range(n) for j in range(n)
            if h[i, j] != 0.)
    pair = sum(delta[i, i+1]*f.Cdag[i]*f.Cdag[i+1] for i in range(n-1))
    H = H + pair + pair.get_dagger()
    bdg = np.block([[h, delta], [-delta, -h]])
    e0 = np.trace(h)/2.-np.sum(np.abs(np.linalg.eigvalsh(bdg)))/4.
    assert f.vev(H, wf=wf).real == pytest.approx(e0, abs=1e-7)


@pytest.mark.parametrize("scale", [None, 1.055, 1.1])
@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_weight_of_a_distribution_at_the_edge_of_its_window(mode, scale):
    """Two spins up have 2 Sz_0 Sz_1 + Sz_0 = 1, the largest value"""
    c = spinchain.Spin_Chain(["S=1/2"]*3, itensor_version="python")
    c.set_hamiltonian(-1.*sum(c.Sz))
    kw = {} if scale is None else dict(scale=scale)
    x, y = c.get_distribution(X=2.*c.Sz[0]*c.Sz[1]+c.Sz[0], delta=.05,
                              mode=mode, **kw)
    assert np.trapezoid(np.real(y), x) == pytest.approx(1., abs=6e-3)


def test_number_of_moments_does_not_follow_the_rounding():
    for scale, delta in ((1.25, .1), (10., .03), (.625, .05)):
        n = [kpm.polynomials_of_distribution(scale*(1+x), delta)
             for x in (-1e-9, 0., 1e-9)]
        assert len(set(n)) == 1


def lossy(c, cd, dot):
    """Fermions whose two-body loss is zero with one particle"""
    n = [dot(cd[i], c[i]) for i in range(3)]
    return sum(dot(cd[i], c[i+1])+dot(cd[i+1], c[i])
               + (.8-.9j)*dot(n[i], n[i+1]) for i in range(2))+.3*n[0]


@pytest.mark.parametrize("version", [3, "python"])
def test_thermal_kpm_with_a_loss_outside_of_the_sector(version):
    """<c_0 delta(w - L) c_1^dag> at Nf=1 is the non-Hermitian KPM, and a pair
    that stays at one particle sees no loss"""
    es, T = np.array([-.9, .4]), .5
    f = fermionchain.Fermionic_Chain(3, itensor_version=version)
    f.maxm = 30
    f.set_hamiltonian(lossy(f.C, f.Cdag, lambda a, b: a*b))
    f.set_conserved_sector(Nf=1)
    c = fermions(3)
    H = lossy(c, [x.T for x in c], lambda a, b: a@b)
    ix = np.flatnonzero(np.isclose(np.diag(sum(x.T@x for x in c)), 1))
    b = np.ix_(ix, ix)
    half = np.zeros_like(H)
    half[b] = expm(-H[b]/2/T)
    Z = np.trace(half@half)
    L = np.kron(H, np.eye(8))-np.kron(np.eye(8), H.T)
    ket, bra = (c[1].T@half).ravel(), (c[0].T@half.conj().T).ravel()
    ref = [kpm.get_spec_kpm_nh(L, w+.1j, ket, bra, 9., n=40)/Z for w in es]
    kw = dict(T=T, submode="KPM", es=es, delta=.1)
    y = f.get_dynamical_correlator(name=(f.C[0], f.Cdag[1]), E_max=9., n=40,
                                   **kw)[1]
    assert np.max(np.abs(y-ref)) < 1e-3*np.max(np.abs(ref))
    # the window that the method finds is that of H outside of the sector
    y, ref = (f.get_dynamical_correlator(name=(f.C[0], f.Cdag[1]), n=100,
                                         mode=m, **kw)[1]
              for m in ("DMRG", "ED"))
    assert np.max(np.abs(y-ref)) < 1e-3*np.max(np.abs(ref))
    e, v = eigh(H[b])
    p = np.exp(-(e-e[0])/T)
    n0, n1 = (v.conj().T@(c[i].T@c[i])[b]@v for i in (0, 1))
    grid = np.linspace(-6., 6., 600)
    y = f.get_dynamical_correlator(name=(f.N[0], f.N[1]), T=T, submode="KPM",
                                   es=grid, delta=.2)[1]
    x = grid[1]-grid[0]
    assert np.sum(y)*x == pytest.approx(
        np.trace(np.diag(p)@n0@n1)/np.sum(p), abs=5e-3)
    d = e[None, :]-e[:, None]
    assert np.sum(y*grid)*x == pytest.approx(
        np.sum(p[:, None]*n0*n1.T*d)/np.sum(p), abs=2e-2)


def test_kpm_of_a_given_state_in_a_sector():
    """The pair S+, S- of an ED state given with wf0="""
    n, es = 4, np.linspace(-8., 8., 900)
    c = spinchain.Spin_Chain(["S=1/2"]*n)
    c.set_conserved_sector(Sz=0)
    first = [.9, 0., -.4, .2]
    c.set_hamiltonian(xxz((c.Sx, c.Sy, c.Sz), first))
    w0 = c.get_gs(mode="ED")
    d = dense_spins(n)
    ix = np.flatnonzero(abs(np.diag(sum(d[2]))) < 1e-9)
    v = np.zeros(2**n, complex)
    v[ix] = eigh(xxz(d, first)[np.ix_(ix, ix)])[1][:, 0]
    field = [.1, .3, 0., -.2]
    H = xxz(d, field)
    c.set_hamiltonian(xxz((c.Sx, c.Sy, c.Sz), field))
    Sp, Sm = (d[0][0]+s*1j*d[1][0] for s in (1, -1))
    for name, A, B in (((c.Sx[0]+1j*c.Sy[0], c.Sx[0]-1j*c.Sy[0]), Sp, Sm),
                       ((c.Sx[0], c.Sx[1]), d[0][0], d[0][1])):
        y = c.get_dynamical_correlator(name=name, wf0=w0, mode="ED", es=es,
                                       delta=.1, submode="KPM")[1]
        x, e0 = es[1]-es[0], (v.conj()@H@v).real
        assert np.sum(y)*x == pytest.approx(v.conj()@A@B@v, abs=5e-3)
        assert np.sum(y*es)*x == pytest.approx(
            v.conj()@A@(H-e0*np.eye(2**n))@B@v, abs=3e-2)


def test_sites_of_a_named_pair_in_metts():
    c = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version="python")
    c.set_hamiltonian(xxz((c.Sx, c.Sy, c.Sz), [0.]*4))
    kw = dict(T=1., nt=3, dt=.1, nsamples=2, nwarmup=1, seed=3)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = c.metts_dynamical_correlator("ZZ", i=1, j=2, **kw)[1]
        b = c.metts_dynamical_correlator((c.Sz[1], c.Sz[2]), **kw)[1]
    assert np.max(np.abs(a-b)) < 1e-10


@pytest.mark.parametrize("version", [3, "python"])
def test_a_loss_on_one_site_of_a_long_chain_in_a_sector(version):
    """One electron on 40 sites with a loss on one of them: the energy is the
    level of the one-particle matrix, and the probe sees the loss every time"""
    n = 40
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.set_conserved_sector(Nf=1)
    h = -0.3j*fc.N[n//2]
    for i in range(n-1):
        h = h + fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
    assert not any(fc.is_hermitian(h) for _ in range(5))
    assert fc.is_hermitian(h + 0.3j*fc.N[n//2])
    # a loss that needs two electrons is zero in this sector
    assert fc.is_hermitian(h + 0.3j*fc.N[n//2] - 0.3j*fc.N[0]*fc.N[5])


def test_a_number_as_the_metric():
    sc = spinchain.Spin_Chain(["S=1/2"]*4)
    h = 0.3*sc.Sz[0]
    for i in range(3):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h)
    e = sc.gs_energy(mode="ED")
    assert sc.gs_energy_generalized(2.0) == pytest.approx(e/2, abs=1e-6)
