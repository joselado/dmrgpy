"""Sectors of a charge that is conserved modulo n only: the fermion parity Pf
of a chain with pairing and the clock charge T of a parafermion chain. The
references are dense matrices built here, restricted to the basis states of
one charge, and the BdG levels of a quadratic chain."""
import warnings

import numpy as np
import pytest
import scipy.linalg as la

from dmrgpy import fermionchain, parafermionchain, spinchain

BACKENDS = [3, "python"]


# -- dense reference ---------------------------------------------------------

def dense_modes(n):
    """c_0 ... c_{n-1} with the Jordan-Wigner string, and the parity"""
    a, z = np.array([[0., 1.], [0., 0.]]), np.diag([1., -1.])
    out = []
    for i in range(n):
        m = np.eye(1)
        for k in range(n):
            m = np.kron(m, z if k < i else a if k == i else np.eye(2))
        out.append(m)
    q = np.rint(np.diag(sum(c.T@c for c in out))).astype(int) % 2
    return out, q


def dense_clock(n, Z):
    """The shift and the clock matrix of every site, and the clock charge"""
    s = np.roll(np.eye(Z), 1, axis=1)
    t = np.diag(np.exp(2j*np.pi*np.arange(Z)/Z))

    def at(m, i):
        return np.kron(np.kron(np.eye(Z**i), m), np.eye(Z**(n - 1 - i)))
    q = sum(np.rint(np.diag(at(np.diag(np.arange(Z)), i))).astype(int)
            for i in range(n)) % Z
    return [at(s, i) for i in range(n)], [at(t, i) for i in range(n)], q


def dag(x):
    return x.conj().T if isinstance(x, np.ndarray) else x.get_dagger()


def mul(*xs):
    out = xs[0]
    for x in xs[1:]:
        out = out@x if isinstance(x, np.ndarray) else out*x
    return out


def paired_chain(C, Cd, seed=1, U=0.8):
    """A chain with complex hopping and pairing, disorder and interaction"""
    rng, n = np.random.default_rng(seed), len(C)
    h = 0
    for i in range(n - 1):
        t = (1 + 0.4*rng.random())*np.exp(2j*rng.random())
        d = 0.6*np.exp(6j*rng.random())
        h = h + t*mul(Cd[i], C[i+1]) + d*mul(C[i], C[i+1])
    h = h + dag(h)
    for i in range(n):
        h = h + 0.5*rng.normal()*mul(Cd[i], C[i])
    for i in range(n - 1):
        h = h + U*mul(Cd[i], C[i], Cd[i+1], C[i+1])
    return h


def clock_chain(S, T, chiral=0.3):
    h = 0
    for i in range(len(S) - 1):
        h = h - (1 + 0.1*i)*np.exp(1j*chiral)*mul(dag(S[i]), S[i+1])
    for i in range(len(S)):
        h = h - 0.8*np.exp(0.2j)*T[i]
    return h + dag(h)


def sector_states(H, q, v):
    """The levels of one charge, and their vectors on the full space"""
    s = np.flatnonzero(q == v)
    e, u = np.linalg.eigh(H[np.ix_(s, s)])
    full = np.zeros((len(q), len(s)), complex)
    full[s] = u
    return e, full


# -- models ------------------------------------------------------------------

def spinless(version, n=6):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    return fc, fc.C, fc.Cdag


def interleaved(version, n=6):
    fc = fermionchain.Spinful_Fermionic_Chain(n//2, itensor_version=version)
    return fc, fc.C, fc.Cdag


def native(version, n=6):
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n//2,
                                                     itensor_version=version)
    return (fc, [x for p in zip(fc.Cup, fc.Cdn) for x in p],
            [x for p in zip(fc.Cdagup, fc.Cdagdn) for x in p])


def parafermions(version, Z, n=4):
    pc = parafermionchain.Parafermionic_Chain(n, Z=Z, itensor_version=version)
    pc.set_hamiltonian(clock_chain(pc.Sig, pc.Tau))
    return pc


def settings(c, maxm=40, nsweeps=10):
    c.maxm, c.nsweeps = maxm, nsweeps
    return c


@pytest.mark.parametrize("version", ["ED"] + BACKENDS)
@pytest.mark.parametrize("model", [spinless, interleaved, native])
def test_parity_sectors_of_a_paired_chain(model, version):
    """The three lowest levels of each parity"""
    c, q = dense_modes(6)
    H = paired_chain(c, [x.T for x in c])
    mode = "ED" if version == "ED" else "DMRG"
    fc, C, Cd = model("python" if version == "ED" else version)
    settings(fc).set_hamiltonian(paired_chain(C, Cd))
    for v in (0, 1):
        fc.set_conserved_sector(Pf=v)
        e = np.sort(fc.get_excited(n=3, mode=mode))
        assert e == pytest.approx(sector_states(H, q, v)[0][:3], abs=1e-6)


@pytest.mark.parametrize("version", ["ED"] + BACKENDS)
@pytest.mark.parametrize("Z,n", [(3, 4), (4, 3)])
def test_clock_sectors(Z, n, version):
    """The two lowest levels of each clock charge of a chiral chain"""
    S, T, q = dense_clock(n, Z)
    H = clock_chain(S, T)
    pc = settings(parafermions("python" if version == "ED" else version, Z, n))
    for v in range(Z):
        pc.set_conserved_sector(T=v)
        e = np.sort(pc.get_excited(n=2, mode="ED" if version == "ED"
                                   else "DMRG"))
        assert e == pytest.approx(sector_states(H, q, v)[0][:2], abs=1e-6)


@pytest.mark.parametrize("version", ["ED"] + BACKENDS)
@pytest.mark.parametrize("model", [interleaved, native])
def test_parity_and_spin(model, version):
    """Singlet pairing conserves Sz and the parity: both fixed together"""
    def h(C, Cd):
        out = 0
        for i in range(4):  # the hopping of each spin
            out = out - mul(Cd[i], C[i+2])
        for i in range(3):
            out = out + 0.4*np.exp(1j*i)*mul(C[2*i], C[2*i+1])
        out = out + dag(out)
        for i in range(3):
            out = out + 2.*mul(Cd[2*i], C[2*i], Cd[2*i+1], C[2*i+1])
            out = out - 0.3*mul(Cd[2*i], C[2*i])
        return out
    c, q = dense_modes(6)
    sz = np.rint(np.diag(sum((-1)**i*c[i].T@c[i] for i in range(6)))).astype(int)
    H = h(c, [x.T for x in c])
    fc, C, Cd = model("python" if version == "ED" else version)
    settings(fc).set_hamiltonian(h(C, Cd))
    for p, s in ((0, 0), (1, 1), (1, -1), (0, 2)):
        ref = sector_states(H, 10*q + sz, 10*p + s)[0][0]
        fc.set_conserved_sector(Pf=p, Sz=s)
        e = fc.gs_energy(mode="ED" if version == "ED" else "DMRG")
        assert e == pytest.approx(ref, abs=1e-6)


# -- quadratic chains --------------------------------------------------------

def bdg_energies(h, d):
    """The lowest energies of the even and of the odd sector of
    sum h_ij c+_i c_j + 1/2 sum (d_ij c+_i c+_j + h.c.). The parity of the
    ground state is the sign of the Pfaffian in the Majorana basis, read
    against that of the empty chain"""
    def majorana(h, d):
        n = len(h)
        U = np.zeros((2*n, 2*n), complex)
        for j in range(n):
            U[j, 2*j:2*j+2] = 0.5, 0.5j
            U[n+j, 2*j:2*j+2] = 0.5, -0.5j
        B = np.block([[h, d], [-d.conj(), -h.T]])
        M = 0.5*U.conj().T@B@U
        return (2*(M - M.T)/1j).real

    def pfaffian(A):
        T, Q = la.schur(A, output="real")
        x = np.diag(T, 1)[::2]
        assert np.allclose(np.abs(T).sum(), 2*np.abs(x).sum())
        return np.sign(la.det(Q)*np.prod(np.sign(x))), np.abs(x)
    s, e = pfaffian(majorana(h, d))
    s0, _ = pfaffian(majorana(np.eye(len(h)), 0*h))
    e0 = np.trace(h).real/2 - e.sum()/2
    e1 = e0 + e.min()
    return (e0, e1) if s == s0 else (e1, e0)


@pytest.mark.parametrize("version", BACKENDS)
def test_both_parities_of_a_long_chain(version):
    """20 sites with disorder and complex pairing. The upper parity must not
    fall to the lower one, whichever that is"""
    n, order = 20, set()
    for seed, disorder in ((101, 2.), (102, 3.)):
        rng = np.random.default_rng(seed)
        t = 1 + 0.4*rng.random(n-1)*np.exp(2j*rng.random(n-1))
        p = 0.6*np.exp(6j*rng.random(n-1))
        mu = disorder*rng.normal(size=n)
        h, d = np.diag(mu).astype(complex), np.zeros((n, n), complex)
        fc = settings(fermionchain.Fermionic_Chain(n, itensor_version=version))
        H = 0
        for i in range(n - 1):
            h[i, i+1], h[i+1, i] = t[i], np.conj(t[i])
            d[i+1, i], d[i, i+1] = np.conj(p[i]), -np.conj(p[i])
            H = H + t[i]*fc.Cdag[i]*fc.C[i+1] + p[i]*fc.C[i]*fc.C[i+1]
        H = H + H.get_dagger() + sum(mu[i]*fc.N[i] for i in range(n))
        fc.set_hamiltonian(H)
        ref = bdg_energies(h, d)
        order.add(ref[0] < ref[1])
        for v in (0, 1):
            fc.set_conserved_sector(Pf=v)
            assert fc.gs_energy() == pytest.approx(ref[v], abs=1e-6)
    assert len(order) == 2  # both parities were the lower one once


@pytest.mark.parametrize("version", BACKENDS)
def test_majorana_end_modes(version):
    """At t=Delta, mu=0 the two parities are degenerate. Each one has the
    entropy log 2 on every bond, and the end modes give i g_0 g_{2n-1} = +-1
    with a sign fixed by the parity"""
    n = 12
    mc = settings(fermionchain.Majorana_Chain(2*n, itensor_version=version),
                  maxm=20)
    G = mc.G
    mc.set_hamiltonian(sum(2j*G[2*i+1]*G[2*i+2] for i in range(n - 1)))
    ends = []
    for v in (0, 1):
        mc.set_conserved_sector(Pf=v)
        assert mc.gs_energy() == pytest.approx(-(n - 1), abs=1e-8)
        for b in (0, n//2):
            s = mc.get_bond_entropy(mc.get_gs(), b, b+1)
            assert s == pytest.approx(np.log(2), abs=1e-6)
        ends.append(complex(mc.vev(2j*G[0]*G[2*n-1])).real)
    assert np.abs(ends) == pytest.approx(1., abs=1e-6)
    assert ends[0] == pytest.approx(-ends[1], abs=1e-6)


# -- readers -----------------------------------------------------------------

ES, DELTA = np.linspace(-6., 8., 71), 0.3


def lehmann(H, g, e0, A, B, es=ES):
    e, v = np.linalg.eigh(H)
    x = (g.conj()@A@v)*(v.conj().T@B@g)
    w = es[:, None] - (e - e0)[None, :]
    return (DELTA/np.pi/(w**2 + DELTA**2))@x


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("submode", ["CVM_explicit", "SECTOR"])
def test_correlators_of_a_parity_sector(version, submode):
    """(C_1, Cdag_2) from the odd ground state goes through the even states,
    (N_1, N_3) through the odd ones, with every state kept"""
    c, q = dense_modes(4)
    H = paired_chain(c, [x.T for x in c])
    e, g = sector_states(H, q, 1)
    fc, C, Cd = spinless(version, 4)
    settings(fc).set_hamiltonian(paired_chain(C, Cd))
    fc.set_conserved_sector(Pf=1)
    kw = dict(nex=8) if submode == "SECTOR" else {}
    es = ES if submode == "SECTOR" else ES[34:46:4]
    for A, B, a, b in ((C[1], Cd[2], c[1], c[2].T),
                       (fc.N[1], fc.N[3], c[1].T@c[1], c[3].T@c[3])):
        y = fc.get_dynamical_correlator(name=(A, B), es=es, delta=DELTA,
                                        submode=submode, **kw)[1]
        assert y == pytest.approx(lehmann(H, g[:, 0], e[0], a, b, es),
                                  abs=2e-4)


@pytest.mark.parametrize("version", BACKENDS)
def test_non_hermitian_level_of_each_parity(version):
    """The level of lowest real part with gain and loss on the sites"""
    c, q = dense_modes(5)

    def h(C, Cd):
        return paired_chain(C, Cd) + sum(
            0.3j*(-1)**i*mul(Cd[i], C[i]) for i in range(5))
    H = h(c, [x.T for x in c])
    fc, C, Cd = spinless(version, 5)
    settings(fc).set_hamiltonian(h(C, Cd))
    for v in (0, 1):
        s = np.flatnonzero(q == v)
        e = np.linalg.eigvals(H[np.ix_(s, s)])
        fc.set_conserved_sector(Pf=v)
        assert fc.gs_energy() == pytest.approx(e[np.argmin(e.real)], abs=1e-6)


@pytest.mark.parametrize("version", BACKENDS)
def test_correlators_of_a_clock_sector(version):
    """A pair that changes the clock charge by 1 and by 2 (Z=3)"""
    S, T, q = dense_clock(3, 3)
    H = clock_chain(S, T)
    e, g = sector_states(H, q, 2)
    pc = settings(parafermions(version, 3, 3))
    pc.set_conserved_sector(T=2)
    for A, B, a, b in ((pc.Sig[1], pc.Sigd[2], S[1], dag(S[2])),
                       (pc.Sigd[1], pc.Sig[2], dag(S[1]), S[2])):
        y = pc.get_dynamical_correlator(name=(A, B), es=ES, delta=DELTA,
                                        submode="SECTOR", nex=9)[1]
        assert y == pytest.approx(lehmann(H, g[:, 0], e[0], a, b), abs=2e-4)


@pytest.mark.parametrize("version", BACKENDS)
def test_thermal_average_of_one_parity(version):
    """The canonical average over the states of one parity"""
    c, q = dense_modes(6)
    H, O = paired_chain(c, [x.T for x in c]), c[1].T@c[2]
    fc, C, Cd = spinless(version)
    settings(fc, maxm=64, nsweeps=16).set_hamiltonian(paired_chain(C, Cd))
    T = 0.7
    for v in (0, 1):
        e, g = sector_states(H, q, v)
        p = np.exp(-(e - e[0])/T)
        ref = np.einsum("ak,ab,bk,k->", g.conj(), O, g, p/p.sum())
        fc.set_conserved_sector(Pf=v)
        assert fc.vev(Cd[1]*C[2], T=T) == pytest.approx(ref, abs=1e-5)


@pytest.mark.parametrize("version", ["ED"] + BACKENDS)
def test_a_term_that_breaks_the_charge_is_refused(version):
    """A single fermion operator in a parity sector"""
    fc, C, Cd = spinless("python" if version == "ED" else version, n=4)
    fc.set_conserved_sector(Pf=0)
    with pytest.raises(ValueError):
        fc.set_hamiltonian(paired_chain(C, Cd) + C[0] + Cd[0])
        fc.gs_energy(mode="ED" if version == "ED" else "DMRG")


# -- the sector and the energy that SECTOR measures from ---------------------

@pytest.mark.filterwarnings("ignore:get_dynamical_correlator")
@pytest.mark.parametrize("version", BACKENDS)
def test_reference_of_a_superposition_of_clock_charges(version):
    """A Z4 chain whose ground level holds the charges 1 and 3, so that a
    solve ends in any combination of the two. Their mean is near 2, a sector
    that starts far above: SECTOR has to take one of the two"""
    n, Z = 3, 4

    def h(S, T):
        out = 0
        for i in range(n):
            out = out + mul(T[i], T[i]) - 0.05*(T[i] + dag(T[i]))
        for i in range(n - 1):
            x = 0.3*mul(dag(S[i]), S[i+1])
            out = out - x - dag(x)
        return out
    S, T, q = dense_clock(n, Z)
    e = [sector_states(h(S, T), q, v)[0][0] for v in range(Z)]
    assert e[1] == pytest.approx(e[3], abs=1e-10) and e[2] > e[1] + 1.
    pc = settings(parafermions(version, Z, n))
    pc.set_hamiltonian(h(pc.Sig, pc.Tau))
    for _ in range(6):
        pc.restart()
        info = pc.get_dynamical_correlator(
            name=(pc.Sig[1], pc.Sigd[1]), es=ES, delta=DELTA, nex=1,
            submode="SECTOR", return_poles=True)[2]
        assert info["reference_sector"]["T"] in (1, 3)
        assert info["e0"] == pytest.approx(e[1], abs=1e-6)


@pytest.mark.parametrize("version", ["ED"] + BACKENDS)
def test_spectral_function_with_pairing_in_a_field(version):
    """A(w) of each spin with singlet pairing in a Zeeman field, against the
    Lehmann sum over every state. No particle number is fixed, so w=0 is the
    chemical potential in H, also where the sector fixes Sz"""
    def h(C, Cd):
        out = 0
        for i in range(2):
            out = out - mul(Cd[i], C[i+2])
        for i in range(2):
            out = out + 0.5*mul(C[2*i], C[2*i+1])
        out = out + dag(out)
        for k, mu in enumerate((0.7, 0.1, 0.8, 0.2)):
            out = out + mu*mul(Cd[k], C[k])
        return out
    c, _ = dense_modes(4)
    H = h(c, [x.T for x in c])
    e, v = np.linalg.eigh(H)
    fc, C, Cd = native("python" if version == "ED" else version, 4)
    settings(fc).set_hamiltonian(h(C, Cd))
    mode = "ED" if version == "ED" else "DMRG"
    for sector in ({}, dict(Pf=0), dict(Sz=0)):
        fc.set_conserved_sector(**sector)
        for k, spin in enumerate(("up", "dn")):
            ref = lehmann(H, v[:, 0], e[0], c[k], c[k].T) \
                + lehmann(H, v[:, 0], e[0], c[k].T, c[k], -ES)
            y = fc.get_spectral_function(i=0, spin=spin, es=ES, delta=DELTA,
                                         nex=8, mode=mode, quiet=True)[1]
            assert y == pytest.approx(ref, abs=2e-4)


@pytest.mark.parametrize("mode", ["DMRG", "ED"])
def test_thermal_spinon_chain_in_a_parity(mode):
    """One particle per site fixes the parity of a Spinon_Chain. The other
    parity has only states with an empty or a double site, whose average is
    not one of the spin chain"""
    n, T = 3, 0.5
    sc = settings(fermionchain.Spinon_Chain(n, itensor_version="python"))
    H = sum(s[i]*s[i+1] for s in (sc.Sx, sc.Sy, sc.Sz) for i in range(n - 1))
    sc.set_hamiltonian(H)
    e = np.array([-1.]*2 + [0.]*2 + [0.5]*4) # three spins 1/2, open
    p = np.exp(-e/T)
    sc.set_conserved_sector(Pf=1)
    assert sc.vev(H, T=T, mode=mode) == pytest.approx(p@e/p.sum(), abs=1e-4)
    sc.set_conserved_sector(Pf=0)
    with pytest.raises(ValueError):
        sc.vev(H, T=T, mode=mode)


@pytest.mark.parametrize("version", ["python", 3])
@pytest.mark.parametrize("parity", [0, 1])
def test_steady_state_of_an_open_chain_with_pairing(version, parity):
    """The steady state in one parity, against the null vector of the dense
    Lindbladian on the states of that parity."""
    from dmrgpy import lindblad
    n = 3
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    C, D, N = fc.C, fc.Cdag, fc.N
    h = sum(-D[i]*C[i+1] + 0.6*D[i]*D[i+1] for i in range(n-1))
    fc.set_hamiltonian(h + h.get_dagger()
                       + sum((0.3 + 0.2*i)*N[i] for i in range(n)))
    fc.set_conserved_sector(Pf=parity)
    jumps = [0.7*N[0], 0.5*N[1],
             0.4*(D[0]*C[1] + D[1]*C[0]) + 0.3*D[1]*D[2]]
    c = [np.eye(1)]*n
    for i in range(n):
        for k in range(n):
            site = (np.diag([1., -1.]) if k < i else np.eye(2) if k > i
                    else np.array([[0., 1.], [0., 0.]]))
            c[i] = np.kron(c[i], site)
    d = [x.T for x in c]
    num = [x@y for x, y in zip(d, c)]
    hm = sum(-d[i]@c[i+1] + 0.6*d[i]@d[i+1] for i in range(n-1))
    hm = hm + hm.T + sum((0.3 + 0.2*i)*num[i] for i in range(n))
    js = [0.7*num[0], 0.5*num[1],
          0.4*(d[0]@c[1] + d[1]@c[0]) + 0.3*d[1]@d[2]]
    k = np.where(np.diag(sum(num)).round() % 2 == parity)[0]
    hm, one = hm[np.ix_(k, k)], np.eye(len(k))
    js = [x[np.ix_(k, k)] for x in js]
    L = -1j*(np.kron(hm, one) - np.kron(one, hm.T)) + sum(
        np.kron(x, x) - 0.5*np.kron(x.T@x, one) - 0.5*np.kron(one, x.T@x)
        for x in js)
    rho = np.linalg.svd(L)[2][-1].conj().reshape(len(k), len(k))
    exact = [(np.trace(rho@x[np.ix_(k, k)])/np.trace(rho)).real for x in num]
    chain = lindblad.Lindblad_Chain(fc, jumps)
    got = [chain.steady_state_vev(O).real for O in N]
    assert got == pytest.approx(exact, abs=1e-3)


def test_a_spin_next_to_the_first_electron_carries_no_electron_number():
    """The v3 sweeps of such a sector take more noise. Without it a Kondo
    chain of 12 sites ended up to 3.6e-4 above its ground state in every
    solve, and only the comparison of two backends shows that
    (test_mixed_nf_sector.py)."""
    from dmrgpy import groundstate, mixedchain
    kondo = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2"]*2)
    for sector, neutral in ((dict(Nf=1), True), (dict(Pf=1), True),
                            (dict(Nf=1, Sz=1), False)):
        kondo.set_conserved_sector(**sector)
        assert groundstate._has_neutral_sites(kondo) == neutral
    electrons = fermionchain.Fermionic_Chain(4)
    electrons.set_conserved_sector(Pf=1)
    assert not groundstate._has_neutral_sites(electrons)
    clocks = parafermionchain.Parafermionic_Chain(3)
    clocks.set_conserved_sector(T=1)
    assert not groundstate._has_neutral_sites(clocks)


@pytest.mark.parametrize("version", ["python", 3])
def test_sector_spectrum_from_a_doublet(version):
    """The ground level of three spins is a doublet, and a solve ends in any
    combination of its two members. <Sz> then rounds to 0 at random, a charge
    that no state has. The curve of Sz is the same for both members."""
    es = np.linspace(-1, 4, 51)

    def curve(itensor_version, **kwargs):
        sc = spinchain.Spin_Chain(["S=1/2"]*3, itensor_version=itensor_version)
        sc.set_hamiltonian(sum(S[i]*S[i+1] for i in range(2)
                               for S in (sc.Sx, sc.Sy, sc.Sz)))
        return sc.get_dynamical_correlator(name=(sc.Sz[0], sc.Sz[0]), es=es,
                                           delta=0.2, **kwargs)[1].real
    exact = curve("python", mode="ED", submode="ED")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore") # no definite charge, on purpose
        for _ in range(6):
            assert curve(version, submode="SECTOR") == pytest.approx(
                exact, abs=1e-6)
