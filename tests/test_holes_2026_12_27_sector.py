"""Sectors of several charges, the parity Ps of the spins and the number of
excitations Nexc of spins coupled to bosons, long products of Sx and Sy, and
the moments of a pair that is a sum of charges. The references are dense
matrices built here, restricted to the basis states of the sector, and free
fermions."""
import itertools
import warnings

import numpy as np
import pytest
import scipy.linalg as la

from dmrgpy import fermionchain, spinchain, timedependent
from dmrgpy.bosonchain import SpinBoson_Chain
from dmrgpy.mixedchain import Mixed_Spin_Fermion_Chain

BACKENDS = [3, "python"]
SOLVERS = [("ED", 3), ("DMRG", 3), ("DMRG", "python")]


# -- dense reference ---------------------------------------------------------

def spin(d):
    """Sz and S+ of a spin with d states, the highest first"""
    s = (d - 1)/2
    m = s - np.arange(d)
    return np.diag(m), np.diag(np.sqrt(s*(s + 1) - m[1:]*(m[1:] + 1)), 1)


class Dense:
    """Matrices and charges of a list of modes: ("s", d) a spin and ("b", d)
    a boson with d states, "u" and "d" an up and a down electron"""

    def __init__(self, modes):
        self.dims = [m[1] if isinstance(m, tuple) else 2 for m in modes]
        self.fermion = [m in ("u", "d") for m in modes]
        st = np.array(list(itertools.product(*map(range, self.dims))))
        self.q = {k: np.zeros(len(st), int)
                  for k in ("Nf", "Sz", "Nb", "Nexc", "Ps")}
        for m, x in zip(modes, st.T):
            up = x if m == "u" else m[1] - 1 - x if m[0] == "s" else 0*x
            if m[0] == "b":
                self.q["Nb"] += x
            elif m[0] == "s":
                self.q["Sz"] += m[1] - 1 - 2*x
            else:
                self.q["Nf"] += x
                self.q["Sz"] += x if m == "u" else -x
            self.q["Ps"] += up
            self.q["Nexc"] += up + (x if m[0] == "b" else 0)
        self.q["Pb"] = self.q["Nexc"] % 2
        self.q["Ps"] = self.q["Ps"] % 2
        self.q["Pf"] = self.q["Nf"] % 2

    def at(self, i, m):
        out = np.eye(1)
        for k, d in enumerate(self.dims):
            string = self.fermion[i] and self.fermion[k] and k < i
            out = np.kron(out, m if k == i else np.diag([1., -1.]) if string
                          else np.eye(d))
        return out

    def lower(self, i):  # A of a boson, C of an electron
        return self.at(i, np.diag(np.sqrt(np.arange(1., self.dims[i])), 1))

    def block(self, H, sector):
        ok = np.all([self.q[k] == v for k, v in sector.items()], axis=0)
        return H[np.ix_(ok, ok)]


def dag(x):
    return x.conj().T if isinstance(x, np.ndarray) else x.get_dagger()


def mul(*xs):
    out = xs[0]
    for x in xs[1:]:
        out = out@x if isinstance(x, np.ndarray) else out*x
    return out


def solve(fc, H, sector, mode="DMRG"):
    fc.set_hamiltonian(H)
    fc.set_conserved_sector(**sector)
    return fc.gs_energy(mode=mode)


# -- models: a chain, its dense space, and H written once for both -----------

def light_matter(version):
    """Three spins in two cavities with a complex exchange (Tavis-Cummings)"""
    labels = ["B4", "S=1/2", "S=1", "B3", "S=1/2"]
    fc = SpinBoson_Chain(labels, itensor_version=version)
    D = Dense([("b", 4), ("s", 2), ("s", 3), ("b", 3), ("s", 2)])

    def ham(a, sp, sz):
        h = sum(g*mul(a[b], sp[s]) for g, b, s in
                ((.4, 0, 1), (.3, 0, 2), (.5, 3, 2), (.35, 3, 4)))
        h = h + (.3 + .4j)*mul(sp[1], dag(sp[2])) + .2j*mul(dag(a[0]), a[3])
        h = h + dag(h)
        for w, b in ((.8, 0), (1.1, 3)):
            h = h + w*mul(dag(a[b]), a[b])
        for w, s in ((.9, 1), (.7, 2), (-1.2, 4)):
            h = h + w*sz[s]
        return h
    A = {b: fc.A[b] for b in (0, 3)}
    Sp = {s: fc.Sx[s] + 1j*fc.Sy[s] for s in (1, 2, 4)}
    Sz = {s: fc.Sz[s] for s in (1, 2, 4)}
    a = {b: D.lower(b) for b in A}
    sp = {s: D.at(s, spin(D.dims[s])[1]) for s in Sp}
    sz = {s: D.at(s, spin(D.dims[s])[0]) for s in Sz}
    return fc, D, ham(A, Sp, Sz), ham(a, sp, sz), \
        [dict(Nexc=2), dict(Nexc=5), dict(Pb=1)]


def paired_electrons(version, native=True):
    """Electrons with pairs of equal spin and a complex hopping: the parity
    of each spin is conserved, and no number"""
    cls = fermionchain.Spinful_Fermionic_Chain_Native if native else \
        fermionchain.Spinful_Fermionic_Chain
    n = 3
    fc = cls(n, itensor_version=version)
    D = Dense(["u", "d"]*n)

    def ham(up, dn):
        h = 0
        for i in range(n - 1):
            h = h + np.exp(.3j)*mul(dag(up[i]), up[i+1]) \
                + .8*np.exp(-.5j)*mul(dag(dn[i]), dn[i+1]) \
                + .5*mul(up[i], up[i+1]) + .4j*mul(dn[i], dn[i+1])
        h = h + dag(h)
        for i in range(n):
            nu, nd = mul(dag(up[i]), up[i]), mul(dag(dn[i]), dn[i])
            h = h + 2.*mul(nu, nd) - (.9 + .1*i)*nu - (1.2 - .2*i)*nd
        return h
    return fc, D, ham(fc.Cup, fc.Cdn), \
        ham([D.lower(2*i) for i in range(n)],
            [D.lower(2*i + 1) for i in range(n)]), \
        [dict(Pf=1, Ps=0), dict(Pf=1, Ps=1), dict(Pf=0, Ps=1)]


def electrons_and_spins(version):
    """A spin-1 between electrons that flips the spin in pairs only"""
    fc = Mixed_Spin_Fermion_Chain(["F", "S=1", "F", "S=1/2"],
                                  itensor_version=version)
    D = Dense(["u", "d", ("s", 3), "u", "d", ("s", 2)])

    def ham(up, dn, sp, sz):
        h = sum(np.exp(.4j)*mul(dag(c[0]), c[1]) for c in (up, dn))
        for i in (0, 1):
            h = h + .6*mul(dag(up[i]), dn[i], sp[0])
            h = h + .7*mul(dag(up[i]), dn[i], dag(sp[1]))
        h = h + .3*mul(sp[0], sp[0]) + .25j*mul(sp[0], sp[1])
        h = h + dag(h) + .4*sz[0] - .3*sz[1]
        for i in (0, 1):
            h = h + 1.5*mul(dag(up[i]), up[i], dag(dn[i]), dn[i])
        return h
    Sp = [fc.Sx[i] + 1j*fc.Sy[i] for i in (1, 3)]
    sp = [D.at(k, spin(D.dims[k])[1]) for k in (2, 5)]
    sz = [D.at(k, spin(D.dims[k])[0]) for k in (2, 5)]
    return fc, D, \
        ham([fc.Cup[0], fc.Cup[2]], [fc.Cdn[0], fc.Cdn[2]], Sp,
            [fc.Sz[1], fc.Sz[3]]), \
        ham([D.lower(0), D.lower(3)], [D.lower(1), D.lower(4)], sp, sz), \
        [dict(Nf=1, Ps=1), dict(Nf=2, Ps=0), dict(Nf=3, Ps=1)]


def electrons_and_phonons(version):
    """Two electron sites and two modes: the phonons flip the spin"""
    fc = Mixed_Spin_Fermion_Chain(["F", "B3", "F", "B4"],
                                  itensor_version=version)
    D = Dense(["u", "d", ("b", 3), "u", "d", ("b", 4)])

    def ham(up, dn, a):
        h = sum(np.exp(.4j)*mul(dag(c[0]), c[1]) for c in (up, dn))
        for g, i, b in ((.5, 0, 0), (.3j, 1, 0), (.6, 1, 1)):
            h = h + g*mul(dag(up[i]), dn[i], a[b] + dag(a[b]))
        h = h + dag(h)
        for i in (0, 1):
            nu, nd = mul(dag(up[i]), up[i]), mul(dag(dn[i]), dn[i])
            h = h + 1.5*mul(nu, nd) + .3*nu + (.8 + .2*i)*mul(dag(a[i]), a[i])
        return h
    return fc, D, \
        ham([fc.Cup[0], fc.Cup[2]], [fc.Cdn[0], fc.Cdn[2]],
            [fc.A[1], fc.A[3]]), \
        ham([D.lower(0), D.lower(3)], [D.lower(1), D.lower(4)],
            [D.lower(2), D.lower(5)]), \
        [dict(Nf=1, Pb=1), dict(Nf=2, Pb=0), dict(Nf=3, Pb=0)]


@pytest.mark.parametrize("mode,version", SOLVERS)
@pytest.mark.parametrize("model", [light_matter, paired_electrons,
                                   electrons_and_spins,
                                   electrons_and_phonons])
def test_sectors_of_several_charges(model, mode, version):
    fc, D, H, h, sectors = model(version)
    assert np.abs(h - h.conj().T).max() < 1e-12
    for sector in sectors:
        assert solve(fc, H, sector, mode) == pytest.approx(
            la.eigvalsh(D.block(h, sector))[0], abs=1e-6)


@pytest.mark.parametrize("version", BACKENDS)
def test_a_charge_that_the_others_fix(version):
    """Two excitations and one boson leave one step of the spin, and no
    state has another parity"""
    fc, D, H, h, _ = light_matter(version)
    # a chain with no transfer between light and matter conserves both
    H = sum(w*fc.N[i] for w, i in ((.8, 0), (1.1, 3))) \
        + .5*(fc.Sx[1]*fc.Sx[2] + fc.Sy[1]*fc.Sy[2]) - .7*fc.Sz[4]
    fc.set_hamiltonian(H)
    fc.set_conserved_sector(Nexc=2, Nb=1, Ps=1)
    e = fc.gs_energy()
    assert e == pytest.approx(fc.gs_energy(mode="ED"), abs=1e-7)
    with pytest.raises(ValueError):
        fc.set_conserved_sector(Nexc=2, Nb=1, Ps=0)


# -- the Ising chain in a transverse field: free fermions --------------------

def ising_levels(J, h):
    """The lowest energy of H = -sum J Sx Sx - sum h Sz in each parity of the
    number of up spins, from the Bogoliubov levels of its fermions"""
    n = len(h)
    # Sz = c^dag c - 1/2, Sx_i Sx_i+1 = (c_i^dag - c_i)(c_i+1^dag + c_i+1)/4
    A, B = -np.diag(h).astype(float), np.zeros((n, n))
    for i, j in enumerate(J):
        A[i, i+1] = A[i+1, i] = -j/4
        B[i, i+1], B[i+1, i] = -j/4, j/4
    phi, eps, _ = la.svd(A - B)
    e0 = (sum(h) + np.trace(A) - sum(eps))/2
    # det(A - B) > 0: the vacuum of the quasiparticles is even
    even = np.linalg.det(A - B) > 0
    lo, hi = e0, e0 + min(eps)
    return (lo, hi) if even else (hi, lo)


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("field", [.2, .7])
def test_parities_of_an_ising_chain(version, field):
    """Both sides of the transition, 16 spins"""
    n = 16
    rng = np.random.default_rng(3)
    J = 1 + .3*rng.random(n - 1)
    h = field*(1 + .2*rng.random(n))
    fc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    H = -sum(J[i]*fc.Sx[i]*fc.Sx[i+1] for i in range(n - 1)) \
        - sum(h[i]*fc.Sz[i] for i in range(n))
    for p, e in enumerate(ising_levels(J, h)):
        assert solve(fc, H, dict(Ps=p)) == pytest.approx(e, abs=1e-6)


# -- long products of Sx and Sy ----------------------------------------------

@pytest.mark.parametrize("version", BACKENDS)
def test_long_products_of_spins_in_a_sector(version):
    """(S_i.S_j)^3 of spins 3/2 holds up to six factors Sx and Sy"""
    ds = [4, 3, 4]
    fc = spinchain.Spin_Chain(["S=3/2", "S=1", "S=3/2"],
                              itensor_version=version)
    D = Dense([("s", d) for d in ds])
    H, h = 0, 0
    for (i, j), (a, b) in (((0, 1), (.3, .2)), ((1, 2), (-.5, .1))):
        X = fc.Sx[i]*fc.Sx[j] + fc.Sy[i]*fc.Sy[j] + fc.Sz[i]*fc.Sz[j]
        flip = D.at(i, spin(ds[i])[1])@D.at(j, spin(ds[j])[1].T)
        x = (flip + flip.T)/2 \
            + D.at(i, spin(ds[i])[0])@D.at(j, spin(ds[j])[0])
        H = H + X + a*X*X + b*X*X*X
        h = h + x + a*x@x + b*x@x@x
    for sz in (0, 4):
        assert solve(fc, H, dict(Sz=sz)) == pytest.approx(
            la.eigvalsh(D.block(h, dict(Sz=sz)))[0], abs=1e-6)


# -- the moments of Sx in a sector of Sz -------------------------------------

@pytest.mark.parametrize("mode,version", SOLVERS)
def test_moments_of_a_pair_of_two_charges(mode, version):
    """<Sx_1 T_k(H) Sx_2> of a chain in a field: the sectors above and below
    have different bands"""
    n = 6
    fc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    D = Dense([("s", 2)]*n)
    sz, sp = spin(2)
    H, h = 0, 0
    for i in range(n - 1):
        H = H + fc.Sx[i]*fc.Sx[i+1] + fc.Sy[i]*fc.Sy[i+1] \
            + .5*fc.Sz[i]*fc.Sz[i+1]
        f = D.at(i, sp)@D.at(i+1, sp.T)
        h = h + (f + f.T)/2 + .5*D.at(i, sz)@D.at(i+1, sz)
    H = H + sum((.4 + .1*i)*fc.Sz[i] for i in range(n))
    h = h + sum((.4 + .1*i)*D.at(i, sz) for i in range(n))
    fc.set_hamiltonian(H)
    fc.set_conserved_sector(Sz=0)
    mus, emin, emax, scale, _, _ = fc.get_dynamical_correlator_moments(
        name=(fc.Sx[1], fc.Sx[2]), delta=.3, mode=mode)
    ok = D.q["Sz"] == 0
    gs = np.zeros(len(h))
    gs[ok] = la.eigh(D.block(h, dict(Sz=0)))[1][:, 0]
    x = (h - (emin + emax)/2*np.eye(len(h)))*scale
    sx = [D.at(i, (sp + sp.T)/2) for i in (1, 2)]
    bra, t0 = sx[0]@gs, sx[1]@gs
    t1, exact = x@t0, []
    for _ in range(len(mus)):
        exact.append(bra@t0)
        t0, t1 = t1, 2*x@t1 - t0
    assert np.abs(np.array(mus) - exact).max() < 1e-6


# -- one-site sweeps in a sector ---------------------------------------------

def test_bond_expansion_in_a_sector():
    """dmrg_method="CBE" and tevol_method="TDVP_CBE" with three fermions on
    twelve sites, and a quench of the first site"""
    n = 12
    for version in BACKENDS:
        fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
        t = [np.exp(.2j*i) for i in range(n - 1)]
        H = sum(t[i]*fc.Cdag[i]*fc.C[i+1] for i in range(n - 1))
        H = H + H.get_dagger() + sum(.3*(-1)**i*fc.N[i] for i in range(n))
        h = np.diag(t, 1) + np.diag(np.conj(t), -1) \
            + np.diag(.3*(-1.)**np.arange(n))
        fc.dmrg_method, fc.tevol_method = "CBE", "TDVP_CBE"
        nt, dt = 11, .1
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            e = solve(fc, H, dict(Nf=3))
            _, n1 = timedependent.evolve_and_measure(
                fc, operator=fc.N[1], nt=nt, dt=dt, h=H + 2*fc.N[0])
        levels, orb = la.eigh(h)
        assert e == pytest.approx(levels[:3].sum(), abs=1e-6)
        h[0, 0] += 2
        exact = [(np.abs(la.expm(-1j*k*dt*h)[1]@orb[:, :3])**2).sum()
                 for k in range(nt)]
        assert np.abs(np.real(n1) - exact).max() < 1e-4


# -- resolvents in a sector ---------------------------------------------------

@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("submode", ["CVM", "CVM_explicit"])
def test_resolvent_of_a_pair_inside_a_sector(version, submode):
    """The hopping between two orbitals against a spin, with complex weights,
    from the lowest state of a sector: the exact Lehmann sum in the sector"""
    fc, D, H, h, sectors = electrons_and_spins(version)
    sector = sectors[0]
    solve(fc, H, sector)
    e, u = la.eigh(D.block(h, sector))
    a = D.block(dag(D.lower(0))@D.lower(3), sector)
    b = D.block(D.at(2, spin(3)[0]), sector)
    es, delta = np.linspace(.3, 3., 4), .2
    w = (u[:, 0].conj()@a@u)*(u.conj().T@b@u[:, 0])
    ref = np.array([np.sum(w*delta/np.pi/((x - e + e[0])**2 + delta**2))
                    for x in es])
    assert np.abs(ref.imag).max() > .05*np.abs(ref).max()
    y = fc.get_dynamical_correlator(name=(fc.Cdagup[0]*fc.Cup[2], fc.Sz[1]),
                                    es=es, delta=delta, submode=submode)[1]
    assert np.abs(y - ref).max() < 1e-5*np.abs(ref).max()


@pytest.mark.parametrize("version", BACKENDS)
def test_linear_solve_by_sweeps_in_a_sector(version):
    """<x|S^z|x>/<b|b> of x = (z - H)^-1 b, b = S^z|0>, in a sector"""
    fc, D, H, h, sectors = electrons_and_spins(version)
    sector = sectors[1]
    solve(fc, H, sector)
    m = D.block(h, sector)
    e, u = la.eigh(m)
    sz = D.block(D.at(2, spin(3)[0]), sector)
    b, z = sz@u[:, 0], e[0] + 1. + .2j
    x = la.solve(z*np.eye(len(m)) - m, b)
    fc.inverse_solver = "sweep"
    B = fc.Sz[1]*fc.get_gs()
    X = fc.applyinverse(z - H, B, delta=1e-9)
    assert B.dot(X) == pytest.approx(b.conj()@x, abs=1e-6)
    assert X.aMb(fc.Sz[1], X) == pytest.approx(x.conj()@sz@x, abs=1e-6)


# -- EX from a given state ---------------------------------------------------

@pytest.mark.parametrize("mode,version", SOLVERS)
def test_lowest_states_seen_from_an_excited_state(mode, version):
    """<C_1 ... Cdag_1> with submode="EX" from the first excited state of
    three fermions on six sites, and at T > 0 from all of them"""
    n = 6
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    H = sum(np.exp(.3j*i)*fc.Cdag[i]*fc.C[i+1] for i in range(n - 1))
    H = H + H.get_dagger() + sum(.2*i*fc.N[i] for i in range(n)) \
        + 1.5*sum(fc.N[i]*fc.N[i+1] for i in range(n - 1))
    fc.set_hamiltonian(H)
    D = Dense(["u"]*n)
    c = [D.lower(i) for i in range(n)]
    h = sum(np.exp(.3j*i)*c[i].T@c[i+1] for i in range(n - 1))
    h = h + h.conj().T + sum(.2*i*c[i].T@c[i] for i in range(n)) \
        + 1.5*sum(c[i].T@c[i]@c[i+1].T@c[i+1] for i in range(n - 1))
    fc.set_conserved_sector(Nf=3)
    q3, q4 = D.q["Nf"] == 3, D.q["Nf"] == 4
    e3, v3 = la.eigh(h[np.ix_(q3, q3)])
    e4, v4 = la.eigh(h[np.ix_(q4, q4)])
    w = np.abs(v4.conj().T@c[1].T[np.ix_(q4, q3)]@v3)**2
    es, delta = np.linspace(-2, 6, 40), .2

    def exact(p):
        return sum(p[a]*w[b, a]*delta/np.pi/((es - e4[b] + e3[a])**2
                                             + delta**2)
                   for a in range(len(p)) for b in range(len(e4)))
    kw = dict(name=(fc.C[1], fc.Cdag[1]), submode="EX", mode=mode, es=es,
              delta=delta, nex=20)
    if mode == "ED" or version == "python":  # 20 states of 20
        p = np.exp(-(e3 - e3[0])/.8)
        _, y = fc.get_dynamical_correlator(T=.8, **kw)
        assert np.abs(y - exact(p/p.sum())).max() < 1e-4
    fc.set_gs(fc.get_excited_states(n=2, mode=mode)[1][1])
    _, y = fc.get_dynamical_correlator(**kw)
    assert np.abs(y - exact([0., 1.])).max() < 1e-4


# -- the charge gap in a sector of several charges ---------------------------

@pytest.mark.parametrize("mode,version", SOLVERS)
def test_charge_gap_keeps_the_charges_an_electron_does_not_change(mode, version):
    """Electrons over a mode that feels their number: an added electron
    leaves the number of bosons as it is. Where it can go up or down it
    changes the parity Pb or not, and the lower one counts."""
    def low(D, h, sector):
        return la.eigvalsh(D.block(h, sector))[0]
    fc, D, H, h, _ = electrons_and_phonons(version)
    fc.set_hamiltonian(H)
    # the parity alone: N is that of the lowest level
    levels = [low(D, h, dict(Nf=n, Pb=1)) for n in range(5)]
    n = int(np.argmin(levels))
    added = min(low(D, h, dict(Nf=n + 1, Pb=p)) for p in (0, 1))
    for sector in (dict(Nf=n, Pb=1), dict(Pb=1)):
        fc.set_conserved_sector(**sector)
        assert fc.get_charge_gap(mode=mode) == pytest.approx(
            added - levels[n], abs=1e-6)

    def ham(up, dn, a):
        h = sum(np.exp(.4j)*mul(dag(c[0]), c[1]) for c in (up, dn))
        h = h + .3*mul(dag(a[0]), a[1])
        h = h + dag(h)
        for i in (0, 1):
            nu, nd = mul(dag(up[i]), up[i]), mul(dag(dn[i]), dn[i])
            nb = mul(dag(a[i]), a[i])
            h = h + 1.5*mul(nu, nd) - (.3 + .2*i)*mul(nu + nd, nb) + nb
        return h
    h = ham([D.lower(0), D.lower(3)], [D.lower(1), D.lower(4)],
            [D.lower(2), D.lower(5)])
    fc.set_conserved_sector()
    fc.set_hamiltonian(ham([fc.Cup[0], fc.Cup[2]], [fc.Cdn[0], fc.Cdn[2]],
                           [fc.A[1], fc.A[3]]))
    fc.set_conserved_sector(Nf=1, Nb=2)
    assert fc.get_charge_gap(mode=mode) == pytest.approx(
        low(D, h, dict(Nf=2, Nb=2)) - low(D, h, dict(Nf=1, Nb=2)), abs=1e-6)


@pytest.mark.parametrize("version", (3, "python"))
def test_a_linear_solve_that_leaves_the_sector_is_refused(version):
    """A small part of A that leaves the sector was dropped in silence"""
    sc = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=version)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] for i in range(3))
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    sc.inverse_solver = "sweep"
    with pytest.raises(ValueError):
        sc.applyinverse(3. + .5j - h - 1e-3*sc.Sx[0], sc.get_gs())
