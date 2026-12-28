"""Readers and states of the site types that had no answer before the night
of 2026-12-28: density matrices and entropies of several sites, of a given
state and at T>0, the readers of a class that has the operators for them, an
operator of toMPO() on an ED state, S+ and S- on ED, a state that goes to
another conserved sector, and random product states. The references are dense
matrices built here, with their own Jordan-Wigner strings."""

import functools

import numpy as np
import pytest

from dmrgpy import bosonchain, fermionchain, mixedchain, spinchain
from dmrgpy.randommps import random_product_state

BACKENDS = ["ED", 3, "python"]
F2 = np.diag([1., -1.])
C2 = np.array([[0., 1.], [0., 0.]])


def _local(code):
    """(matrices by name, the Jordan-Wigner string, the odd names)"""
    code = int(code)
    if code == 0:
        return dict(C=C2, Cdag=C2.T, N=C2.T@C2), F2, {"C", "Cdag"}
    if code == 1:  # empty, up, down, both
        p = np.ix_([0, 2, 1, 3], [0, 2, 1, 3])
        up, dn = np.kron(C2, np.eye(2))[p], np.kron(F2, C2)[p]
        o = dict(Cup=up, Cdn=dn, Cdagup=up.T, Cdagdn=dn.T, Nup=up.T@up,
                 Ndn=dn.T@dn, Ntot=up.T@up+dn.T@dn)
        return o, np.diag([1., -1., -1., 1.]), {"Cup", "Cdn", "Cdagup",
                                                "Cdagdn"}
    if code > 100:
        d = code-100
        a = np.diag(np.sqrt(np.arange(1, d)), 1)
        return dict(A=a, Adag=a.T, N=np.diag(np.arange(d)*1.)), np.eye(d), ()
    s = (code-1)/2.
    m = s-np.arange(code)
    sp = np.diag(np.sqrt(s*(s+1)-m[1:]*m[:-1]), 1)
    o = {"Sx": (sp+sp.T)/2, "Sy": (sp-sp.T)/2j, "Sz": np.diag(m), "S+": sp,
         "S-": sp.T}
    return o, np.eye(code), ()


class Dense:
    """Dense matrices of the operators of a chain, site 0 the slowest"""
    def __init__(self, chain):
        self.loc = [_local(c) for c in chain.sites]
        self.dims = [len(x[1]) for x in self.loc]
        self.dim = int(np.prod(self.dims))

    def site(self, name, i):
        o, _, odd = self.loc[i]
        ms = [np.eye(d) for d in self.dims]
        if name != "Id":
            ms[i] = o[name]
        if name in odd:
            ms[:i] = [x[1] for x in self.loc[:i]]
        return functools.reduce(np.kron, ms)

    def __call__(self, op):
        out = np.zeros((self.dim, self.dim), complex)
        for c, factors in op.to_terms(jordan_wigner_transform=False):
            m = np.eye(self.dim)
            for name, i in factors:
                m = m@self.site(name, i-1)
            out += c*m
        return out

    def rdm(self, rho, keep):
        """The matrix of the sites keep, their modes moved to the left"""
        n = len(self.dims)
        order = list(keep)+[k for k in range(n) if k not in keep]
        idx = np.indices(self.dims).reshape(n, -1)
        odd = [(np.diag(self.loc[k][1])[idx[k]] < 0).astype(int)
               for k in range(n)]
        sg = sum(odd[x]*odd[y] for a, x in enumerate(order)
                 for y in order[a+1:] if x > y)
        sg = (-1.)**(sg+np.zeros(self.dim))
        r = (sg[:, None]*rho*sg[None, :]).reshape(self.dims*2)
        r = r.transpose(order+[n+k for k in order])
        dk = int(np.prod([self.dims[k] for k in keep]))
        r = r.reshape(dk, self.dim//dk, dk, self.dim//dk)
        return np.einsum("aibi->ab", r)


def _entropy(rho):
    p = np.linalg.eigvalsh(rho)
    p = p[p > 1e-14]
    return -np.sum(p*np.log(p))


def _thermal(H, T):
    w, v = np.linalg.eigh(H)
    p = np.exp(-(w-w[0])/T)
    return (v*(p/p.sum()))@v.conj().T


def _chain(kind, backend):
    v = "python" if backend == "ED" else backend
    if kind == "spins":
        c = spinchain.Spin_Chain(["S=1/2", "S=2", "S=1/2", "S=1/2"],
                                 itensor_version=v)
    elif kind == "fermions":
        c = fermionchain.Fermionic_Chain(5, itensor_version=v)
    elif kind == "native":
        c = fermionchain.Spinful_Fermionic_Chain_Native(3, itensor_version=v)
    elif kind == "threespecies":
        c = fermionchain.Spinful_F_Fermionic_Chain(2, itensor_version=v)
    elif kind == "mixed":
        c = mixedchain.Mixed_Spin_Fermion_Chain(["F", "S=1/2", "F"],
                                                itensor_version=v)
    else:
        c = bosonchain.SpinBoson_Chain(["S=1/2", "B", "S=1", "B"], maxnb=3,
                                       itensor_version=v)
    if backend == "ED":
        c.mode = "ED"
    c.maxm, c.nsweeps = 60, 20
    return c


def _hamiltonian(c, seed=1):
    """A random Hermitian H, complex, with first and second neighbors"""
    rng = np.random.RandomState(seed)
    def z():
        return rng.normal()+1j*rng.normal()
    names = []
    for code in c.sites:
        o, _, odd = _local(code)
        names.append(([k for k in o if k in odd],
                      [k for k in o if k not in odd]))
    h, n = 0, len(names)
    for i in range(n):
        for j in range(i+1, min(i+3, n)):
            for p in (0, 1):
                if names[i][p] and names[j][p]:
                    a, b = rng.choice(names[i][p]), rng.choice(names[j][p])
                    h = h+z()*c.get_operator(a, i)*c.get_operator(b, j)
            a, b = names[i][1][-1], names[j][1][0]
            h = h+z()*c.get_operator(a, i)*c.get_operator(b, j)
        for a in names[i][1]:
            h = h+z()*c.get_operator(a, i)
    return h+h.get_dagger()


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("kind", ["spins", "fermions", "native",
                                  "threespecies"])
def test_density_matrix_and_entropy_of_a_block(kind, backend):
    """get_rdm of a list of sites, in any order, of the ground state, of an
    excited state and at T>0, and the entropies of the same blocks"""
    c = _chain(kind, backend)
    d, h = Dense(c), _hamiltonian(c)
    c.set_hamiltonian(h)
    H = d(h)
    w, v = np.linalg.eigh(H)
    assert min(w[1]-w[0], w[2]-w[1]) > 1e-2
    n, T = len(d.dims), 0.8
    g, x = (np.outer(v[:, k], v[:, k].conj()) for k in (0, 1))
    block = [n-1, 0]
    psi = c.get_gs()
    exc = 2.*c.get_excited_states(n=2)[1][1]
    assert c.get_rdm(i=block) == pytest.approx(d.rdm(g, block), abs=1e-5)
    assert c.get_rdm(i=block, wf=exc) == pytest.approx(d.rdm(x, block),
                                                       abs=1e-4)
    assert c.get_rdm(i=1, wf=exc) == pytest.approx(d.rdm(x, [1]), abs=1e-4)
    rT = _thermal(H, T)
    assert c.get_rdm(i=block, T=T) == pytest.approx(d.rdm(rT, block),
                                                    abs=1e-4)
    sb, s1 = _entropy(d.rdm(g, block)), _entropy(d.rdm(g, [1]))
    assert psi.get_site_entropy(1) == pytest.approx(s1, abs=1e-5)
    assert psi.get_pair_entropy(n-1, 0) == pytest.approx(sb, abs=1e-5)
    assert c.get_site_entropy(psi, block) == pytest.approx(sb, abs=1e-5)
    assert c.get_pair_entropy(i=n-1, j=0, T=T) == pytest.approx(
        _entropy(d.rdm(rT, block)), abs=1e-4)
    assert c.get_bond_entropy(i=1, j=2, T=T) == pytest.approx(
        _entropy(d.rdm(rT, [0, 1])), abs=1e-4)
    assert c.get_bond_entropy(i=0, j=1) == pytest.approx(
        _entropy(d.rdm(g, [0])), abs=1e-5)
    if n > 3:
        mi = sb+s1-_entropy(d.rdm(g, block+[1]))
        assert c.get_mutual_information(i=block, j=1) == pytest.approx(
            mi, abs=1e-4)


@pytest.mark.parametrize("backend", BACKENDS)
def test_entropy_of_the_physical_spinon_space_at_finite_temperature(backend):
    """The thermal entropies of Spinon_Chain are those of the spin chain it
    represents, one electron on every site"""
    v = "python" if backend == "ED" else backend
    n, T = 3, 0.7
    c = fermionchain.Spinon_Chain(n, itensor_version=v)
    s = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=v)
    if backend == "ED":
        c.mode = s.mode = "ED"
    def ham(x):
        h = 0.4*x.Sz[0]
        for i in range(n-1):
            h = h+x.SS(i, i+1)+0.3*(x.Sx[i]*x.Sy[i+1]-x.Sy[i]*x.Sx[i+1])
        return h
    c.set_hamiltonian(ham(c))
    s.set_hamiltonian(ham(s))
    d = Dense(s)
    rT = _thermal(d(ham(s)), T)
    # the two modes of a spinon site hold the spin of the site
    assert c.get_pair_entropy(i=0, j=1, T=T) == pytest.approx(
        _entropy(d.rdm(rT, [0])), abs=1e-4)


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("kind", ["native", "threespecies", "mixed",
                                  "spinboson"])
def test_readers_of_a_class_that_has_the_operators(kind, backend):
    """Magnetization, pair amplitudes, densities and the spin correlator at
    T=0 and T>0 against dense traces"""
    c = _chain(kind, backend)
    d, h = Dense(c), _hamiltonian(c, seed=3)
    c.set_hamiltonian(h)
    H = d(h)
    w, v = np.linalg.eigh(H)
    assert w[1]-w[0] > 1e-2
    zero = np.zeros_like(H)
    def dense(ops):
        return [zero if isinstance(o, (int, float)) else d(o) for o in ops]
    S = [dense(x) for x in (c.Sx, c.Sy, c.Sz)]
    n = len(S[0])
    for T, tol in ((0., 1e-5), (0.9, 1e-4)):
        rho = _thermal(H, T) if T else np.outer(v[:, 0], v[:, 0].conj())
        def tr(m):
            return np.trace(rho@m)
        ref = [[tr(S[a][i]).real for a in range(3)] for i in range(n)]
        assert c.get_magnetization(T=T) == pytest.approx(np.array(ref),
                                                         abs=tol)
        ss = sum(tr(S[a][0]@S[a][n-1]) for a in range(3))
        assert c.vev(c.SS(0, n-1), T=T) == pytest.approx(ss, abs=tol)
        if kind == "spinboson":
            N = [zero, d(c.N[1]), zero, d(c.N[3])]
            m = np.array([tr(x).real for x in N])
            assert c.get_density(T=T) == pytest.approx(m, abs=tol)
            assert c.get_density_fluctuation(T=T) == pytest.approx(
                np.array([tr(x@x).real for x in N])-m**2, abs=5*tol)
            continue
        up, dn = dense(c.Cup), dense(c.Cdn)
        assert c.get_onsite_pairing(T=T) == pytest.approx(
            np.array([tr(a@b) for a, b in zip(up, dn)]), abs=tol)
        # modes counted as in get_gr: 2i up and 2i+1 down
        pairs = [(0, 1), (2*n-1, 0)]
        if kind == "threespecies":
            pairs = [(0, 1), (3*n-2, 0)]
        ref = [tr(up[0]@dn[0]), tr(dn[n-1]@up[0])]
        assert c.get_pairing(pairs=pairs, T=T) == pytest.approx(
            np.array(ref), abs=tol)


def test_built_operator_on_an_ed_state():
    """toMPO() on a chain pinned to ED gives an operator that acts on ED
    states, with the fermion signs of the dense matrices"""
    c = _chain("fermions", "ED")
    d, h = Dense(c), _hamiltonian(c)
    c.set_hamiltonian(h)
    psi = c.get_gs()
    w, v = np.linalg.eigh(d(h))
    ops = [c.C[0], c.C[3]+0.5j*c.Cdag[4], c.C[1]*c.N[2]]
    M = np.array([[v[:, 0].conj()@d(a).conj().T@d(b)@v[:, 0] for b in ops]
                  for a in ops])
    mpos = [c.toMPO(o) for o in ops]
    got = [[(a*psi).dot(b*psi) for b in mpos] for a in mpos]
    assert np.array(got) == pytest.approx(M, abs=1e-8)
    A = c.toMPO(c.Cdag[0]*c.C[4]+c.Cdag[4]*c.C[0])
    assert psi.aMb(A, psi) == pytest.approx(
        v[:, 0].conj()@d(c.Cdag[0]*c.C[4]+c.Cdag[4]*c.C[0])@v[:, 0],
        abs=1e-8)


def test_ladder_operators_of_a_spin_chain_on_ed():
    """get_operator("S+",i) and "S-" have an ED matrix, as on DMRG"""
    c = _chain("spins", "ED")
    d = Dense(c)
    h = 0.3*c.Sz[1]+0.2*c.Sx[0]
    for i in range(3):
        a = (0.7+0.4j)*c.get_operator("S+", i)*c.get_operator("S-", i+1)
        h = h+a+a.get_dagger()+0.5*c.Sz[i]*c.Sz[i+1]
    c.set_hamiltonian(h)
    w, v = np.linalg.eigh(d(h))
    assert c.gs_energy() == pytest.approx(w[0], abs=1e-8)
    op = c.get_operator("S+", 1)*c.get_operator("S-", 3)
    assert c.vev(op) == pytest.approx(v[:, 0].conj()@d(op)@v[:, 0], abs=1e-7)


def test_ed_state_of_a_sector_on_the_full_space(tmp_path):
    """The ground state of Nf=2 read on the same chain without a sector, from
    memory and from a file, has the averages it had in its sector; and it is
    refused in the sector Nf=3"""
    c = _chain("fermions", "ED")
    h = 0
    for i in range(4):
        h = h+(1.+0.3j*i)*c.Cdag[i]*c.C[i+1]+0.6*c.N[i]*c.N[i+1]
    h = h+0.5*c.Cdag[0]*c.C[2]
    h = h+h.get_dagger()+0.2*c.N[0]
    c.set_hamiltonian(h)
    c.set_conserved_sector(Nf=2)
    psi = c.get_gs()
    op = c.Cdag[0]*c.C[3]
    ref = [c.vev(op, wf=psi), c.gs_energy()]
    name = c.save_state(psi, str(tmp_path/"psi"))
    c.set_conserved_sector()
    for wf in (psi, c.load_state(name)):
        assert c.vev(op, wf=wf) == pytest.approx(ref[0], abs=1e-10)
        c.set_gs(wf)
        assert c.vev(h) == pytest.approx(ref[1], abs=1e-10)
    c.set_conserved_sector(Nf=3)
    with pytest.raises(ValueError):
        c.vev(op, wf=psi)


@pytest.mark.parametrize("backend", [3, "python"])
def test_mps_of_a_file_as_an_ed_state(backend, tmp_path):
    """An MPS written by DMRG is read by a chain with mode="ED" """
    a, b = _chain("native", backend), _chain("native", "ED")
    a.set_hamiltonian(_hamiltonian(a))
    b.set_hamiltonian(_hamiltonian(b))
    name = a.save_state(a.get_gs(), str(tmp_path/"psi"))
    wf = b.load_state(name)
    assert abs(wf.dot(b.get_gs())) == pytest.approx(1., abs=1e-6)


@pytest.mark.parametrize("backend", BACKENDS)
@pytest.mark.parametrize("kind", ["spins", "native", "spinboson"])
def test_random_product_state(kind, backend):
    """Norm one, no entropy on any site, and no two draws equal"""
    c = _chain(kind, backend)
    c.set_hamiltonian(_hamiltonian(c))
    a, b = random_product_state(c), random_product_state(c)
    assert a.norm() == pytest.approx(1., abs=1e-10)
    assert abs(a.dot(b)) < 1.-1e-6
    for i in range(len(c.sites)):
        assert c.get_site_entropy(a, i) == pytest.approx(0., abs=1e-8)


@pytest.mark.parametrize("backend", BACKENDS)
def test_random_product_state_of_a_sector(backend):
    """Every draw has the charge of the sector, and they are uniform over
    its basis states, so <N_i> averages to the filling"""
    c = _chain("fermions", backend)
    h = sum(c.Cdag[i]*c.C[i+1]+c.Cdag[i+1]*c.C[i] for i in range(4))
    c.set_hamiltonian(h)
    c.set_conserved_sector(Nf=2)
    n = np.array([c.get_density(wf=random_product_state(c))
                  for _ in range(60)])
    assert n.sum(axis=1) == pytest.approx(np.full(60, 2.), abs=1e-10)
    assert abs(n.mean(axis=0)-0.4).max() < 0.35  # five standard deviations


@pytest.mark.parametrize("backend", BACKENDS)
def test_charge_gap_of_bosons_next_to_spins(backend):
    """The energy to add one boson, against the lowest levels of the blocks
    of the dense matrix"""
    c = _chain("spinboson", backend)
    h = (0.4+0.3j)*c.Adag[1]*c.A[3]+0.5*c.Sx[0]*c.N[1]+0.3*c.Sx[0]*c.Sy[2]
    h = h+0.7*c.Sz[2]*c.N[3]+0.4*c.N[1]*c.N[1]+0.4*c.N[3]*c.N[3]
    h = h+h.get_dagger()-0.9*c.N[1]-1.1*c.N[3]
    c.set_hamiltonian(h)
    d = Dense(c)
    H, N = d(h), np.diag(d(c.N[1]+c.N[3])).real.round()
    e = [np.linalg.eigvalsh(H[np.ix_(N == k, N == k)])[0] for k in range(5)]
    n = int(np.argmin(e))
    assert c.get_charge_gap() == pytest.approx(e[n+1]-e[n], abs=1e-7)


def test_mps_of_a_file_in_the_sector_of_an_ed_chain(tmp_path):
    """An MPS of Nf=2 is an ED state of the chain in Nf=2, and is refused by
    the one in Nf=3; a v3 chain of two sites answers by ED and reads it too"""
    def chain(n, v, mode=None):
        c = fermionchain.Fermionic_Chain(n, itensor_version=v)
        c.mode = mode
        h = sum((1.+0.2j*i)*c.Cdag[i]*c.C[i+1] for i in range(n-1))
        c.set_hamiltonian(h+h.get_dagger()+0.3*c.N[0])
        return c
    a, b = chain(4, "python"), chain(4, "python", "ED")
    a.set_conserved_sector(Nf=2)
    name = a.save_state(a.get_gs(), str(tmp_path/"psi"))
    b.set_conserved_sector(Nf=2)
    assert abs(b.load_state(name).dot(b.get_gs())) == pytest.approx(
        1., abs=1e-7)
    b.set_conserved_sector(Nf=3)
    with pytest.raises(ValueError):
        b.load_state(name)
    a, b = chain(2, "python"), chain(2, 3)
    name = a.save_state(a.get_gs(), str(tmp_path/"two"))
    b.set_gs(b.load_state(name))
    assert b.gs_energy() == pytest.approx(a.gs_energy(), abs=1e-8)


@pytest.mark.parametrize("backend", [3, "python"])
def test_thermal_entropy_of_a_long_block_of_free_fermions(backend):
    """The entropy of 9 of the 10 sites in the thermal state, and of 8 that
    are not next to each other, from the occupations n(w) of the levels: the
    state of any set of modes is Gaussian"""
    n, T = 10, 0.6
    c = fermionchain.Fermionic_Chain(n, itensor_version=backend)
    t = np.diag(0.3*np.arange(n)-1.).astype(complex)
    for i in range(n-1):
        t[i, i+1] = 1.+0.1j*i
        t[i+1, i] = 1.-0.1j*i
    c.set_hamiltonian(sum(t[i, j]*c.Cdag[i]*c.C[j] for i in range(n)
                          for j in range(n) if t[i, j] != 0.))
    w, v = np.linalg.eigh(t)
    G = (v/(1.+np.exp(w/T)))@v.conj().T
    def ref(sites):
        p = np.linalg.eigvalsh(G[np.ix_(sites, sites)])
        return -np.sum(p*np.log(p)+(1.-p)*np.log(1.-p))
    assert c.get_bond_entropy(i=8, j=9, T=T) == pytest.approx(
        ref(range(9)), abs=1e-3)
    block = [9, 0, 2, 3, 5, 6, 7, 1]
    assert c.get_site_entropy(b=block, T=T) == pytest.approx(
        ref(block), abs=1e-3)


def test_correlation_matrix_of_an_ed_state_of_a_sector(tmp_path):
    """<Cdag_i C_j> read off an ED state of Nf=2, and the entropy of its
    occupations, against the vector of the dense matrix; and the one-body
    matrix of the state, from a file too, and of an excited state"""
    c = _chain("fermions", "ED")
    h = 0.2*c.N[0]
    for i in range(4):
        a = (1.+0.3j*i)*c.Cdag[i]*c.C[i+1]+0.3*c.N[i]*c.N[i+1]
        h = h+a+a.get_dagger()
    c.set_hamiltonian(h)
    d = Dense(c)
    C = [d(x) for x in c.C]
    N = np.diag(sum(x.conj().T@x for x in C)).real.round()
    keep = np.flatnonzero(N == 2)
    v = np.zeros(d.dim, complex)
    vs = np.linalg.eigh(d(h)[np.ix_(keep, keep)])[1]
    v[keep] = vs[:, 0]
    cm = np.array([[(x@v).conj()@(y@v) for y in C] for x in C])
    p = np.linalg.eigvalsh(cm)
    p = np.clip(p, 1e-15, 1.-1e-15)
    s = -np.sum(p*np.log(p)+(1.-p)*np.log(1.-p))
    c.set_conserved_sector(Nf=2)
    psi = c.get_gs()
    assert psi.get_correlation_matrix() == pytest.approx(cm, abs=1e-7)
    assert psi.get_correlation_entropy() == pytest.approx(s, abs=1e-7)
    assert sum(psi.get_correlation_entropy_density()) == pytest.approx(
        s, abs=1e-7)
    name = c.save_state(psi, str(tmp_path/"psi"))
    exc = c.get_excited_states(n=2)[1][1]
    v[keep] = vs[:, 1]
    ce = np.array([[(x@v).conj()@(y@v) for y in C] for x in C])
    assert exc.get_dm(inds=range(5)) == pytest.approx(ce.T, abs=1e-7)
    c.set_conserved_sector()
    for wf in (psi, c.load_state(name)):
        assert wf.get_dm(inds=range(5)) == pytest.approx(cm.T, abs=1e-7)


@pytest.mark.parametrize("backend", BACKENDS)
def test_random_product_state_has_one_spinon_per_site(backend):
    """A random product state of Spinon_Chain is in the space of the chain,
    and has the Sz of a sector"""
    c = fermionchain.Spinon_Chain(3, itensor_version="python" if
                                  backend == "ED" else backend)
    if backend == "ED":
        c.mode = "ED"
    c.set_hamiltonian(c.SS(0, 1)+c.SS(1, 2))
    for sector in ({}, dict(Sz=1)):
        c.set_conserved_sector(**sector)
        for _ in range(4):
            wf = random_product_state(c)
            one = [c.vev(c.Nup[i]+c.Ndn[i]-2.*c.Nup[i]*c.Ndn[i], wf=wf)
                   for i in range(3)]
            assert np.real(one) == pytest.approx(np.ones(3), abs=1e-10)
            if sector:
                sz = sum(c.vev(o, wf=wf).real for o in c.Sz)
                assert sz == pytest.approx(0.5, abs=1e-10)
