"""The operators of the model classes: the fermionic parity of every
fermionic chain, S^2 of a spin 2, the correlator name "+-" where an orbital
holds two sites, constants and Fermi strings on ED, the boson quadratures of
a Lindbladian, a conserving Hamiltonian written in any factor order, and
the exact sweep of the MPO build."""
import numpy as np
import pytest

from dmrgpy import (bosonchain, cppext, fermionchain, lindblad, mixedchain,
                    parafermionchain, spinchain)
from dmrgpy.multioperatortk import charge

VERSIONS = ["python", 3]


def _needs(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the compiled itensor_version=3 extension")


def _one_body(nm, k, seed=3):
    """A real symmetric matrix with exactly k negative levels, the chemical
    potential in the middle of the gap, and the sum of those levels"""
    a = np.random.default_rng(seed).normal(size=(nm, nm))
    a = a + a.T
    e = np.linalg.eigvalsh(a)
    a = a - 0.5*(e[k-1] + e[k])*np.eye(nm)
    e = np.linalg.eigvalsh(a)
    return a, np.sum(e[e < 0])


def _quadratic(a, Cdag, C):
    n = len(a)
    return sum(complex(a[i, j])*Cdag[i]*C[j] for i in range(n)
               for j in range(n))


# ------------------------------------------------------- fermionic parity

def _parity_chain(label, version):
    """(chain, C, Cdag, extra term, its energy)"""
    if label == "f":
        c = fermionchain.Spinful_F_Fermionic_Chain(2, itensor_version=version)
        return c, c.C, c.Cdag, 0, 0.
    if label == "native":
        c = fermionchain.Spinful_Fermionic_Chain_Native(
            3, itensor_version=version)
        return c, c.C, c.Cdag, 0, 0.
    c = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F"],
                                            itensor_version=version)
    C = [c.Cup[0], c.Cdn[0], c.Cup[2], c.Cdn[2]]
    Cdag = [c.Cdagup[0], c.Cdagdn[0], c.Cdagup[2], c.Cdagdn[2]]
    return c, C, Cdag, 1.0*c.Sz[1], -0.5


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("label", ["f", "native", "mixed"])
def test_parity_is_minus_one_to_the_number(label, version):
    """Free fermions with k filled levels have parity (-1)^k"""
    _needs(version)
    for k in (2, 3):
        c, C, Cdag, extra, e_extra = _parity_chain(label, version)
        a, e0 = _one_body(len(C), k)
        c.set_hamiltonian(_quadratic(a, Cdag, C) + extra)
        c.maxm, c.nsweeps = 40, 20
        wf = c.get_gs(mode="DMRG")
        assert c.gs_energy(mode="DMRG") == pytest.approx(e0 + e_extra,
                                                         abs=1e-6)
        for s in (wf, c.get_gs(mode="ED")):
            for fpmode in ("full", "iterative"):
                p = s.get_fermionic_parity(fpmode=fpmode)
                assert abs(p - (-1.)**k) < 1e-5, (k, fpmode)


def test_parity_in_a_conserved_sector_on_ed():
    fc = fermionchain.Fermionic_Chain(4, itensor_version="python")
    a, _ = _one_body(4, 2)
    fc.set_hamiltonian(_quadratic(a, fc.Cdag, fc.C))
    for nf in (1, 2):
        fc.set_conserved_sector(Nf=nf)
        p = fc.get_gs(mode="ED").get_fermionic_parity()
        assert abs(p - (-1.)**nf) < 1e-10


# ---------------------------------------------------------- S^2 of a spin 2

@pytest.mark.parametrize("version", VERSIONS)
def test_total_spin_of_a_spin_two(version):
    """S^2 = 6 on the state m=-2 and in the Heisenberg ground state"""
    _needs(version)
    for heisenberg in (False, True):
        sc = spinchain.Spin_Chain(["S=2"]*3, itensor_version=version)
        h = sum(5.0*sc.Sz[i] for i in range(3))
        if heisenberg: h = sum(sc.SS(i, i+1) for i in range(2)) + 0.1*sc.Sz[0]
        sc.set_hamiltonian(h)
        sc.maxm, sc.nsweeps = 30, 8
        sc.get_gs()
        for i in range(3):
            assert sc.vev(sc.get_operator("S2", i)) == pytest.approx(6.,
                                                                     abs=1e-6)


def test_s2_of_the_python_spin_sites():
    """The table entry S2 is Sx^2 + Sy^2 + Sz^2, entry by entry"""
    from dmrgpy.pyitensor.sites import SiteX
    for code in (2, 3, 5): # S = 1/2, 1, 2
        site = SiteX([code]).site_type(1)
        ref = sum(np.asarray(site.matrix(a))@np.asarray(site.matrix(a))
                  for a in ("Sx", "Sy", "Sz"))
        assert np.max(np.abs(np.asarray(site.matrix("S2")) - ref)) < 1e-12


# ------------------------------------------- the pair S+ S- named by "+-"

@pytest.mark.parametrize("label", ["interleaved", "mixed"])
def test_ladder_names_where_an_orbital_holds_two_sites(label):
    if label == "interleaved":
        c = fermionchain.Spinful_Fermionic_Chain(3, itensor_version="python")
        orbitals, spins = [0, 1, 2], []
    else:
        c = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F"],
                                                itensor_version="python")
        orbitals, spins = [0, 2], [1]
    h = 0.1*sum(c.Sz[i] for i in range(3))
    for a, b in zip(orbitals[:-1], orbitals[1:]):
        for cd, cc in ((c.Cdagup, c.Cup), (c.Cdagdn, c.Cdn)):
            h = h + cd[a]*cc[b] + cd[b]*cc[a]
    for a in orbitals:
        h = h + 4.0*c.Nup[a]*c.Ndn[a] - 2.0*(c.Nup[a] + c.Ndn[a])
        for s in spins: h = h + 0.5*c.SS(a, s)
    c.set_hamiltonian(h)
    kw = dict(es=np.linspace(-1., 6., 40), delta=0.3, submode="ED", mode="ED")
    weight = 0.
    for i, j in ((1, 1), (2, 2), (0, 2)):
        for name, s in (("+-", 1), ("-+", -1)):
            pair = (c.Sx[i] + s*1j*c.Sy[i], c.Sx[j] - s*1j*c.Sy[j])
            ref = c.get_dynamical_correlator(name=pair, **kw)[1]
            y = c.get_dynamical_correlator(name=name, i=i, j=j, **kw)[1]
            assert np.max(np.abs(y - ref)) < 1e-10
            weight = max(weight, np.max(np.abs(ref)))
    assert weight > 1e-2


# ------------------------------------------ constants and strings on ED

@pytest.mark.parametrize("Z", [3, 4])
def test_constant_in_a_parafermion_operator(Z):
    """H + c shifts the energy, and N - c acts on a state as N minus c"""
    def chain(const):
        pc = parafermionchain.Parafermionic_Chain(3, Z=Z,
                                                  itensor_version="python")
        h = 0.3*pc.N[0]
        for i in range(2):
            b = pc.Sigd[i]*pc.Sig[i+1]
            h = h - (b + b.get_dagger())
        for i in range(3): h = h - 1.5*(pc.Tau[i] + pc.Taud[i])
        pc.set_hamiltonian(h + const)
        return pc
    p = chain(0.)
    e0, n0 = p.gs_energy(mode="ED"), p.vev(p.N[0], mode="ED")
    assert chain(2.5).gs_energy(mode="ED") == pytest.approx(e0 + 2.5,
                                                            abs=1e-9)
    assert p.vev(p.Id, mode="ED") == pytest.approx(1., abs=1e-10)
    assert p.vev(p.N[0] - 0.5, mode="ED") == pytest.approx(n0 - 0.5,
                                                           abs=1e-10)
    wf = p.get_gs(mode="ED")
    assert wf.dot((p.N[0] - 0.5)*wf) == pytest.approx(n0 - 0.5, abs=1e-10)


def test_fermi_string_on_ed():
    """<F_i> = <(-1)^(n_i)>: 1-2<n_i> on a spinless site, and by Wick on a
    native spinful one"""
    a, _ = _one_body(4, 2)
    e, u = np.linalg.eigh(a)
    cm = (u[:, e < 0]@u[:, e < 0].T) # <c^dag_i c_j>, real
    n = np.diag(cm)
    fc = fermionchain.Fermionic_Chain(4, itensor_version="python")
    fc.set_hamiltonian(_quadratic(a, fc.Cdag, fc.C))
    for i in range(4):
        assert abs(fc.vev(fc.F[i], mode="ED") - (1-2*n[i])) < 1e-9
    fc = fermionchain.Spinful_Fermionic_Chain(2, itensor_version="python")
    fc.set_hamiltonian(_quadratic(a, fc.Cdag, fc.C))
    for i in range(4):
        assert abs(fc.vev(fc.F[i], mode="ED") - (1-2*n[i])) < 1e-9
    fc = fermionchain.Spinful_Fermionic_Chain_Native(2,
                                                     itensor_version="python")
    fc.set_hamiltonian(_quadratic(a, fc.Cdag, fc.C))
    for i in range(2):
        u_, d_ = 2*i, 2*i+1
        nn = n[u_]*n[d_] - cm[u_, d_]*cm[d_, u_]
        ref = 1 - 2*n[u_] - 2*n[d_] + 4*nn
        assert abs(fc.vev(fc.get_operator("F", i), mode="ED") - ref) < 1e-9


def test_magnetization_of_a_thermal_and_of_an_excited_state_on_ed():
    """Free fermions: <c^dag_i c_j> = f(h)_ji"""
    rng = np.random.default_rng(5)
    a = rng.normal(size=(6, 6)) + 1j*rng.normal(size=(6, 6))
    a = a + a.conj().T
    fc = fermionchain.Spinful_Fermionic_Chain(3, itensor_version="python")
    fc.set_hamiltonian(_quadratic(a, fc.Cdag, fc.C))
    e, u = np.linalg.eigh(a)
    T = 0.8
    cm = ((u/(np.exp(e/T) + 1))@u.conj().T).T
    up, dn = np.arange(0, 6, 2), np.arange(1, 6, 2)
    ref = np.array([cm[up, dn].real, cm[up, dn].imag,
                    (cm[up, up] - cm[dn, dn]).real/2]).T
    m = fc.get_magnetization(mode="ED", T=T)
    assert np.max(np.abs(m - ref)) < 1e-9
    assert np.max(np.abs(ref)) > 1e-2
    w = fc.get_excited_states(n=2, mode="ED")[1][1]
    m = fc.get_magnetization(mode="ED", wf=w)
    ref = np.array([[fc.vev(S[i], mode="ED", wf=w).real
                     for S in (fc.Sx, fc.Sy, fc.Sz)] for i in range(3)])
    assert np.max(np.abs(m - ref)) < 1e-9


# ------------------------------------------------ quadratures of a boson

def test_lindbladian_of_the_quadratures():
    """X = A + Adag and P = i(Adag - A) give one generator, by either name"""
    def generator(names):
        bc = bosonchain.Bosonic_Chain(2, maxnb=[3, 3],
                                      itensor_version="python")
        X, P = bc.X, bc.P
        if not names:
            X = [bc.A[i] + bc.Adag[i] for i in range(2)]
            P = [1j*(bc.Adag[i] - bc.A[i]) for i in range(2)]
        H = 0.3*X[0] + 0.1*P[0] + 0.2*X[0]*P[1] + 0.4*bc.N[0]*bc.N[1]
        jumps = [bc.A[0], 0.3*P[0], (0.2+0.1j)*X[1]*bc.A[0], P[1]*X[1]]
        lc = lindblad.Lindblad_Chain(bc, jumps, H=H)
        m = lc.doubled.get_ED_obj().get_operator(lc.L)
        return np.asarray(m.todense())
    L, ref = generator(True), generator(False)
    assert np.max(np.abs(ref)) > 0.1
    assert np.max(np.abs(L - ref)) < 1e-12


# ------------------------------- a conserving H in any order of its factors

def _dense_dm_energy(n, D):
    """Lowest energy at Sz=0 of the Heisenberg chain with D z.(S_i x S_i+1)"""
    sp = np.array([[0, 1], [0, 0]], dtype=complex)
    loc = {"x": (sp + sp.T)/2, "y": (sp - sp.T)/2j, "z": np.diag([.5, -.5])}
    def at(a, i):
        out = np.eye(1)
        for k in range(n): out = np.kron(out, loc[a] if k == i else np.eye(2))
        return out
    S = {(a, i): at(a, i) for a in "xyz" for i in range(n)}
    H = sum(S[a, i]@S[a, i+1] for a in "xyz" for i in range(n-1))
    H = H + D*sum(S["x", i]@S["y", i+1] - S["y", i]@S["x", i+1]
                  for i in range(n-1))
    sel = np.abs(np.diag(sum(S["z", i] for i in range(n))).real) < 1e-9
    return np.linalg.eigvalsh(H[np.ix_(sel, sel)])[0]


@pytest.mark.parametrize("version", VERSIONS)
def test_dzyaloshinskii_moriya_term_in_a_sector(version):
    """Sx_i Sy_j - Sx_j Sy_i conserves Sz, whatever the order it is written"""
    _needs(version)
    n, D = 6, 0.7
    ref = _dense_dm_energy(n, D)
    for swapped in (False, True):
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
        h = 0
        for i in range(n-1):
            second = sc.Sx[i+1]*sc.Sy[i] if swapped else sc.Sy[i]*sc.Sx[i+1]
            h = h + sc.SS(i, i+1) + D*(sc.Sx[i]*sc.Sy[i+1] - second)
        assert charge.conserved_qn_names(sc, h) == ("Sz",)
        sc.maxm, sc.nsweeps = 30, 12
        sc.set_hamiltonian(h)
        sc.set_conserved_sector(Sz=0)
        assert sc.gs_energy() == pytest.approx(ref, abs=1e-6)


@pytest.mark.parametrize("version", VERSIONS)
def test_hopping_written_in_both_orders_in_a_sector(version, monkeypatch):
    """c^dag_i c_j = -c_j c^dag_i: the sorted factors carry the sign. On v3
    the names C and Cdag are sent as they are, as for a long-range H; with
    the string written out the hoppings arrive already sorted"""
    from dmrgpy import groundstate
    _needs(version)
    monkeypatch.setattr(groundstate, "NATIVE_STRING_FACTORS", 0)
    a, _ = _one_body(6, 3)
    fc = fermionchain.Fermionic_Chain(6, itensor_version=version)
    h = 0
    for i in range(6):
        h = h + a[i, i]*fc.N[i]
        for j in range(6):
            if i != j:
                h = h + 0.7*a[i, j]*fc.Cdag[i]*fc.C[j] \
                      - 0.3*a[i, j]*fc.C[j]*fc.Cdag[i]
    fc.maxm, fc.nsweeps = 30, 14
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=2)
    ref = np.sum(np.sort(np.linalg.eigvalsh(a))[:2])
    assert fc.gs_energy() == pytest.approx(ref, abs=1e-6)


def test_reordered_fermion_terms_cancel():
    """The anticommutators of two sites vanish term by term"""
    from dmrgpy.pyitensor.sector import combine_terms
    for x, y in (("Cdag", "C"), ("C", "C"), ("Cdagup", "Cdn")):
        assert combine_terms([(1., [(x, 1), (y, 3)]),
                              (1., [(y, 3), (x, 1)])]) == []
        assert combine_terms([(1., [(x, 1), (y, 3), ("N", 2)]),
                              (1., [("N", 2), (y, 3), (x, 1)])]) == []


def test_mpo_build_with_the_qr_sweep():
    """A long-range operator: the MPO is the dense sum of its terms, and has
    the bond dimensions of the build whose exact sweep is an SVD"""
    from dmrgpy.pyitensor import mpobuilder as mb
    from dmrgpy.pyitensor.autompo import AutoMPO
    from dmrgpy.pyitensor.mpscontainer import _link_at
    from dmrgpy.pyitensor.sites import SiteX
    from dmrgpy.pyitensor.tensor import contract_many
    n = 7
    rng = np.random.default_rng(2)
    terms = []
    for i in range(1, n+1):
        terms.append((rng.normal()*1e-3, [("N", i)]))
        for j in range(i+1, n+1):
            c = (rng.normal() + 1j*rng.normal())/(j-i)**2
            terms.append((c, [("Cdag", i), ("C", j)]))
            terms.append((np.conj(c), [("Cdag", j), ("C", i)]))
            terms.append((rng.normal(), [("N", i), ("N", j)]))
    sites = SiteX([0]*n)
    ampo = AutoMPO.from_terms(sites, terms)
    ref = ampo.dense_matrix()
    svd = mb._automaton_mpo(ampo)
    svd.position(n, cutoff=0.0)
    # the cutoff to_mpo gives its return sweep
    svd.position(1, cutoff=1e-14*min(1., mb._bond_cutoff_factor(ampo)))
    W = mb.to_mpo(ampo, cutoff=1e-14)
    si = [sites.si(i) for i in range(1, n+1)]
    T = contract_many([W.A(i) for i in range(1, n+1)])
    M = np.asarray(T.transpose_to([s.prime(1) for s in si] + si))
    assert np.max(np.abs(M.reshape(2**n, 2**n) - ref)) \
        < 1e-6*np.max(np.abs(ref))
    assert [_link_at(W, i, i+1).dim for i in range(1, n)] \
        == [_link_at(svd, i, i+1).dim for i in range(1, n)]
