"""Operators of a chain against dense matrices: a Hamiltonian given as an MPO
on ED, the charge of terms with many Sx and Sy, the sectors of a chain of
spins and bosons, and the fermions of a Majorana chain."""
from functools import reduce

import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, fermionchain, spinchain
from dmrgpy.multioperatortk import charge


needs_v3 = pytest.mark.skipif(not cppext.available(3),
                              reason="needs the compiled v3 extension")


def spin(d):
    """{name: matrix} of a spin (d-1)/2, from m = S down to -S"""
    S = (d-1)/2
    m = S - np.arange(d)
    sp = np.diag(np.sqrt(S*(S+1) - m[1:]*(m[1:]+1)), 1).astype(complex)
    return {"Sx": (sp+sp.T)/2, "Sy": (sp-sp.T)/2j, "Sz": np.diag(m)+0j}


def boson(d):
    a = np.diag(np.sqrt(np.arange(1., d)), 1).astype(complex)
    return {"A": a, "Adag": a.T, "N": a.T @ a, "X": a + a.T}


def matrix(op, sites):
    """The dense matrix of a MultiOperator, from its term list, on the sites
    of the tables {name: matrix}"""
    dims = [len(next(iter(t.values()))) for t in sites]
    out = np.zeros((np.prod(dims),)*2, dtype=complex)
    for term in op.op:
        ms = [np.eye(d, dtype=complex) for d in dims]
        for name, i in term[1:]:
            if name != "Id":
                ms[i] = ms[i] @ sites[i][name]
        out += term[0]*reduce(np.kron, ms)
    return out


def total(sites, name):
    out = 0
    dims = [len(next(iter(t.values()))) for t in sites]
    for i, t in enumerate(sites):
        if name in t:
            ms = [np.eye(d) for d in dims]
            ms[i] = t[name]
            out = out + reduce(np.kron, ms)
    return np.real(np.diag(out))


# ------------------------------------------ an MPO as the Hamiltonian of ED

@pytest.mark.parametrize("version", [pytest.param(3, marks=needs_v3),
                                     "python"])
def test_ed_of_a_hamiltonian_given_as_an_mpo(version):
    """H + g S^2 with S^2 made of products of MPOs. In the sector Sz = 0 its
    factors Sx and Sy leave the sector and S^2 does not."""
    if version == "python":
        # only v3 solves an MPO, and the ED object needs no solve
        def ed_levels(sc, H):
            sc.hamiltonian = H
            sc.has_ED_obj = False
            return sc.get_ED_obj().get_excited(n=4)
    else:
        def ed_levels(sc, H):
            sc.set_hamiltonian(H)
            return sc.get_excited(n=4, mode="ED")
    sites = [spin(2)]*4
    sc = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=version)
    h = sum((1+0.2*i)*sc.SS(i, i+1) for i in range(3)) + 0.3*sc.Sz[1]
    S = [sc.toMPO(sum(x)) for x in (sc.Sx, sc.Sy, sc.Sz)]
    H = sc.toMPO(h) + 0.7*(S[0]*S[0] + S[1]*S[1] + S[2]*S[2])
    M = matrix(h, sites)
    for x in (sc.Sx, sc.Sy, sc.Sz):
        T = matrix(sum(x), sites)
        M = M + 0.7*T @ T
    np.testing.assert_allclose(np.sort(np.real(ed_levels(sc, H))),
                               np.linalg.eigvalsh(M)[:4], atol=1e-9)
    ed = sc.get_ED_obj()
    keep = np.abs(total(sites, "Sz")) < 1e-9
    ed.set_conserved_sector({"Sz": 0}, sc.get_sector_charge_operators())
    np.testing.assert_allclose(np.sort(np.real(ed.get_excited(n=4))),
                               np.linalg.eigvalsh(M[keep][:, keep])[:4],
                               atol=1e-9)


@needs_v3
def test_ed_of_fermions_with_a_hamiltonian_given_as_an_mpo():
    fc = fermionchain.Fermionic_Chain(4, itensor_version=3)
    h = sum(fc.Cdag[i]*fc.C[i+1] for i in range(3))
    h = h + h.get_dagger() + 0.4*fc.N[0] - 0.3*fc.N[2]
    T = np.diag([0.4, 0., -0.3, 0.]) + np.eye(4, k=1) + np.eye(4, k=-1)
    fc.set_hamiltonian(fc.toMPO(h))
    e = np.linalg.eigvalsh(T)
    assert fc.gs_energy(mode="ED") == pytest.approx(e[e < 0].sum(), abs=1e-9)


# --------------------------------------------- terms with many Sx and Sy

LONG = [
    (2, [("Sx", 1), ("Sx", 1), ("Sy", 1), ("Sz", 1), ("Sy", 1), ("Sy", 1),
         ("Sx", 1), ("Sy", 2), ("Sx", 1), ("Sx", 1)]),
    (3, [("Sy", 0), ("Sx", 1), ("Sy", 1), ("Sz", 1), ("Sx", 0), ("Sx", 1),
         ("Sy", 2)]),
    (4, [("Sx", 0), ("Sx", 0), ("Sy", 1), ("Sz", 0), ("Sx", 0), ("Sy", 1),
         ("Sz", 1)]),
]


def product(sc, factors):
    return reduce(lambda a, b: a*b, [getattr(sc, n)[i] for n, i in factors])


@pytest.mark.parametrize("d,factors", LONG)
def test_charge_components_of_a_long_product(d, factors):
    """The parts sum to the operator and each one changes 2 Sz by its label"""
    sites = [spin(d)]*3
    sc = spinchain.Spin_Chain([d]*3, itensor_version="python")
    op = (0.3-0.8j)*product(sc, factors) + 0.2*sc.Sx[0]
    M = matrix(op, sites)
    q = np.rint(2*total(sites, "Sz")).astype(int)
    parts = charge.charge_components(sc, op, ("Sz",))
    size = np.max(np.abs(M))
    tot = np.zeros_like(M)
    for (dq,), part in parts.items():
        P = matrix(part, sites)
        ref = np.where(q[:, None]-q[None, :] == dq, M, 0)
        np.testing.assert_allclose(P, ref, atol=1e-11*size)
        tot += P
    np.testing.assert_allclose(tot, M, atol=1e-11*size)


@pytest.mark.parametrize("d", [2, 3, 6])
def test_charge_of_a_sum_whose_long_terms_do_not_conserve(d):
    """(S0.S1)^3 conserves Sz only as a sum of terms with up to six Sx and
    Sy, S0+ (S0.S1)^3 raises 2 Sz by two, and Sx0 (S0.S1)^3 has no charge"""
    sc = spinchain.Spin_Chain([d]*2, itensor_version="python")
    ss = sc.SS(0, 1)
    cube = ss*ss*ss
    up = sc.Sx[0] + 1j*sc.Sy[0]
    assert charge.multioperator_charge(sc, cube, ("Sz",)) == (0,)
    assert charge.conserved_qn_names(sc, cube) == ("Sz",)
    assert charge.multioperator_charge(sc, up*cube, ("Sz",)) == (2,)
    assert charge.multioperator_charge(sc, sc.Sx[0]*cube, ("Sz",)) is None
    # the strings of definite charge are the operator itself
    sites = [spin(d)]*2
    for t in sites:
        t["S+"], t["S-"] = t["Sx"]+1j*t["Sy"], t["Sx"]-1j*t["Sy"]
    terms = charge.charged_terms(charge.chain_sites(sc), ("Sz",),
                                 (up*cube).to_terms(), (2,))
    out = up.copy()
    out.op = [[c]+[(n, s-1) for n, s in fs] for c, fs in terms]
    ref = matrix(up*cube, sites)
    np.testing.assert_allclose(matrix(out, sites), ref,
                               atol=1e-11*np.max(np.abs(ref)))


# ----------------------------------------------------- spins and bosons

def test_sectors_of_spins_and_bosons_on_ed():
    """Nb and Sz together or one alone, against the block of the dense H,
    and DMRG in the sector of both"""
    sites = [boson(3), boson(4), spin(2), spin(3)]
    def chain(**kw):
        c = bosonchain.SpinBoson_Chain(["B3", "B4", "S=1/2", "S=1"],
                                       itensor_version="python", **kw)
        h = c.Adag[0]*c.A[1] + c.A[0]*c.Adag[1] + 0.6*c.N[1]*c.N[1] \
            + c.Sx[2]*c.Sx[3] + c.Sy[2]*c.Sy[3] + 0.7*c.N[1]*c.Sz[2] \
            + 0.2*c.Sz[3] - 0.5*c.N[0]
        c.set_hamiltonian(h)
        return c, h
    M = matrix(chain()[1], sites)
    q = {"Nb": total(sites, "N"), "Sz": 2*total(sites, "Sz")}
    for sector in ({"Nb": 2, "Sz": 1}, {"Nb": 3}, {"Sz": -1}):
        keep = np.all([np.abs(q[k]-v) < 1e-9 for k, v in sector.items()],
                      axis=0)
        ref = np.linalg.eigvalsh(M[keep][:, keep])
        c, _ = chain(mode="ED")
        c.set_conserved_sector(**sector)
        np.testing.assert_allclose(np.sort(np.real(c.get_excited(n=3))),
                                   ref[:3], atol=1e-9)
        if len(sector) == 2:
            c, _ = chain(maxm=40, nsweeps=12)
            c.set_conserved_sector(**sector)
            assert c.gs_energy(mode="DMRG") == pytest.approx(ref[0], abs=1e-6)


def test_a_constant_on_one_boson_site():
    bc = bosonchain.Bosonic_Chain(1, maxnb=[5])
    h = 0.4*bc.N[0]*bc.N[0] - 0.9*bc.N[0] + 0.3*bc.X[0]
    ref = np.linalg.eigvalsh(matrix(h, [boson(5)]))[0]
    bc.set_hamiltonian(h + 0.5)
    assert bc.gs_energy(mode="ED") == pytest.approx(ref + 0.5, abs=1e-10)


# ----------------------------------------------------------- fermions

def test_the_fermions_of_a_majorana_chain():
    """H = 1/2 sum_ab h_ab G_a G_b with h Hermitian and imaginary and
    {G_a, G_b} = delta_ab, so <G_a G_b> is the projector on the positive
    energies of h, and C_j = (G_2j - i G_2j+1)/sqrt(2) has the occupation
    1/2 - i <G_2j G_2j+1>"""
    e = np.array([0.9, 0.35, -0.7, 0.5, 1.1])
    mc = fermionchain.Majorana_Chain(6, itensor_version="python")
    mc.set_hamiltonian(sum(1j*e[i]*mc.G[i]*mc.G[i+1] for i in range(5)))
    w, u = np.linalg.eigh(1j*(np.diag(e, 1) - np.diag(e, -1)))
    P = u[:, w > 0] @ u[:, w > 0].conj().T
    ref = [np.real(0.5 - 1j*P[2*j, 2*j+1]) for j in range(3)]
    np.testing.assert_allclose(mc.get_density(mode="ED"), ref, atol=1e-9)
    np.testing.assert_allclose(mc.get_density(), ref, atol=1e-6)


@pytest.mark.parametrize("build", [
    lambda: fermionchain.Fermionic_Chain(4, itensor_version="python"),
    lambda: fermionchain.Spinful_Fermionic_Chain_Native(
        2, itensor_version="python")], ids=["spinless", "native"])
def test_full_correlation_matrix_on_ed(build):
    """The projector on the filled orbitals of a hopping matrix"""
    fc = build()
    T = np.diag([0.3, -0.2, 0.1, -0.45]).astype(complex)
    T += np.eye(4, k=1)*(0.8+0.3j) + np.eye(4, k=-1)*(0.8-0.3j)
    fc.set_hamiltonian(sum(complex(T[i, j])*fc.Cdag[i]*fc.C[j]
                           for i in range(4) for j in range(4)))
    e, u = np.linalg.eigh(T)
    ref = (u[:, e < 0].conj() @ u[:, e < 0].T)  # <Cdag_i C_j>
    got = fc.get_correlation_matrix(mode="ED", dmmode="full")
    np.testing.assert_allclose(got, ref, atol=1e-9)
