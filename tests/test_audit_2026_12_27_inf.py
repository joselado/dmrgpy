"""Infinite chains in a state whose period is longer than the cell, and the
correlation length and the operators of the 2026-12-27 hunt (findings 4, 5, 6
and 9), against exact diagonalization of a ring, free fermions and exactly
solvable points."""
import warnings
from functools import reduce

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from dmrgpy import infinitechain
from dmrgpy.pyitensor import itebd, vumps
from test_holes_2026_12_25_infnh import VERSIONS, _cell, _chain, _tfim
from test_holes_2026_12_27_infinite import METHODS, _ising

pytestmark = pytest.mark.filterwarnings("ignore::RuntimeWarning")
version_and_method = [pytest.mark.parametrize("version", VERSIONS),
                      pytest.mark.parametrize("method", METHODS)]


def _both(f):
    return reduce(lambda g, mark: mark(g), version_and_method, f)


# -- the reference: the ordered states of a ring ---------------------------

SPIN_HALF = {"Sz": np.diag([0.5, -0.5]), "S+": np.array([[0, 1.], [0, 0]]),
             "Id": np.eye(2)}
SPIN_ONE = {"Sz": np.diag([1., 0., -1.]), "Id": np.eye(3),
            "S+": np.sqrt(2) * np.diag([1., 1.], 1)}
FERMION = {"C": np.array([[0, 1.], [0, 0]]), "F": np.diag([1., -1.]),
           "Id": np.eye(2)}
for _m in (SPIN_HALF, SPIN_ONE):
    _m["S-"] = _m["S+"].T
    _m["Sx"] = (_m["S+"] + _m["S-"]) / 2
FERMION["Cdag"] = FERMION["C"].T
FERMION["N"] = FERMION["Cdag"] @ FERMION["C"]


class _Ring:
    """The `p` ordered states of a ring of L sites, the lowest eigenvectors
    turned to the ones where the order parameter sum_i cos(2 pi i/p + shift)
    order_i has a value. The model is that of `_chain`."""

    def __init__(self, local, terms, L, p, order, shift=0.4, number=None):
        self.local, self.L, self.made = local, L, {}
        H = 0
        for c, factors in terms:
            for i in range(L):
                H = H + c * reduce(lambda a, b: a @ b, [
                    self.op(name, (s + i) % L) for name, s in factors])
        H = sp.csr_matrix(H)
        self.keep = slice(None)
        if number is not None:            # one sector of the number
            n = sum(self.op("N", i) for i in range(L)).diagonal()
            self.keep = np.flatnonzero(np.abs(n - number) < 1e-9)
            H = H[self.keep][:, self.keep]
        v0 = np.random.default_rng(0).normal(size=H.shape[0])
        e, V = spla.eigsh(H, k=p, which="SA", v0=v0)
        O = sum(np.cos(2 * np.pi * i / p + shift) * self.op(order, i)
                for i in range(L)).tocsr()[self.keep][:, self.keep]
        self.states = V @ np.linalg.eigh(V.conj().T @ (O @ V))[1]

    def op(self, name, i):
        if (name, i) not in self.made:
            string = "F" if name in ("C", "Cdag") else "Id"
            mats = ([self.local[string]] * i + [self.local[name]]
                    + [self.local["Id"]] * (self.L - i - 1))
            self.made[name, i] = reduce(
                lambda a, b: sp.kron(a, b, format="csr"), mats)
        return self.made[name, i]

    def structure_factor(self, name, qs):
        """The mean over the ordered states"""
        out = np.zeros(len(qs))
        for v in self.states.T:
            full = np.zeros(self.op("Id", 0).shape[0], dtype=complex)
            full[self.keep] = v
            Av = [self.op(name, i) @ full for i in range(self.L)]
            means = np.array([np.vdot(full, x) for x in Av])
            x = np.exp(1j * np.outer(qs, np.arange(self.L)))
            total = x @ np.array(Av)
            out += (np.linalg.norm(total, axis=1)**2
                    - np.abs(x @ means)**2) / self.L
        return out / self.states.shape[1]


def _on_a_shorter_cell(long, short):
    """The state of the solved chain `long` on the chain `short` of the same
    model, whose cell of n sites is m times shorter: the superposition of its
    m translates, with a bond space that is a cycle of m blocks. It is what
    VUMPS converges to there, where it converges."""
    n = short.n_uc
    raw = (long._v3_tensors() if long.itensor_version == 3
           else long._vumps_result)
    if isinstance(raw.AL, (list, tuple)):
        sites, C = [np.asarray(A) for A in raw.AL], np.asarray(raw.C[-1])
    else:
        g = vumps.resolved_state(raw)
        sites = itebd.split_cell(np.asarray(g.AL), [
            g.sites_uc.dim(p + 1) for p in range(long.n_uc)])
        C = np.asarray(g.C)
    cells = [reduce(lambda A, B: np.tensordot(A, B, axes=([2], [0])).reshape(
        A.shape[0], -1, B.shape[2]), sites[k:k + n])
        for k in range(0, long.n_uc, n)]
    m, rho = len(cells), C @ C.conj().T
    at = np.cumsum([0] + [A.shape[0] for A in cells])
    AL = np.zeros((at[-1], cells[0].shape[1], at[-1]), dtype=complex)
    C = np.zeros((at[-1],) * 2, dtype=complex)
    for k in range(m - 1, -1, -1):
        j = (k + 1) % m
        AL[at[k]:at[k + 1], :, at[j]:at[j + 1]] = cells[k]
        rho = np.einsum("asb,bc,dsc->ad", cells[k], rho, cells[k].conj(),
                        optimize=True)
        e, V = np.linalg.eigh((rho + rho.conj().T) / 2)
        C[at[k]:at[k + 1], at[k]:at[k + 1]] = (
            V * np.sqrt(np.maximum(e, 0) / m)) @ V.conj().T
    AC = np.tensordot(AL, C, axes=([2], [0]))
    AR = np.tensordot(np.linalg.pinv(C, rcond=1e-9), AC, axes=([1], [0]))
    args = (short._pyitensor_sites(), n, at[-1], AL.shape[1], AL, AR, C)
    state = (infinitechain._V3Uniform(*args, 1.0)
             if long.itensor_version == 3 else
             vumps.UniformMPS(*args, AC, 1.0))
    return short._derived_chain(state, "summps")


# -- finding 4: one ordered state on the two-site cell of iDMRG ------------

CANTED = [(3.0, [("Sz", 0), ("Sz", 1)]), (-0.5, [("Sx", 0)]),
          (0.5, [("Sz", 0), ("Sx", 1)]), (-0.5, [("Sx", 0), ("Sz", 1)])]


@pytest.mark.parametrize("version", VERSIONS)
def test_neel_state_on_the_one_site_cell_of_idmrg(version):
    """S(q) runs over both sites of the Neel state. The readers of one block
    give that of the first site, like vev and correlator, and an operator the
    mean over the cells, each with a warning."""
    ic = _chain([2], CANTED, version, 12, "idmrg")
    ic.maxiter = 60
    m = ic.vev("Sz", 0).real
    assert abs(m) > 0.4                     # one ordered state
    ring = _Ring(SPIN_HALF, CANTED, 10, 2, "Sz")
    qs = 2 * np.pi * np.arange(5) / 10
    for name in ("S+", "Sx"):
        assert ic.get_structure_factor(name, qs) == pytest.approx(
            ring.structure_factor(name, qs), abs=1e-5)
    with pytest.warns(RuntimeWarning):
        rho = ic.get_rdm(0, 1)
    assert np.trace(rho @ SPIN_HALF["Sz"]).real == pytest.approx(m, abs=1e-6)
    with pytest.warns(RuntimeWarning):
        x, P = ic.get_counting_statistics("Sz", 1)
    assert x @ P == pytest.approx(m, abs=1e-6)
    with pytest.warns(RuntimeWarning):
        mean = ic.vev(ic.get_operator("Sz", 0))
    assert abs(mean) < 1e-6


# -- finding 6: the superposition of the translates on a short cell --------

@pytest.mark.parametrize("version", VERSIONS)
def test_dimerized_chain_on_a_one_site_cell(version):
    """The Majumdar-Ghosh chain has two dimerized ground states, which are
    products of singlets. A one-site cell holds their superposition."""
    terms = [(J, [(a, 0), (a, r)]) for a in ("Sx", "Sy", "Sz")
             for r, J in ((1, 1.0), (2, 0.5))]
    long = _chain([2, 2], _long(terms, 2), version, 2)
    assert long.gs_energy() == pytest.approx(-0.375, abs=1e-8)
    ic = _on_a_shorter_cell(long, _chain([2], terms, version, 4))
    qs = np.linspace(0, np.pi, 5)
    assert ic.get_structure_factor("Sz", qs) == pytest.approx(
        (1 - np.cos(qs)) / 4, abs=1e-6)
    assert ic.get_correlation_length() < 0.1
    assert ic.correlator("Sz", 0, "Sz", 1) == pytest.approx(-0.125, abs=1e-6)
    assert ic.get_bond_entropy() == pytest.approx(1.5 * np.log(2), abs=1e-5)


def _clock(g):
    """Spin 1 with the bonds (+,0), (0,-) and (-,+) favored, so that the state
    repeats after three sites, and a field g(X+X^+) that shifts the states."""
    P = [[(0.5, ["Sz", "Sz"]), (0.5, ["Sz"])],
         [(1.0, []), (-1.0, ["Sz", "Sz"])],
         [(0.5, ["Sz", "Sz"]), (-0.5, ["Sz"])]]
    out = [(-a * b, [(x, 0) for x in A] + [(y, 1) for y in B] or [("Id", 0)])
           for k in range(3) for a, A in P[k] for b, B in P[(k + 1) % 3]]
    for name in ("S+", "S-"):
        out += [(-g / np.sqrt(2), [(name, 0)]), (-g / 2, [(name, 0)] * 2)]
    return out


def _wave(V, phi=0.3):
    """Fermions with a complex hopping and a repulsion V at half filling"""
    z = np.exp(1j * phi)
    return [(-z, [("Cdag", 0), ("C", 1)]),
            (-np.conj(z), [("Cdag", 1), ("C", 0)]),
            (V, [("N", 0), ("N", 1)]), (-V, [("N", 0)])]


def _long(terms, m):
    return [(c, [(name, s + k) for name, s in f])
            for c, f in terms for k in range(m)]


@pytest.mark.parametrize("version,kind,terms,m,maxm,names,ring", [
    ("python", 3, _clock(0.1), 3, 6, ("Sz", "S+"),
     (SPIN_ONE, 9, "Sz", None)),
    pytest.param(3, 0, _wave(10.0), 2, 8, ("N", "C"), (FERMION, 10, "N", 5),
                 marks=VERSIONS[1].marks)])
def test_superposition_of_translates(version, kind, terms, m, maxm, names,
                                     ring):
    """A period of three and a charge density wave on a one-site cell. The
    averages are the means over the ordered states, and the connected
    correlators and xi are those of each one."""
    local, L, order, number = ring
    long = _chain([kind] * m, _long(terms, m), version, maxm)
    long.gs_energy()
    cat = _on_a_shorter_cell(long, _chain([kind], terms, version, m * maxm))
    exact = _Ring(local, terms, L, m, order, number=number)
    qs = 2 * np.pi * np.arange(5) / L
    for name in names:
        S = exact.structure_factor(name, qs)
        assert long.get_structure_factor(name, qs) == pytest.approx(
            S, abs=1e-4)
        for ic in (cat, cat.summps(cat),
                   cat.apply_operator(cat.get_operator("Id", 0))):
            assert ic.get_structure_factor(name, qs) == pytest.approx(
                S, abs=1e-4)
    assert cat.get_correlation_length() == pytest.approx(
        long.get_correlation_length(), rel=0.01)
    a = names[0]
    assert cat.vev(a, 0) == pytest.approx(
        np.mean([long.vev(a, i) for i in range(m)]), abs=1e-6)
    assert np.abs(cat.get_rdm(0, 2) - np.mean(
        [long.get_rdm(i, 2) for i in range(m)], axis=0)).max() < 1e-6
    # a quench: the density-density correlator of two neighbors
    pair = [long.get_operator(a, i) * long.get_operator(
        a, (i + 1) % m, group=(i + 1) // m) for i in range(m)]
    field = [(0.5, [(a, 0), (a, 1)])] + (
        [(0.7, [("Sx", 0)])] if kind else _wave(0.0)[:2])
    kw = dict(nt=2, dt=0.1, maxdim=24)
    y = long.evolve_and_measure(pair, h=_cell(long, _long(field, m)), **kw)[1]
    x = cat.evolve_and_measure(
        cat.get_operator(a, 0) * cat.get_operator(a, 0, group=1),
        h=_cell(cat, field), **kw)[1]
    assert np.abs(x - y.mean(axis=0)).max() < 1e-5


@pytest.mark.parametrize("version", VERSIONS)
def test_uniform_state_on_two_cells(version):
    """A state without order gives the same numbers on both cells."""
    a, b = (_chain([2] * n, _long(_tfim(2.0), n), version, 4) for n in (1, 2))
    a.etol = b.etol = 1e-8
    qs = np.linspace(0, np.pi, 4)
    assert a.get_structure_factor("Sx", qs) == pytest.approx(
        b.get_structure_factor("Sx", qs), abs=1e-4)
    assert a.get_correlation_length() == pytest.approx(
        b.get_correlation_length(), rel=0.03)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        a.get_rdm(0, 2)
        a.vev(a.get_operator("Sx", 0))


@pytest.mark.parametrize("version", VERSIONS)
def test_window_correlator_of_a_superposition(version):
    """The connected S(k, w) of an ordered Ising chain has no peak at zero
    frequency from the order, whether the solver gives one of the ordered
    states (VUMPS) or their superposition (iDMRG)."""
    kw = dict(n_window=6, dt=0.2, nt=8, maxdim=16, x_values=range(-2, 3),
              ks=[0.0, 1.0], es=np.linspace(-1, 5, 7), delta=1.0)
    S = [_ising(0.5, 1, version, method).td_dynamical_correlator(
        "Sx", 0, "Sx", **kw)[2] for method in METHODS]
    assert np.abs(S[0]).max() > 1e-3
    assert np.abs(S[0] - S[1]).max() < 1e-5


# -- finding 5: the correlation length of non-Hermitian fermions -----------

def _longest(*polynomials):
    """The decay length of the free correlators, from the branch points
    E(z) = 0 of the band at complex z = e^{ik}, the roots of `polynomials`"""
    return max(1 / abs(np.log(abs(z))) for p in polynomials
               for z in np.roots(p))


@pytest.mark.parametrize("version,model", [
    ("python", "two sites"),
    pytest.param(3, "pairing", marks=VERSIONS[1].marks)])
def test_correlation_length_of_non_hermitian_fermions(version, model):
    """A complex staggered potential on two sites per cell, and a chain with
    pairing and a complex chemical potential. A finite bond dimension gives a
    shorter length, which grows to the exact one."""
    if model == "two sites":
        t, m = 0.4, 0.5 + 0.3j      # E^2 = m^2 + (1 + t z)(1 + t/z)
        exact = 2 * _longest([t, m**2 + 1 + t**2, t])
        ic = _chain([0, 0], [(x, [("Cdag", i), ("C", j)]) for x, i, j in (
            (1, 0, 1), (1, 1, 0), (t, 1, 2), (t, 2, 1))]
            + [(m, [("N", 0)]), (-m, [("N", 1)])], version, 24)
    else:
        mu, gap = 0.6 + 0.5j, 0.7   # E^2 = (z + 1/z + mu)^2 - gap^2 (z-1/z)^2
        exact = _longest([1 - gap, mu, 1 + gap], [1 + gap, mu, 1 - gap])
        ic = _chain([0], [(-1, [("Cdag", 0), ("C", 1)]),
                          (1, [("C", 0), ("Cdag", 1)]),
                          (gap, [("Cdag", 0), ("Cdag", 1)]),
                          (-gap, [("C", 0), ("C", 1)]), (-mu, [("N", 0)])],
                    version, 24)
    xi, ic.etol = [], 1e-7
    for ic.cutoff in (1e-9, 1e-13):
        ic.gs_energy()
        xi.append(ic.get_correlation_length())
    assert xi[0] < xi[1] < exact
    assert xi[1] == pytest.approx(exact, rel=0.18)


@pytest.mark.parametrize("version,h", [
    ("python", 0.6), pytest.param(3, 0.6 + 0.2j, marks=VERSIONS[1].marks)])
def test_string_correlator_of_a_product_point(version, h):
    """Where h^2 + gap^2 = 1 the chain with pairing has a product state of the
    spin language as a ground state, also for a complex h. Its odd correlators
    decay by <F> per site."""
    gap = np.sqrt(1 - h**2 + 0j)
    ic = _chain([0], [(-1, [("Cdag", 0), ("C", 1)]),
                      (1, [("C", 0), ("Cdag", 1)]),
                      (-gap, [("Cdag", 0), ("Cdag", 1)]),
                      (gap, [("C", 0), ("C", 1)]), (2 * h, [("N", 0)])],
                version, 4)
    ic.gs_energy()
    # H is a sum of bonds, and the product state is a lowest state of each
    C, F = FERMION["C"], FERMION["F"]
    one = np.eye(2)
    c0, c1 = np.kron(C, one), np.kron(F, C)
    H = (-(c0.T @ c1 + c1.T @ c0) - gap * (c0.T @ c1.T + c1 @ c0)
         + h * (c0.T @ c0 + c1.T @ c1))
    e, V = np.linalg.eig(H)
    low = np.flatnonzero(np.abs(e - e[np.argmin(e.real)]) < 1e-9)
    assert len(low) == 2                    # one state of each parity
    assert e[low[0]] - h == pytest.approx(ic.e0 - h, abs=1e-6)
    even = V[:, low[np.argmax(np.abs(V[0, low]))]]
    x = np.sqrt(even[3] / even[0])          # (1, x) on each site
    f = (1 - abs(x)**2) / (1 + abs(x)**2)
    assert ic.get_correlation_length() == pytest.approx(
        -1 / np.log(abs(f)), rel=1e-3)


def test_non_hermitian_chain_with_a_far_coupling():
    """The readers of a state that the solver holds on blocks of several
    sites: the energy as an average, and the density matrix of three sites."""
    terms = [(x, [("Sx", 0), ("Sx", r)]) for r, x in ((1, -4), (2, -2))]
    terms.append((-6 - 0.8j, [("Sz", 0)]))
    ic = _chain([2], terms, "python", 4)
    ic.etol = 1e-8
    e = ic.gs_energy()
    assert ic.vev(ic.hamiltonian) == pytest.approx(e, abs=1e-5)
    X, Z, one = SPIN_HALF["Sx"], SPIN_HALF["Sz"], np.eye(2)
    h = (-4 * np.kron(np.kron(X, X), one) - 2 * np.kron(np.kron(X, one), X)
         - (6 + 0.8j) * np.kron(Z, np.eye(4)))
    assert np.trace(ic.get_rdm(0, 3) @ h) == pytest.approx(e, abs=1e-5)


# -- finding 9: an operator on a superposition -----------------------------

@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("method", METHODS)
def test_operator_on_a_superposition(version, method):
    """The operator acts on each ordered state. The weights stay when it is
    unitary, and the state of the largest norm is left when it is not."""
    up, dn = (_ising(0.5, 1, version, method, h=h) for h in (0.02, -0.02))
    cat = up.summps(dn, weights=(1, 3))
    x = up.vev("Sx", 0).real
    Id, Sx = (up.get_operator(name, 0) for name in ("Id", "Sx"))
    flip = 2 * up.get_operator("Sz", 0)
    same, flipped = cat.apply_operator(Id), cat.apply_operator(flip)
    assert same.eta == pytest.approx(1, abs=1e-6)
    assert flipped.eta == pytest.approx(1, abs=1e-6)
    assert same.vev("Sx", 0) == pytest.approx(-x / 2, abs=1e-5)
    assert flipped.vev("Sx", 0) == pytest.approx(x / 2, abs=1e-5)
    for new in (same, flipped):
        for name, r in (("Sx", 3), ("Sz", 1)):
            assert abs(new.correlator(name, 0, name, r)
                       - cat.correlator(name, 0, name, r)) < 1e-5
        assert new.get_bond_entropy() == pytest.approx(
            cat.get_bond_entropy(), abs=1e-5)
    tilted = cat.apply_operator(Id + 0.4 * Sx)    # larger on the up state
    alone = up.apply_operator(Id + 0.4 * Sx)
    assert tilted.eta == pytest.approx(alone.eta, abs=1e-5)
    assert tilted.vev("Sx", 0) == pytest.approx(alone.vev("Sx", 0), abs=1e-5)
    # the solver's own superposition, or its ordered state
    own = _ising(0.5, 1, version, method)
    m = own.vev("Sx", 0)
    assert own.apply_operator(Id).vev("Sx", 0) == pytest.approx(m, abs=1e-5)
    assert own.apply_operator(flip).vev("Sx", 0) == pytest.approx(
        -m, abs=1e-5)
