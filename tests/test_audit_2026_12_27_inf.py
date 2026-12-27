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
