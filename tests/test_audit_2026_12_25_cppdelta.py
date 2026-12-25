"""Hunt of 2026-12-25, lens cppdelta. A large diagonal term of H, such as a
penalty that fixes a charge, does not hide sweeps that did not converge, and
the moments of KPM do not depend on a constant in H."""
import warnings

import numpy as np
import pytest

from dmrgpy import kpmdmrg, spinchain

S = {"x": np.array([[0, .5], [.5, 0]]), "y": np.array([[0, -.5j], [.5j, 0]]),
     "z": np.diag([.5, -.5])}


def spin(a, j, n):
    """S^a of site j as a dense matrix on n spins 1/2"""
    return np.kron(np.kron(np.eye(2**j), S[a]), np.eye(2**(n-1-j)))


def penalized(seed, n, P):
    """A random chain with couplings of order 1 plus P (Sz_tot - m)^2, as a
    function of its operators, the product and the identity"""
    rng = np.random.default_rng(seed)
    J, hz = rng.normal(size=(n-1, 2)), rng.normal(size=n)/2
    m = int(rng.integers(-1, 2))

    def h(x, y, z, mul, one):
        q = sum(z[j] for j in range(n)) - m*one
        return (sum(J[i, 0]*(mul(x[i], x[i+1]) + mul(y[i], y[i+1]))
                    + J[i, 1]*mul(z[i], z[i+1]) for i in range(n-1))
                + sum(hz[j]*z[j] for j in range(n)) + P*mul(q, q))
    return h


@pytest.mark.parametrize("version", [3, "python"])
def test_a_wrong_energy_under_a_penalty_warns(version):
    """The energy is the ED one, or the solve says that it did not converge.
    The tolerance followed the penalty, and v3 was up to a gap (0.25) above
    the ground state in silence."""
    n, silent = 8, []
    for seed in (10, 13, 22, 24, 31, 36, 39):
        h = penalized(seed, n, 1e3)
        e0 = np.linalg.eigvalsh(h(*[[spin(a, j, n) for j in range(n)]
                                    for a in "xyz"], np.matmul,
                                  np.eye(2**n)))[0]
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
        sc.set_hamiltonian(h(sc.Sx, sc.Sy, sc.Sz, lambda p, q: p*q, 1))
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            e = sc.gs_energy()
        warned = any(issubclass(x.category, RuntimeWarning) for x in w)
        if e - e0 > 1e-5 and not warned: silent.append((seed, e - e0))
    assert silent == []


def random_chain(seed, n):
    """First- and second-neighbor couplings and fields that conserve Sz, as a
    function of the operators and the product"""
    rng = np.random.default_rng(seed)
    pairs = [(i, i+d) for d in (1, 2) for i in range(n-d)]
    J = {p: rng.normal() for p in pairs}
    D = {p: rng.normal() for p in pairs}
    hz = rng.normal(size=n)/2
    return lambda x, y, z, mul: (
        sum(J[p]*(mul(x[p[0]], x[p[1]]) + mul(y[p[0]], y[p[1]]))
            + D[p]*mul(z[p[0]], z[p[1]]) for p in pairs)
        + sum(hz[j]*z[j] for j in range(n)))


@pytest.mark.parametrize("version", [3, "python"])
@pytest.mark.parametrize("seed,sector", [(2, False), (2, True), (1, False)])
def test_kpm_moments_next_to_a_constant(version, seed, sector):
    """<Sz_0 T_k(H') Sz_0> against dense matrices, H' scaled on the band of
    the route, in the whole space and in the sector Sz=0. The constant
    cancels against the shift of H', and the couplings survive it."""
    n, C = 6, 1e5
    h = random_chain(seed, n)
    H = h(*[[spin(a, j, n) for j in range(n)] for a in "xyz"],
          np.matmul).astype(complex)
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    if sector: sc.set_conserved_sector(Sz=0)
    sc.set_hamiltonian(h(sc.Sx, sc.Sy, sc.Sz, lambda p, q: p*q) + C)
    mus, emin, emax, scale, _, _ = kpmdmrg.dynamical_correlator_moments(
        sc, name=(sc.Sz[0], sc.Sz[0]), delta=0.2)
    keep = np.ones(2**n, bool)
    if sector:
        sz_tot = sum(spin("z", j, n) for j in range(n)).diagonal()
        keep = np.rint(sz_tot) == 0
    H, sz = H[np.ix_(keep, keep)], spin("z", 0, n)[np.ix_(keep, keep)]
    v = sz@np.linalg.eigh(H)[1][:, 0]
    hs = scale*(H - ((emin + emax)/2 - C)*np.eye(len(H)))
    t = [v, hs@v]
    for _ in range(len(mus)-2): t.append(2*hs@t[-1] - t[-2])
    ref = np.array([np.vdot(v, x) for x in t])
    assert np.max(np.abs(np.array(mus) - ref)) < 1e-6*ref[0].real
