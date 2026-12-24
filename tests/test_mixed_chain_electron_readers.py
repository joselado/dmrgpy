"""Readers of the electrons of a chain that also holds local moments: the
number and pair profiles, the correlation matrix and the charge gap. The
references are dense matrices, and the electron chain that is left when the
moments are not coupled."""
import numpy as np
import pytest

import _dense_jw_reference as jw
from dmrgpy import cppext, fermionchain, mixedchain
from dmrgpy.entanglement import \
    get_correlation_entropy_density as entropy_density

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


def _chain(version, pairing=0.0):
    """Electrons on 0 and 2 that hop across the moment 1, and a spin 1"""
    c = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F", "1"],
                                            itensor_version=version)
    t = np.exp(0.4j)*c.Cdagup[0]*c.Cup[2] + 0.8*c.Cdagdn[0]*c.Cdn[2]
    h = -1*(t + t.get_dagger()) + 0.7*c.SS(0, 1) + 0.4*c.SS(1, 2)
    h = h + 0.5*c.SS(2, 3) - 0.3*c.Sz[3] + 0.2*c.Sz[1]
    h = h + 3.0*c.Nup[0]*c.Ndn[0] + 2.0*c.Nup[2]*c.Ndn[2]
    h = h - 1.1*c.Ntot[0] - 1.3*c.Ntot[2]
    if pairing:
        for k in (0, 2):
            p = pairing*np.exp(0.3j*k)*c.Cup[k]*c.Cdn[k]
            h = h + p + p.get_dagger()
    c.set_hamiltonian(h)
    c.maxm, c.nsweeps, c.cutoff = 64, 20, 1e-14
    return c


def _electrons(c):
    """The matrices of the four electron modes, in the dense space of the
    physical sites, and the ground state of H there"""
    dims = [2, 2, 2, 2, 2, 3]
    cs, _ = jw.fermion_ops([True, True, False, True, True, False], dims)[:2]
    w = np.asarray(c.get_ED_obj().get_gs_array()).ravel()
    return [np.asarray(cs[p]) for p in (0, 1, 3, 4)], w


@pytest.mark.parametrize("mode", ["ED", "DMRG"])
@pytest.mark.parametrize("version", BACKENDS)
def test_electrons_against_dense_matrices(version, mode):
    c = _chain(version, pairing=0.6)
    C, w = _electrons(c)
    ev = lambda A: np.vdot(w, A @ w)
    N = [C[k].conj().T @ C[k] + C[k+1].conj().T @ C[k+1] for k in (0, 2)]
    fluct = [ev(n @ n).real - ev(n).real**2 for n in N]
    pairs = [ev(C[k] @ C[k+1]) for k in (0, 2)]
    assert min(np.abs(pairs)) > 0.05 and min(fluct) > 0.05
    d, p = c.get_density_fluctuation(mode=mode), c.get_onsite_pairing(mode=mode)
    assert d == pytest.approx([fluct[0], 0, fluct[1], 0], abs=1e-6)
    assert p == pytest.approx([pairs[0], 0, pairs[1], 0], abs=1e-6)
    X = C + [a.conj().T for a in C]
    ref = np.array([[ev(a.conj().T @ b) for b in X] for a in X])
    cm = c.get_correlation_matrix(mode=mode, basis="Nambu")
    assert np.max(np.abs(cm - ref)) < 1e-6
    for dmmode in (None, "full"):
        cm = c.get_correlation_matrix(mode=mode, dmmode=dmmode)
        assert np.max(np.abs(cm - ref[:4, :4])) < 1e-6


@pytest.mark.parametrize("sector", [{}, {"Nf": 2}, {"Nf": 2, "Sz": 1}])
@pytest.mark.parametrize("version", BACKENDS)
def test_charge_gap(version, sector):
    """Against the lowest levels of the blocks of the dense H. In a sector
    with Sz each added electron brings +1 or -1 in units of 2 Sz"""
    c = _chain(version)
    ed = c.get_ED_obj()
    H = ed.get_hamiltonian().toarray()
    q = c.get_sector_charge_operators()
    nf, sz = [np.rint(ed.obj2matrix(q[k]).diagonal().real)
              for k in ("Nf", "Sz")]

    def e0(n, szs=None):
        k = (nf == n) & (np.isin(sz, szs) if szs is not None else True)
        return np.linalg.eigvalsh(H[np.ix_(k, k)])[0]
    levels = [e0(n) for n in range(5)]
    n0 = 2
    if not sector:
        n0 = int(np.argmin(levels))
        assert np.sort(levels)[1] - levels[n0] > 0.01  # one N in the ground level
    c.set_conserved_sector(**sector)
    for d, up in ((1, (0, 2)), (-1, (0, 2)), (2, (-1, 1, 3))):
        if not 0 <= n0+d <= 4:
            continue
        ref = e0(n0+d) - levels[n0]
        if "Sz" in sector:
            ref = e0(n0+d, up) - e0(n0, (1,))
        for mode in ("ED", "DMRG"):
            assert c.get_charge_gap(d=d, mode=mode) == \
                pytest.approx(ref, abs=1e-5)


@pytest.mark.parametrize("mode,T", [("ED", 0.0), ("DMRG", 0.0), ("ED", 0.5),
                                    ("DMRG", 0.5)])
@pytest.mark.parametrize("version", BACKENDS)
def test_free_moment_changes_no_electron_matrix(version, mode, T):
    """A moment in a field that is not coupled leaves the one- and the
    two-electron density matrix of the electron chain, and has no part in
    the correlation entropy"""
    s = fermionchain.Spinful_Fermionic_Chain(2, itensor_version=version)
    m = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F"],
                                            itensor_version=version)
    for c, b in ((s, 1), (m, 2)):
        t = np.exp(0.4j)*c.Cdagup[0]*c.Cup[b] + 0.8*c.Cdagdn[0]*c.Cdn[b]
        t = t + (0.3 + 0.2j)*c.Cdagup[0]*c.Cdn[b]
        h = -1*(t + t.get_dagger())
        for k, mu in ((0, 1.1), (b, 0.8)):
            h = h + 2.0*c.Nup[k]*c.Ndn[k] - mu*c.Nup[k] - 0.6*c.Ndn[k]
        c.set_hamiltonian(h + 0.7*c.Sz[1] if c is m else h)
        c.maxm, c.nsweeps, c.cutoff = 64, 20, 1e-14
    kw = dict(T=T) if T else {}
    ref = s.get_correlation_matrix(mode="ED", **kw)
    assert np.max(np.abs(ref - np.diag(np.diag(ref)))) > 0.05
    assert np.max(np.abs(m.get_correlation_matrix(mode=mode, **kw)
                         - ref)) < 1e-6
    ref = s.get_two_particle_density_matrix(mode="ED", **kw)
    assert np.max(np.abs(m.get_two_particle_density_matrix(mode=mode, **kw)
                         - ref)) < 1e-6
    r = entropy_density(s, mode="ED", **kw)
    assert np.sum(r) > 0.1
    assert entropy_density(m, mode=mode, **kw) == pytest.approx([r[0], 0, r[1]], abs=1e-4)
