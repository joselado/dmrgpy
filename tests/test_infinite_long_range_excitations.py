"""The excitation ansatz with couplings that reach past the next cell,
against the exact bands of a superconducting chain with first- and
second-neighbor hopping and pairing."""
import numpy as np
import pytest

from dmrgpy import cppext, infinitechain
from dmrgpy.pyitensor import idmrg_excitations as ex

VERSIONS = [pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="requires mpscpp3")), "python"]
HOP, PAIR, MU = (1.0, 0.35), (0.6, 0.25), 3.4


def _bogoliubov(k):
    xi = -2 * sum(t * np.cos((r + 1) * k) for r, t in enumerate(HOP)) - MU
    gap = 2 * sum(d * np.sin((r + 1) * k) for r, d in enumerate(PAIR))
    return np.sqrt(xi**2 + gap**2), xi


def _superconductor(n, version, maxm=8):
    ic = infinitechain.Infinite_Many_Body_Chain([0] * n, itensor_version=version)
    ic.gs_method = "vumps"
    g, h = ic.get_operator, 0
    for i in range(n):
        h = h - MU * g("N", i)
        for r, (t, d) in enumerate(zip(HOP, PAIR), start=1):
            j, c = (i + r) % n, (i + r) // n
            up, dn = g("Cdag", j, group=c), g("C", j, group=c)
            h = h - t * (g("Cdag", i) * dn + up * g("C", i))
            h = h + d * (g("C", i) * dn + up * g("Cdag", i))
    ic.set_hamiltonian(h)
    ic.maxm, ic.maxiter, ic.etol = maxm, 400, 1e-10
    return ic


@pytest.mark.parametrize("version", VERSIONS)
def test_bands_of_a_superconductor_with_second_neighbors(version):
    """The lowest level at k is the quasiparticle energy, and the weight of
    c^dag on it is u_k^2. The cell of one site has a coupling of reach 2,
    the cell of two sites folds the same bands."""
    one, two = _superconductor(1, version), _superconductor(2, version)
    k = (np.arange(4000) + 0.5) / 4000 * 2 * np.pi
    E, xi = _bogoliubov(k)
    for ic in (one, two):
        assert ic.gs_energy() == pytest.approx(0.5 * np.mean(xi - E), abs=1e-6)
    for q in (0.0, 0.9, 2.2):
        E, xi = _bogoliubov(q)
        levels, weights = one.spectral_weights("Cdag", q, n=1)
        assert levels[0].real == pytest.approx(E, abs=2e-4)
        assert weights[0] == pytest.approx(0.5 * (1 + xi / E), abs=2e-3)
        folded = min(_bogoliubov(q / 2 + np.pi * m)[0] for m in range(2))
        assert two.excitation_energies(q, n=1)[0].real == pytest.approx(
            folded, abs=2e-4)


def test_effective_hamiltonian_with_links_is_hermitian_and_matches_the_reference():
    ic = _superconductor(1, "python", maxm=6)
    ic.gs_energy()
    env = ic._get_excitation_environment()
    rng = np.random.default_rng(3)
    for sector in (env.even, env.odd):
        assert sector.links
        H = ex._build_H_eff_dense(0.7, sector)
        assert np.abs(H - H.conj().T).max() < 1e-7
        n = sector.D * (sector.d_g - 1)
        X = rng.normal(size=(n, sector.D)) + 1j * rng.normal(size=(n, sector.D))
        assert ex._h_eff_action(0.7, X, sector) == pytest.approx(
            ex._h_eff_action_reference(0.7, X, sector), abs=1e-10)
