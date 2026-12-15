"""The onsite pairing of both spinful classes, and the two-particle density
matrix of a fermion chain, against ED.

- Spinful_Fermionic_Chain_Native.get_onsite_pairing() returned half of
  <c_up c_dn> (it read the operator Delta = c_up c_dn / 2), while
  Spinful_Fermionic_Chain returned <c_up c_dn>. Both now return
  <c_up c_dn>, which is checked against ED of that operator.
- get_two_particle_density_matrix() holds <c_i^dag c_j^dag c_l c_k>; its
  diagonal is the density-density correlator <n_i n_j>, i<j.
"""
import itertools
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain

MPS_VERSIONS = [
    pytest.param("python", id="python"),
    pytest.param(3, id="v3", marks=pytest.mark.skipif(
        not cppext.available(3),
        reason="requires the compiled mpscpp3 (ITensor v3) extension")),
]


def _hubbard_with_pairing(cls, n=4, t=1.0, U=2.0, D=0.4):
    """A Hubbard chain with a local pairing field, so <c_up c_dn> != 0."""
    hc = cls(n)
    h = 0
    for i in range(n - 1):
        h = h - t * (hc.Cdagup[i] * hc.Cup[i + 1]
                     + hc.Cdagdn[i] * hc.Cdn[i + 1])
    for i in range(n):
        h = h + U * (hc.Nup[i] - 0.5) * (hc.Ndn[i] - 0.5)
        h = h + D * (1 + 0.3 * i) * hc.Cup[i] * hc.Cdn[i]
    h = h + h.get_dagger()
    hc.set_hamiltonian(h)
    return hc


@pytest.mark.parametrize("cls", [fermionchain.Spinful_Fermionic_Chain,
                                 fermionchain.Spinful_Fermionic_Chain_Native],
                         ids=["interleaved", "native"])
def test_onsite_pairing_is_c_up_c_dn_on_both_classes(cls):
    hc = _hubbard_with_pairing(cls)
    ref = np.array([hc.vev(hc.Cup[i] * hc.Cdn[i], mode="ED")
                    for i in range(4)])
    assert np.max(np.abs(ref)) > 0.05     # the pairing field is felt
    p = np.array(hc.get_onsite_pairing(mode="ED"))
    assert p == pytest.approx(ref, abs=1e-8)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        hc.maxm, hc.nsweeps = 64, 12
        pd = np.array(hc.get_onsite_pairing())
    assert pd == pytest.approx(ref, abs=1e-5)


@pytest.mark.parametrize("version", MPS_VERSIONS)
def test_two_particle_density_matrix_holds_n_i_n_j(version):
    n = 5
    fc = fermionchain.Fermionic_Chain(n)
    if version == "python":
        fc.setup_python()
    else:
        fc.setup_cpp(version)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i] * fc.C[i + 1] + 0.7 * fc.N[i] * fc.N[i + 1]
    for i in range(n):
        h = h + 0.2 * (-1) ** i * fc.N[i]
    h = h + h.get_dagger()
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 64, 12
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        d2 = fc.get_two_particle_density_matrix()
    pairs = list(itertools.combinations(range(n), 2))
    assert d2.shape == (len(pairs), len(pairs))
    nn = np.array([fc.vev(fc.N[i] * fc.N[j], mode="ED") for i, j in pairs])
    assert np.real(np.diag(d2)) == pytest.approx(nn.real, abs=1e-5)
    # Tr d2 = <N(N-1)>/2, the number of pairs of particles
    N = sum(fc.N[i] for i in range(n))
    npairs = fc.vev(N * (N - 1), mode="ED").real / 2
    assert np.trace(d2).real == pytest.approx(npairs, abs=1e-5)
