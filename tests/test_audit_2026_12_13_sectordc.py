"""2026-12-13 hole hunt, the sector spectral functions (sectordc.py).

Four findings, each measured on "python" and v3:

  * the spin-resolved mu of get_spectral_function came from the target
    sectors of the call, (N+1, 2Sz=+1) and (N-1, 2Sz=-1) for spin="up",
    so a field -B Sz_tot moved it by -B/2 for up and +B/2 for down and
    A_up came out equal to A_dn. mu and the gap are now from the lowest
    states of the N+1 and N-1 charge over every Sz;
  * get_spectral_function and get_spin_spectral_function never warned on
    the captured weight, while submode="SECTOR" did;
  * the particle and hole halves solved their reference ground state
    separately, so a degenerate reference (odd N, only Nf fixed) gave
    <c c^dag> from one member and <c^dag c> from another; now one
    reference state is shared by every target sector of a call;
  * the layer-2 methods took delta <= 0.
"""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, sectordc, spinchain
from dmrgpy.multioperator import MO2matrix

BACKENDS = ["python",
            pytest.param(3, marks=pytest.mark.skipif(
                not cppext.available(3), reason="v3 extension not compiled"))]


def hubbard(n, u, b, backend):
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n, itensor_version=backend)
    h = 0
    for i in range(n - 1):
        for cd, c in ((fc.Cdagup, fc.Cup), (fc.Cdagdn, fc.Cdn)):
            h = h - cd[i] * c[i + 1] - cd[i + 1] * c[i]
    for i in range(n):
        h = h + u * fc.Nup[i] * fc.Ndn[i] - b * fc.Sz[i]
    fc.set_hamiltonian(h)
    fc.maxm = 64
    fc.nsweeps = 12
    return fc, h


@pytest.mark.parametrize("backend", BACKENDS)
def test_spin_resolved_mu_keeps_the_zeeman_field(backend):
    n, u, b = 4, 1.0, 0.4
    fc, h = hubbard(n, u, b, backend)
    ed = fc.get_ED_obj()
    H = np.array(MO2matrix(h, ed).todense())
    dn = np.diag(np.array(MO2matrix(sum(fc.Ntot), ed).todense())).real
    dz = np.diag(np.array(MO2matrix(2 * sum(fc.Sz), ed).todense())).real

    def e0(nf, sz=None):  # over every Sz when sz is None
        sel = np.abs(dn - nf) < 1e-9
        if sz is not None:
            sel = sel & (np.abs(dz - sz) < 1e-9)
        return float(np.linalg.eigvalsh(H[np.ix_(sel, sel)])[0])

    mu_exact = 0.5 * (e0(n + 1) - e0(n - 1))
    fc.set_conserved_sector(Nf=n, Sz=0)
    es = np.linspace(-4, 4, 401)
    out = {}
    for spin in ("up", "dn"):
        x, A, info = fc.get_spectral_function(
            i=1, spin=spin, es=es, delta=0.1, nex=4, return_poles=True,
            quiet=True)
        out[spin] = (np.real(A), info)
        assert info["mu"] == pytest.approx(mu_exact, abs=1e-6)
        assert info["gap"] == pytest.approx(
            e0(n + 1) + e0(n - 1) - 2 * e0(n, 0), abs=1e-6)
    # the field splits the two spins by b, which a spin-dependent mu
    # shifted away (exact max|A_up - A_dn| is 0.98 on a peak of 1.06, at
    # nex=12; the bug gives exactly 0 at any nex)
    assert np.max(np.abs(out["up"][0] - out["dn"][0])) > 0.3
    # the cached states are read again after the clone switched sectors
    # for the other spin and for the Nf-only solves: the same answer
    x, A, info = fc.get_spectral_function(
        i=1, spin="up", es=es, delta=0.1, nex=4, return_poles=True,
        quiet=True)
    assert info["mu"] == pytest.approx(out["up"][1]["mu"], abs=1e-12)
    assert np.allclose(info["weights"], out["up"][1]["weights"], atol=1e-10)
    assert np.max(np.abs(np.real(A) - out["up"][0])) < 1e-10


@pytest.mark.parametrize("backend", ["python"])
def test_layer2_methods_warn_on_the_captured_weight(backend):
    n, nex, site = 8, 2, 3  # captured 0.40, 0.30 and 0.46, measured
    sc = spinchain.Spin_Chain([2] * n, itensor_version=backend)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] \
            + sc.Sz[i] * sc.Sz[i + 1]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 40, 10
    sc.set_conserved_sector(Sz=0)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        x, S, info = sc.get_spin_spectral_function(i=site, nex=nex,
                                                   return_poles=True)
    assert min(c["captured"] for c in info["channels"].values()) < 0.9
    msgs = [str(c.message) for c in caught
            if "get_spin_spectral_function" in str(c.message)]
    assert any("nex=%d" % nex in m and "spectral weight" in m for m in msgs)

    fc = fermionchain.Fermionic_Chain(n, itensor_version=backend)
    h = 0
    for i in range(n - 1):
        h = h - (fc.Cdag[i] * fc.C[i + 1] + fc.Cdag[i + 1] * fc.C[i]) \
            + 2.0 * fc.N[i] * fc.N[i + 1]
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 40, 10
    fc.set_conserved_sector(Nf=n // 2)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        x, A, info = fc.get_spectral_function(i=site, nex=nex,
                                              return_poles=True)
    assert min(info["particle"]["captured"], info["hole"]["captured"]) < 0.9
    msgs = [str(c.message) for c in caught
            if "get_spectral_function" in str(c.message)]
    assert any("nex=%d" % nex in m and "spectral weight" in m for m in msgs)


@pytest.mark.parametrize("backend", BACKENDS)
def test_degenerate_reference_is_shared_by_both_halves(backend):
    """Odd N with only Nf fixed: the reference is a Kramers doublet, and
    both halves must read the same member, so <c c^dag> + <c^dag c> = 1."""
    n = 4
    for seed in range(3):
        np.random.seed(seed)
        fc, _ = hubbard(n, 2.0, 0.0, backend)
        fc.set_conserved_sector(Nf=n - 1)
        _, _, ip = sectordc.sector_poles(
            fc, name=(fc.Cup[0], fc.Cdagup[0]), nex=1, quiet=True)
        _, _, ih = sectordc.sector_poles(
            fc, name=(fc.Cdagup[0], fc.Cup[0]), nex=1, quiet=True)
        total = ip["sum_rule_total"] + ih["sum_rule_total"]
        assert total == pytest.approx(1.0, abs=1e-6), (seed, total)


@pytest.mark.parametrize("backend", ["python"])
@pytest.mark.parametrize("delta", [0.0])
def test_layer2_methods_refuse_a_nonpositive_delta(backend, delta):
    fc = fermionchain.Fermionic_Chain(4, itensor_version=backend)
    fc.set_hamiltonian(sum(fc.Cdag[i] * fc.C[i + 1] + fc.Cdag[i + 1] * fc.C[i]
                           for i in range(3)))
    with pytest.raises(ValueError, match="delta must be positive"):
        fc.get_spectral_function(i=0, delta=delta)
    sc = spinchain.Spin_Chain([2] * 4, itensor_version=backend)
    sc.set_hamiltonian(sum(sc.Sz[i] * sc.Sz[i + 1] for i in range(3)))
    with pytest.raises(ValueError, match="delta must be positive"):
        sc.get_spin_spectral_function(i=0, delta=delta)
