"""An operator written as products of MPOs whose factors change the charge,
the S^2 of a total spin, in a conserved sector (2026-12-26)."""
import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain


@pytest.mark.parametrize("version", ["python", 3])
@pytest.mark.parametrize("sector_first", [False, True])
def test_total_spin_penalty_as_mpos_in_a_sector(version, sector_first):
    n = 6
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = sum(sc.SS(i, i+1) for i in range(n-1)) if hasattr(sc, "SS") else \
        sum(S[i]*S[i+1] for S in (sc.Sx, sc.Sy, sc.Sz) for i in range(n-1))
    h = h + 0.3*sc.Sz[0]

    def penalized():
        S2 = sum(sc.toMPO(sum(S))*sc.toMPO(sum(S))
                 for S in (sc.Sx, sc.Sy, sc.Sz))
        return sc.toMPO(h) + 0.7*(S2 - 2.)

    if sector_first:
        sc.set_conserved_sector(Sz=2)
        H = penalized()
    else:
        H = penalized()
        sc.set_conserved_sector(Sz=2)
    sc.set_hamiltonian(H)
    e = sc.gs_energy()
    ref = spinchain.Spin_Chain(["S=1/2"]*n)
    ref.set_conserved_sector(Sz=2)
    S2 = sum(sum(S)*sum(S) for S in (ref.Sx, ref.Sy, ref.Sz))
    ref.set_hamiltonian(h + 0.7*(S2 - 2.))
    assert e == pytest.approx(ref.gs_energy(mode="ED"), abs=1e-8)
    wf = sc.get_gs()
    assert wf.aMb(H, wf).real == pytest.approx(e, abs=1e-8)


@pytest.mark.parametrize("version", ["python", 3])
def test_a_factor_alone_is_refused_in_a_sector(version):
    fc = fermionchain.Fermionic_Chain(4, itensor_version=version)
    fc.set_hamiltonian(sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
                           for i in range(3)))
    fc.set_conserved_sector(Nf=2)
    wf = fc.get_gs()
    A = fc.toMPO(fc.Cdag[0])
    with pytest.raises(ValueError):
        A*wf
    n = A*fc.toMPO(fc.C[0])  # the density, which keeps the charge
    assert wf.aMb(n, wf).real == pytest.approx(fc.vev(fc.N[0]).real, abs=1e-9)
    assert fc.vev(n).real == pytest.approx(fc.vev(fc.N[0]).real, abs=1e-9)


@pytest.mark.parametrize("sector", [None, 2])
def test_readers_of_an_operator_built_on_ed(sector):
    """Terms and toMPO(mode="ED") are one operator for the methods that take
    an operator and no state."""
    fc = fermionchain.Fermionic_Chain(4)
    hop = sum(fc.Cdag[i]*fc.C[i+1] for i in range(3))
    fc.set_hamiltonian(hop + hop.get_dagger() + 0.8*fc.N[1]*fc.N[2]
                       + 0.3*fc.N[0])
    if sector is not None:
        fc.set_conserved_sector(Nf=sector)
    A = hop + hop.get_dagger() + 0.4*fc.N[0]
    a = fc.toMPO(A, mode="ED")
    assert fc.is_hermitian(a) and not fc.is_hermitian(fc.toMPO(hop, mode="ED"))
    assert fc.is_zero_operator(a - a) and not fc.is_zero_operator(a)
    assert fc.bandwidth(a) == pytest.approx(fc.bandwidth(A, mode="ED"),
                                            abs=1e-9)
    assert fc.trace(a) == pytest.approx(fc.trace(A, mode="ED"), abs=1e-9)
    metric = 1. + 0.2*fc.N[0]
    lam = fc.gs_energy_generalized(metric, mode="ED")
    assert fc.gs_energy_generalized(fc.toMPO(metric, mode="ED"), mode="ED") \
        == pytest.approx(lam, abs=1e-10)
