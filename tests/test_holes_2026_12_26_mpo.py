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
