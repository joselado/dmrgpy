"""The fermion parity of an infinite chain: averages and overlaps in the
topological phase of the Kitaev chain (hunt 12 of 2026-12-23)."""
import pytest
from dmrgpy import cppext, infinitechain

BACKENDS = ["python"] + ([3] if cppext.available(3) else [])


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("mu", [.5, 3.])
def test_kitaev_chain_and_its_parity(version, mu):
    ic = infinitechain.Infinite_Many_Body_Chain([0], itensor_version=version)
    c, cd = ic.get_operator("C", 0), ic.get_operator("Cdag", 0)
    c1 = ic.get_operator("C", 0, group=1)
    cd1 = ic.get_operator("Cdag", 0, group=1)
    n = ic.get_operator("N", 0)
    ic.set_hamiltonian(-1.*(cd*c1) - 1.*(cd1*c) + 1.*(c*c1) + 1.*(cd1*cd)
                       - mu*n)
    ic.gs_method, ic.maxm = "vumps", 4
    assert abs(ic.vev("C", 0)) < 1e-6 # 0.496 in the topological phase
    # the parity of every site gives the same state of the fermions
    same = ic.apply_operator(1. - 2.*n)
    assert same.vev("N", 0) == pytest.approx(ic.vev("N", 0), abs=1e-6)
    assert ic.overlap(same) == pytest.approx(1., abs=1e-6)
    # and a rotation of the phase of the fermions gives another one
    other = ic.apply_operator(1. + (1j - 1.)*n)
    assert ic.overlap(other) < 1. - 1e-3
