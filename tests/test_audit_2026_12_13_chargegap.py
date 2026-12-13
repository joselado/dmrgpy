"""audit_2026_12_13: get_charge_gap at a ground level that holds two
particle numbers.

On the penalty route (no conserved sector) charge_gap checked the target
with round(<N>) but passed the raw <N> to the penalty. On a free chain of
odd length at mu = 0 the zero mode makes E0(2) = E0(3), the ground state is
any superposition of the two, and <N> is the weight the solver chose:
ED returned 1 instead of 0 at <N> = 2.99993, and "python" raised
RuntimeError for a target <A> = 3.44 at three seeds of three. N is now an
integer of the ground level, the one farthest from N+d, so that the gap
does not depend on the superposition, and the call warns that N is
ambiguous. The anchor is ED restricted to the sectors."""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain

V3 = pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3),
    reason="requires the compiled mpscpp3 (ITensor v3) extension"))
L = 5


def _free(b, n=L, sector=None, mu=0.0):
    fc = fermionchain.Fermionic_Chain(n)
    if b == "ED":
        fc.mode = "ED"
    elif b == "python":
        fc.setup_python()
    else:
        fc.setup_cpp(version=3)
    h = 0
    for i in range(n - 1):
        h = h - fc.Cdag[i] * fc.C[i + 1] - fc.Cdag[i + 1] * fc.C[i]
    h = h - mu * sum(fc.N)
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 20, 20
    if sector:
        fc.set_conserved_sector(**sector)
    return fc


def _sector_energies(n=L, mu=0.0):
    """E0(N) of ED restricted to each sector N = 1..n-1."""
    return {k: _free("ED", n=n, sector=dict(Nf=k), mu=mu).gs_energy()
            for k in range(1, n)}


def test_the_reference_has_a_zero_mode():
    e = _sector_energies()
    assert e[2] == pytest.approx(e[3], abs=1e-10)
    assert e[4] - e[3] == pytest.approx(1.0, abs=1e-8)


@pytest.mark.parametrize("b,seed", [("ED", 0), ("python", 0), ("python", 1),
                                    ("python", 2), (3, 0), (3, 1)])
@pytest.mark.parametrize("d", [1, -1, 2, -2])
def test_charge_gap_at_a_degenerate_n_level_matches_sector_ed(b, seed, d):
    """The level holds N = 2 and 3. N is 2 for d > 0 and 3 for d < 0:
    0 for d = +1 and -1, E0(4)-E0(2) and E0(1)-E0(3) for d = +2 and -2."""
    e = _sector_energies()
    ref = e[2 + d] - e[2] if d > 0 else e[3 + d] - e[3]
    if b == 3 and not cppext.available(3):
        pytest.skip("requires the compiled mpscpp3 (ITensor v3) extension")
    np.random.seed(seed)
    fc = _free(b)
    with pytest.warns(UserWarning, match="ambiguous"):
        gap = fc.get_charge_gap(d=d, mode="ED" if b == "ED" else "DMRG")
    assert gap == pytest.approx(ref, abs=1e-6)


@pytest.mark.parametrize("b", ["ED", "python", V3])
def test_charge_gap_without_degeneracy_does_not_warn(b):
    """A chemical potential lifts the zero mode: N = 3 alone, no warning,
    and the gap is E0(4) - E0(3) of sector ED."""
    e = _sector_energies(mu=0.3)
    fc = _free(b, mu=0.3)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        gap = fc.get_charge_gap(mode="ED" if b == "ED" else "DMRG")
    assert gap == pytest.approx(e[4] - e[3], abs=1e-6)
    assert not [x for x in w if "ambiguous" in str(x.message)]
