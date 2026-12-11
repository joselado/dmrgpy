"""Regression of docs/audit_2026_11_15_hole_hunt.md, finding 1: a "python"
sector solve of the 80-site Heisenberg chain at Sz=0 returned +36.42 for
-70.53. The solve runs on H plus the charge penalty lambda*(Q-q)^2, and
that sum was compressed by SVD sweeps, which lost H next to the penalty,
whose weight grows as lambda*N^2: the Neel energy of the sum was +151.6
for -39.5 at 80 sites and -5.2e6 at 120. The sum is now the direct sum,
with no sweep."""

import pytest

from dmrgpy import groundstate, spinchain
from dmrgpy.pyitensor import sector as sectortk
from dmrgpy.pyitensor.mpsalgebra import inner


@pytest.mark.parametrize("n", [80, 120])
def test_penalized_operator_is_h_plus_the_penalty_on_long_chains(n):
    sc = spinchain.Spin_Chain(["1/2"] * n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h + 2 * sc.SS(i, i + 1)
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    # the session holds H once the Hamiltonian is sent, with no solve (a
    # solve at maxm 4 and one sweep could stop outside the sector)
    groundstate.send_hamiltonian(sc)
    s = sc._session
    assert s.have_H and s.sector
    S = s._solve_H()
    neel = sectortk.sector_product_mps(s.sites, [1 + (i % 2) for i in range(n)])
    up = sectortk.sector_product_mps(s.sites, [1] * n)
    # Neel: in the sector, so the penalty vanishes and <H> = -(n-1)/2
    assert inner(neel, S, neel).real == pytest.approx(-(n - 1) / 2, abs=1e-9)
    # all up: <H> + <P> exactly
    exact = (n - 1) / 2 + inner(up, s._penalty_mpo(), up).real
    assert inner(up, S, up).real == pytest.approx(exact, rel=1e-12)
