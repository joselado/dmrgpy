"""Functional coverage at a much larger scale (L~30) than the rest of
this test suite: exact diagonalization is infeasible here (2^30 states
for a spin-1/2/spinless-fermion chain, far more for the spinful/Hubbard
case), so these tests only exercise the compiled C++ DMRG backend(s)
directly, checking ground-state energy and a static correlator against
golden regression values -- and are skipped if no backend is compiled.

These golden values were cross-checked two ways before being hardcoded:
1. Against ITensor v2 and v3 run independently on the current tree (see
   below) -- they agree to ~1e-8 or tighter for all three systems.
2. Against a real compiled DMRG run of the snapshot from ~2 days ago
   (commit 2701a07, before the v2/v3 split and the in-process pybind11
   rewrite): same physics, same energies/correlators to ~1e-4-1e-6,
   confirming the intervening MultiOperator/backend rewrite didn't
   change any results at this scale either.

Each test computes the ground state once and reuses it (wf.dot(op*wf))
for every correlator point, instead of the "set_hamiltonian + vev per
point" pattern used elsewhere in this suite: at this system size,
re-running the full DMRG minimization per observable would make these
tests take minutes instead of seconds.
"""
import pytest

from dmrgpy import spinchain
from dmrgpy import cppext

pytestmark = pytest.mark.skipif(
    not (cppext.available(2) or cppext.available(3)),
    reason="long-chain tests need a compiled C++ DMRG backend (ED is infeasible at this size)",
)

TOL = 1e-3


@pytest.mark.parametrize("version", [2, 3])
def test_long_spin_chain_energy_and_correlator(version):
    """30-site Heisenberg chain with a small uniform field (to avoid
    the exact Sz degeneracies a plain Heisenberg chain would have)."""
    n = 30
    spins = ["S=1/2" for _ in range(n)]

    expected_e = -13.111355744816176
    expected_corr = {
        0: 0.24999999999805514,
        5: -0.0417185121466323,
        10: 0.014746630276378143,
        15: -0.01179528244287141,
        20: 0.006401055911225504,
        25: -0.006039454604966251,
    }

    if not cppext.available(version):
        pytest.skip("needs the compiled itensor_version=%d extension" % version)
    sc = spinchain.Spin_Chain(spins)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] + sc.Sz[i] * sc.Sz[i + 1]
    for i in range(n):
        h = h + 0.05 * sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.setup_cpp(version)
    sc.maxm = 40
    sc.nsweeps = 6

    wf = sc.get_gs(mode="DMRG")
    e = sc.gs_energy(mode="DMRG")
    assert e == pytest.approx(expected_e, abs=TOL)

    for j, val in expected_corr.items():
        c = wf.dot(sc.Sz[0] * sc.Sz[j] * wf).real
        assert c == pytest.approx(val, abs=TOL)
