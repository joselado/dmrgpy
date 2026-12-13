"""Coverage for the ITensor v3 C++ port of VUMPS
(`mpscpp3/chain_session.h`'s `Chain::vumps_ground_state`, wired into
`Infinite_Many_Body_Chain.gs_energy` via `itensor_version=3`,
`gs_method="vumps"`) -- mirrors `tests/test_vumps.py`'s own
`itensor_version="python"` coverage of `pyitensor/vumps.py`, plus direct
cross-backend agreement checks (the two are supposed to implement the
identical algorithm -- see `VumpsResult`'s own doc comment in
chain_session.h for why this port is dense-LAPACK-based rather than
built from ITensor tensor-network objects, unlike `idmrg_ground_state`).

Skipped automatically if mpscpp3 isn't compiled, exactly like
`test_infinite_chain.py`'s own `test_itensor_version3_*` tests.
"""
import pytest

from dmrgpy import cppext
from dmrgpy import infinitechain
from dmrgpy.pyitensor import vumps as pyvumps

pytestmark = pytest.mark.skipif(
    not cppext.available(3), reason="requires the compiled mpscpp3 (ITensor v3) extension")


def _field_chain(B, itensor_version):
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=itensor_version)
    ic.set_hamiltonian(-B * ic.SzC[0])
    return ic


def _tfim_chain(g, itensor_version):
    """Same H=-4*SxSx-2*g*Sz=-sigma^x sigma^x-g*sigma^z convention as
    test_vumps.py's own _tfim_chain."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=itensor_version)
    h = -4.0 * ic.SxC[0] * ic.SxR[0] - 2.0 * g * ic.SzC[0]
    ic.set_hamiltonian(h)
    return ic


def test_field_only_matches_exact_solution():
    ic = _field_chain(0.7, 3)
    ic.gs_method = "vumps"
    ic.maxm = 1
    e0 = ic.gs_energy()
    assert ic.converged
    assert e0 == pytest.approx(-0.35, abs=1e-8)


@pytest.mark.parametrize("D", [3])
def test_tfim_matches_python_backend(D):
    """Direct cross-backend agreement: itensor_version=3's
    Chain::vumps_ground_state is a line-for-line port of
    pyitensor/vumps.py's own vumps_ground_state, so the two should agree
    on the converged energy density to close to machine precision, not
    just to the exact TFIM answer's own convergence-in-D tolerance.

    pyitensor's own VUMPS gauge_mismatch can take many more outer
    iterations than `maxiter` to cross a strict `tol=1e-10` at this D even
    once the ENERGY itself has already settled to ~1e-9 (confirmed
    directly: 5 independent D=3 runs at `maxiter=800` all landed on the
    identical energy to 9 digits while `.converged` stayed False, gauge
    mismatch ~1e-7..1e-6 -- a slow final-convergence tail, not a bad-basin
    restart-search failure, since the energy itself is reproducible, not
    scattered) -- so only THIS test's own v3 result is required to be
    `.converged` (confirmed reliable, see the tighter mismatch it reaches
    below); the pyitensor reference's own `.converged` flag is not
    asserted, only its energy value, at a tolerance loose enough to cover
    its own residual gauge-mismatch-driven energy drift."""
    g = 1.5
    ic_v3 = _tfim_chain(g, 3)
    ic_v3.gs_method = "vumps"
    ic_v3.maxm = D
    ic_v3.vumps_nrestarts = 6
    e0_v3 = ic_v3.gs_energy()
    assert ic_v3.converged

    ic_py = _tfim_chain(g, "python")
    result_py = pyvumps.vumps_ground_state(
        ic_py.site_types, ic_py._h_intra.op, ic_py._h_inter.op, ic_py.n_uc,
        D=D, tol=1e-10, maxiter=800, nrestarts=6)
    assert e0_v3 == pytest.approx(result_py.e0, abs=1e-6)


def test_idmrg_ground_state_v3_onsite_field_matches_exact_solution():
    """C++ analogue of test_infinite_chain.py's own (itensor_version=
    "python"-only) test_onsite_field_matches_exact_solution -- direct
    regression coverage, on itensor_version=3's own Chain::
    idmrg_ground_state, for the real onsite-automaton bug this audit
    found and fixed in idmrg_build_row (a site's own onsite/field term
    was landing on the automaton's F,F self-loop instead of the direct
    S,F transition, exactly the bug pyitensor/idmrg.py's own
    _build_periodic_mpo docstring documents finding and fixing on the
    Python side -- before the fix, this exact case reproducibly gave
    e0=0 and <Sz>~0 regardless of B, since W stayed block-diagonal
    between {S} and {F,pending...} with no bond term ever able to
    activate F)."""
    for B in (5.0, -5.0, 2.0):
        ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=3)
        ic.gs_method = "idmrg"
        ic.maxm, ic.maxiter, ic.etol = 4, 50, 1e-12
        ic.set_hamiltonian(-B * ic.SzC[0])
        e0 = ic.gs_energy()
        assert e0 == pytest.approx(-abs(B) / 2, abs=1e-6)
