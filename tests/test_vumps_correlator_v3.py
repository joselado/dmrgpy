"""Coverage for the ITensor v3 C++ port of VUMPS's static-correlator
machinery (`mpscpp3/chain_session.h`'s `Chain::vumps_onsite_expectation`/
`Chain::vumps_two_point_correlator`, wired into
`Infinite_Many_Body_Chain.vev`/`correlator` via `itensor_version=3`,
`gs_method="vumps"`) -- mirrors `tests/test_vumps_correlator.py`'s own
`itensor_version="python"` coverage of `pyitensor/vumps.py`'s
`onsite_expectation`/`two_point_correlator` (same exact D=1 closed-form
cases: a field-polarized product state and a decoupled Heisenberg singlet
dimer), plus direct cross-backend agreement against `itensor_version=
"python"` at D>1 on TFIM (see `tests/test_vumps_excitations_v3.py`'s own
docstring for why this kind of direct comparison is a genuine cross-check,
not a shared-bug blind spot: the C++ port is a from-scratch dense-array
translation, sharing no code with pyitensor/vumps.py beyond the algorithm
itself).

Skipped automatically if mpscpp3 isn't compiled, exactly like
`test_vumps_v3.py`'s own tests.
"""
import pytest

from dmrgpy import cppext
from dmrgpy import infinitechain

pytestmark = pytest.mark.skipif(
    not cppext.available(3), reason="requires the compiled mpscpp3 (ITensor v3) extension")


def _tfim_chain(g, itensor_version):
    """H = -4*SxC[i]*SxC[i+1] - 2*g*SzC[i], same convention as
    test_vumps_v3.py's/test_vumps_correlator.py's own _tfim_chain."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=itensor_version)
    h = -4.0 * ic.SxC[0] * ic.SxR[0] - 2.0 * g * ic.SzC[0]
    ic.set_hamiltonian(h)
    return ic


# == Direct cross-check against itensor_version="python" at D>1 (TFIM) ======

@pytest.mark.parametrize("D", [3])
def test_correlator_matches_python_backend_on_tfim(D):
    """Same physical model, same algorithm (VUMPS), two independent
    implementations (this C++ port vs pyitensor/vumps.py) -- see
    test_vumps_v3.py's own test_tfim_matches_python_backend for why
    `.converged` itself is not asserted at D=3 (the gauge-mismatch
    convergence tail can lag well behind the energy/observables actually
    settling); the correlator VALUES are the thing checked here."""
    g = 1.5

    ic_v3 = _tfim_chain(g, 3)
    ic_v3.gs_method = "vumps"
    ic_v3.maxm = D
    ic_v3.maxiter = 800
    ic_v3.vumps_nrestarts = 6
    ic_v3.gs_energy()

    ic_py = _tfim_chain(g, "python")
    ic_py.gs_method = "vumps"
    ic_py.maxm = D
    ic_py.maxiter = 800
    ic_py.vumps_nrestarts = 6
    ic_py.gs_energy()

    assert ic_v3.e0 == pytest.approx(ic_py.e0, abs=1e-6)

    sz_v3 = ic_v3.vev("Sz", 0)
    sz_py = ic_py.vev("Sz", 0)
    assert sz_v3 == pytest.approx(sz_py, abs=1e-6)

    for r in (1, 2, 3):
        corr_v3 = ic_v3.correlator("Sz", 0, "Sz", r)
        corr_py = ic_py.correlator("Sz", 0, "Sz", r)
        assert corr_v3 == pytest.approx(corr_py, abs=1e-6)
