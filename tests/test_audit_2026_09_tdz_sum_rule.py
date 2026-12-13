"""Regression for the 2026-09 audit's finding #7, the one fix in that audit
that lives in C++ (`mpscpp3/chain_session.h::Chain::tdvp_step`).

`tdvp_step` used to pass `{"DoNormalize",true}` unconditionally. exp(-i H dt)
preserves the norm only for REAL dt; along the complex-time contour that
`tdz.py`'s submode="TDZ" walks, the decay of ||psi|| is the physics, and
forcing unit norm after every step deletes it. The symptom was 36% too much
spectral weight on `itensor_version=3` (the audit recorded 0.340676 against an
exact sum rule of 0.25) while `itensor_version="python"` -- whose own stepper
never normalized -- was right.

What this pins is the SUM RULE, not a golden number, and that choice is the
point: `tests/test_dynamical_correlator.py::test_tdz_dynamical_correlator_peak_matches_exact_gap`
already existed and did not catch this, because it checks the peak POSITION
and a uniform rescaling does not move a peak. The audit's own Status note
recorded this missing assertion as outstanding; this file is it.

    integral dw C_AB(w) = <GS|A B|GS>,  which for A = B = Sz_0 on S=1/2 is 1/4.
"""
import numpy as np
import pytest

from dmrgpy import spinchain, cppext


def _chain(backend, n=6):
    sc = spinchain.Spin_Chain(["S=1/2"] * n)
    if backend == "python":
        sc.setup_python()
    else:
        sc.setup_cpp(version=backend)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] + sc.Sz[i] * sc.Sz[i + 1]
    for i in range(n):
        h = h + 0.3 * sc.Sz[i]  # breaks the Sz symmetry, as the audit's chain does
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 20, 12
    return sc


@pytest.mark.parametrize("backend", [3, "python"])
def test_tdz_integrates_to_the_exact_sum_rule(backend):
    """<Sz0 Sz0> = 1/4 exactly for S=1/2, so the TDZ spectral weight must
    integrate to 0.25 regardless of backend. Pre-fix, itensor_version=3
    returned 0.3407 (1.36x) and "python" 0.2495, at delta=0.1. At delta=0.3
    the window and the grid scale with delta, so the tail outside it and
    the bound stay the same, with a third of the time steps."""
    if backend == 3 and not cppext.available(3):
        pytest.skip("ITensor v3 extension not compiled")
    sc = _chain(backend)
    es = np.linspace(-60, 60, 4001)
    x, y = sc.get_dynamical_correlator(name=(sc.Sz[0], sc.Sz[0]), submode="TDZ",
                                       es=es, delta=0.3)
    assert np.trapezoid(y.real, x) == pytest.approx(0.25, abs=2e-3)
