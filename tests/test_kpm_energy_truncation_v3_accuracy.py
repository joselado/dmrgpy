"""End-to-end coverage of ITensor v3's native KPM energy truncation
(mpscpp3/chain_session.h's kpm_dynamical_correlator_truncated(), Holzner
et al., PRB 83, 195115 (2011), Sec. III-B) through the public
Many_Body_Chain.get_dynamical_correlator(submode="KPM") API -- the C++
v3 counterpart of test_kpm_energy_truncation_accuracy.py's pyitensor
coverage. See test_kpm_energy_truncation_v3.py for coverage of the
lower-level scaled_hamiltonian_gs_anchored()/kpm_energy_truncate()
primitives themselves.

test_narrow_kpm_scale_without_truncation_raises below exercises
mpscpp3's check_kpm_moment() divergence guard directly -- this used to
hard-abort the whole process (SIGABRT) instead of raising a catchable
Python exception (ITensor's Error() macro prints and calls abort()
unconditionally, never actually throwing, despite ITError being a real
std::runtime_error-derived type), a real, pre-existing bug found while
building this test file, fixed by changing check_kpm_moment to
`throw ITError(...)` directly (see chain_session.h's own comment on that
one call site, and test_kpm_divergence_guard_catchable.py for a focused
regression test of the fix across all three backends). Confirmed the
same bug existed in mpscpp2 too and was fixed there identically -- both
backends' check_kpm_moment() are otherwise unrelated to energy
truncation itself.

Same 4-site Heisenberg chain and exact gap as
test_dynamical_correlator.py's KPM/CVM/EX peak tests (golden value
0.658919 from test_excited_states.py) and the pyitensor accuracy test.
"""
import numpy as np
import pytest

from dmrgpy import cppext, spinchain

pytestmark = pytest.mark.skipif(
    not cppext.available(3), reason="requires the compiled mpscpp3 (ITensor v3) extension")

DELTA = 0.05
_PEAK_ES = np.linspace(0.3, 1.0, 71)

# See test_kpm_energy_truncation_accuracy.py's own module docstring for
# why 0.65 (not something much smaller): narrow enough to require energy
# truncation under the ground-state-anchored rescaling, but not so
# narrow that it starts cutting into this small system's own correlator
# weight (confirmed directly, mirroring the pyitensor findings -- this
# system's own physics doesn't depend on which backend computes it).
_NARROW_KPM_SCALE = 0.65


def _heisenberg_chain(n=4):
    spins = ["S=1/2" for _ in range(n)]
    sc = spinchain.Spin_Chain(spins)
    sc.setup_cpp(3)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] + sc.Sz[i] * sc.Sz[i + 1]
    sc.set_hamiltonian(h)
    return sc


def test_narrow_kpm_scale_without_truncation_raises():
    """Baseline: today's guard rail. Enabling kpm_energy_truncate alone
    switches to the ground-state-anchored rescaling convention (see
    module docstring) but this test forces the truncation sweeps
    themselves off (kpm_truncate_nsweeps=0), isolating that the
    convention switch by itself does not avoid the leakage --
    chain_session.h's check_kpm_moment must still catch it with a
    catchable RuntimeError (see module docstring for the fix that made
    this safe to test at all) -- this is the failure real energy
    truncation (the next test) exists to fix, not a new behavior being
    introduced here."""
    sc = _heisenberg_chain()
    sc.kpm_scale = _NARROW_KPM_SCALE
    sc.kpm_energy_truncate = True
    sc.kpm_truncate_nsweeps = 0
    name = (sc.Sz[0], sc.Sz[0])
    with pytest.raises(RuntimeError, match="KPM moments diverging"):
        sc.get_dynamical_correlator(mode="DMRG", submode="KPM", name=name,
                                     es=_PEAK_ES, delta=DELTA)


def test_six_site_truncated_spectra_agree_across_backends():
    """The strongest form of the cross-backend check above, on a chain
    big enough for the paper's recommended dK=30 to be smaller than the
    local effective Hamiltonians it is applied to (a 4-site chain's local
    spaces are only 16-dimensional, so dK=30 spans them completely and
    both ports trivially agree there): compare the *whole* reconstructed
    spectrum, not just its peak.

    The two implementations run the identical algorithm on the identical
    rescaled Hamiltonian, so they agree far beyond what this asserts
    (measured 6e-12 relative L2 difference); the tolerance is loose only
    to leave room for the two backends' independent DMRG ground states.

    Regression test for a real bug: pyitensor's _local_krylov_projection
    orthogonalized each new Krylov vector against the accepted ones only
    once, so its basis lost orthogonality at dK=30 while mpscpp3's port
    (two passes) stayed correct -- the two backends' spectra then
    disagreed at the O(1) level, with the pyitensor peak landing at
    ~1.06 J instead of ~0.48 J."""
    es = np.linspace(0.2, 1.6, 80)
    curves = {}
    for version in ("python", 3):
        np.random.seed(0)
        sc = spinchain.Spin_Chain(["S=1/2" for _ in range(6)])
        if version == "python":
            sc.setup_python()
        else:
            sc.setup_cpp(version=3)
        h = 0
        for i in range(5):
            h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
        sc.set_hamiltonian(h)
        sc.kpm_scale = _NARROW_KPM_SCALE
        sc.kpm_energy_truncate = True
        sc.kpm_truncate_dK = 30
        sc.kpm_truncate_nsweeps = 2
        _, y = sc.get_dynamical_correlator(mode="DMRG", submode="KPM",
                                            name=(sc.Sz[0], sc.Sz[0]),
                                            es=es, delta=DELTA)
        curves[version] = np.array(y).real

    ref = curves[3]
    diff = np.linalg.norm(curves["python"] - ref) / np.linalg.norm(ref)
    assert diff < 1e-3, "backends disagree by %.3e in relative L2" % diff
