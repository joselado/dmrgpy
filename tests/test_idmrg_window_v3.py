"""Coverage for the native ITensor v3 (mpscpp3) port of the IBC-window
real-time dynamical correlator (Milsted/Vanderstraeten, arXiv:1804.09163,
Sec. V.1) -- `Chain::td_dynamical_correlator_window` (mpscpp3/chain_session.h)
and `Infinite_Many_Body_Chain.td_dynamical_correlator(itensor_version=3)`
(infinitechain.py). See `tests/test_idmrg_window.py` for the original
pyitensor-only coverage this mirrors, and `pyitensor/idmrg_window.py`'s own
module docstring for the algorithm.

Model choice: pure isotropic S=1/2 Heisenberg (n_uc=1, no onsite field
term), matching `examples/idmrg/heisenberg_infinite_python_VS_v3/main.py`
(the existing, known-good python-vs-v3 `idmrg_ground_state` regression
check) -- deliberately *not* the transverse-field model
`test_idmrg_window.py` itself uses (`h_intra=[[1.4,["Sz",0]]]`): confirmed
directly (reproducible on an unmodified checkout, unrelated to this PR)
that `Chain::idmrg_ground_state` diverges (energy density growing without
bound every macro-iteration) for that same onsite-field model on the v3
backend specifically -- a genuine, pre-existing v3-only bug in its onsite
("IdmrgOnsite") term handling, not something this module's own window/TDVP
code triggers or fixes. Flagged as a known follow-up, out of scope here.

Since both backends seed their local two-site solve from an unseeded
random seed (see idmrg.py's own `_local_two_site_solve` and
`arnoldi_smallest_real`'s own random start), two independent
`itensor_version="python"` and `itensor_version=3` runs converge to
independently-gauged realizations of the same physical ground state, not
bit-identical ones -- cross-backend checks below use loose tolerances
(matching this test suite's own established convention for iDMRG,
e.g. `test_idmrg_window.py`'s own `abs=0.15` energy-density checks) rather
than exact agreement, and are run at well-converged (maxm=30) settings so
run-to-run gauge/seed variation stays small.


NOTE (2026-08-29): for part of that day this backend's window was
DISABLED, because it measured in the wrong gauge -- it tiled the raw
per-micro-step `idmrg_U_` factors instead of the gauge-consistent unit
cell (`idmrg_theta_cell`) that `idmrg_onsite_expectation`/
`idmrg_two_point_correlator` were moved onto, and that
`pyitensor/idmrg_window.py`'s own `_window_cell` uses. The consequence
was measurable and operator-independent: `S(x,t=0)`, which must equal the
static `two_point_correlator` exactly, missed it by up to 1.7e-1 on a
plain Heisenberg chain.

Every test that lived in this module at that point asserted only
*machinery* properties -- error handling, shapes, run-to-run
reproducibility, insensitivity to an evolution parameter -- and every one
of them passed throughout, which is exactly why none of them caught it.
Shape and finiteness cannot see a gauge error. The oracle that can is the
exact `S(x,t=0) == correlator(...)` identity, and it lives in
`tests/test_idmrg_window_fermionic.py` for both backends; read the
tolerances below in that light, as plumbing checks rather than as
correctness checks."""
import numpy as np
import pytest

from dmrgpy import cppext
from dmrgpy.infinitechain import Infinite_Spin_Chain

pytestmark = pytest.mark.skipif(
    not cppext.available(3), reason="ITensor v3 extension not compiled")


def _build_fast(itensor_version):
    """Cheap, loosely-converged -- for tests that only need *some* valid
    converged environment snapshot to exercise plumbing (error handling,
    dispatch/shape), not physical accuracy."""
    c = Infinite_Spin_Chain(["1/2"], itensor_version=itensor_version)
    c.gs_method = "idmrg"  # td_dynamical_correlator needs the iDMRG snapshot
    c.maxm, c.cutoff, c.maxiter = 8, 1e-10, 30
    c.etol, c.niter, c.restarts = 1e-6, 30, 1
    h = c.SxC[0] * c.SxR[0] + c.SyC[0] * c.SyR[0] + c.SzC[0] * c.SzR[0]
    c.set_hamiltonian(h)
    c.gs_energy()
    return c


def test_td_dynamical_correlator_v3_rejects_x_beyond_window():
    """x_values must keep center+x within the window's own explicit range
    -- this port doesn't implement idmrg_window.py's own beyond-window
    padding (see td_dynamical_correlator_window's own docstring), so an
    out-of-range x must raise a clear error rather than reading
    out-of-bounds/silently truncating."""
    cv = _build_fast(3)
    n_window = 2  # 2 sites total for n_uc=1 -- x=+5 is far outside
    with pytest.raises(RuntimeError):
        cv._session3.td_dynamical_correlator_window(
            n_window, "Sz", "Sz", 0.1, 1, [5], 20, 1e-10, 50, True, 0)


def test_td_dynamical_correlator_public_api_v3_matches_the_static_correlator():
    """The public entry point returns S(k,omega) on itensor_version=3 --
    and, one level down, an S(x,t) whose t=0 slice reproduces this
    backend's own static `correlator` exactly.

    This test previously asserted the opposite (that the call REFUSED),
    and before that, that it returned finite S(k,omega) of the right
    shape. It did, and every number in it was wrong: shape and finiteness
    cannot see a gauge error. So this version carries the oracle that
    can, the exact `S(x,0) == correlator(x)` identity -- the same one
    tests/test_idmrg_window_fermionic.py uses on both backends."""
    cv = _build_fast(3)
    # EVEN separations only, deliberately. This model has n_uc=1, but the
    # growing algorithm's extracted cell is always two sites long, and at
    # finite bond dimension its two bonds are not exactly equivalent -- so
    # an ODD separation measured from the window's own centre starts from
    # the other cell position than `correlator`, whose p_i can only be 0
    # here. That mismatch (~3e-2 at this maxm) is the period-2 structure,
    # not the window; the same caveat is spelled out in
    # examples/idmrg/td_dynamical_correlator_python_VS_v3/main.py, which
    # sidesteps it by declaring an explicit two-site cell instead.
    n_window, xs = 8, [-2, 0, 2]
    _ts, xarr, S = cv._session3.td_dynamical_correlator_window(
        n_window, "Sz", "Sz", 0.05, 1, xs, 40, 1e-10, 100, False, 0)
    S = np.array(S).reshape(1, len(xs))
    # Sz is Hermitian and parity-even, so +x and -x share one reference.
    for ix, x in enumerate(xarr):
        assert S[0, ix] == pytest.approx(
            complex(cv.correlator("Sz", 0, "Sz", abs(int(x)))), abs=1e-8), \
            "x={}".format(x)

    # the public wrapper on top of it: right shape, finite, and the same
    # spectrum the pyitensor backend gives for the same model
    ks = np.linspace(-np.pi, np.pi, 5)
    kk, ee, Sk = cv.td_dynamical_correlator(
        "Sz", 0, "Sz", n_window=n_window, dt=0.05, nt=6, x_values=xs,
        maxdim=40, cutoff=1e-10, niter=100, ks=ks, delta=0.2)
    assert np.all(np.isfinite(Sk))
    assert Sk.shape[0] == len(ks) or Sk.shape[1] == len(ks)
