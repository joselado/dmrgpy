"""The superconducting substrate route, from the fourth hunt of
docs/audit_2026_12_13_hole_hunt.md."""
import numpy as np
import pytest

from dmrgpy import ysr
from dmrgpy.ysrtk import surrogate, zaverage


def test_zero_bias_is_the_mean_of_both_sides():
    """At gap 0 the grid point w = 0 lay on neither side of the kernel, so
    broaden_poles gave exactly 0 there, a hole at the top of a Kondo peak
    on any grid that holds 0 (0.000000 between 0.50 at +-1e-5 on a chain
    of 30 sites). It is now the mean of the limits from both sides, as
    nrgspectral.broaden gives it (0.067 here, below the scale omega0 of
    the kernel, where the curve is not the spectrum)."""
    es = np.array([-1e-150, 0.0, 1e-150])
    A = zaverage.bdg_chain_dos(es, 30, 0.0, Lambda=4.0, nz=4, b=0.4)
    assert A[1] > 0.0
    assert A[1] == pytest.approx(0.5*(A[0] + A[2]), rel=1e-10)
    w, wt = np.array([-2e-3, 1e-4, 3e-3]), np.array([0.3, 0.5, 0.2])
    a0 = zaverage.broaden_poles(np.array([0.0]), w, wt, b=0.6)[0][0]
    side = zaverage.broaden_poles(np.array([1e-150, -1e-150]), w, wt,
                                  b=0.6)[0]
    assert a0 == pytest.approx(0.5*(side[0] + side[1]), rel=1e-12)


def test_subgap_energies_refuses_several_spins():
    """A surrogate chain of two spins was read as one spin, and two free
    doublets came back as a singlet (E_ysr = +0.374 where one spin gives
    -0.374 at L = 1)."""
    fit = surrogate.fit_surrogate(1, Delta=0.5, D=1.0)
    fc = surrogate.surrogate_kondo_chain(N=2, J=0.3, Delta=0.5, L=1,
                                         fit=fit, itensor_version="python")
    with pytest.raises(ValueError, match="sector_energies"):
        ysr.subgap_energies(fc, mode="ED")


def test_tip_convolution_is_not_shifted_by_half_a_step():
    """The grid point w = 0 had full weight on one side, so a flat sample
    gave rho_tip(V + dw/2): 8.75 at V = +0.30 and 0 at V = -0.30, next to
    the coherence peak of the tip at 0.303. The curve of a flat sample is
    symmetric in V, and it is the exact mean of rho_tip over one grid
    step around V."""
    es = np.linspace(-1.0, 1.0, 201)
    dw, Dt = es[1] - es[0], 0.303
    Vs = np.array([-0.30, 0.30, -0.31, 0.31, -0.5, 0.5])
    _, g = ysr.tip_convolution(es, np.ones(len(es)), Dt, Vs=Vs)
    for i in (0, 2, 4):
        assert g[i] == pytest.approx(g[i + 1], rel=1e-10)
    F = lambda v: np.sign(v)*np.sqrt(np.maximum(v*v - Dt*Dt, 0.0))
    assert np.allclose(g, (F(Vs + dw/2) - F(Vs - dw/2))/dw, rtol=1e-8)
