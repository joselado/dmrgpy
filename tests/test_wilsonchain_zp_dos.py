"""The Zitko-Pruschke mesh for a general density of states (wilsonchain,
mesh="zp" with dos): the integral form of the representative energies.
For a flat density it is the closed form of the flat band, and for any
density the twist average of the star is the density of states itself,
which is the property that defines the mesh."""

import numpy as np
import pytest
from scipy.integrate import quad

from dmrgpy import wilsonchain as wc


@pytest.mark.parametrize("Lambda,z,band", [
    (2.0, 0.0, (-1.0, 1.0)), (2.0, 0.3, (-0.6, 1.0)),
    (4.0, 0.75, (-1.0, 1.0)), (4.0, 0.5, (-1.0, 0.4))])
def test_a_flat_density_gives_the_closed_form(Lambda, z, band):
    """A constant dos through the integral form gives the levels of the
    flat-band closed form, the top interval of a twist included, on both
    sides of an asymmetric band, down to the deepest interval."""
    x0, w0 = wc.star_levels(Lambda=Lambda, band=band, z=z, nint=30,
                            mesh="zp")
    x1, w1 = wc.star_levels(Lambda=Lambda, band=band, z=z, nint=30,
                            mesh="zp", dos=lambda e: 2.5)
    assert np.max(np.abs(w1 - w0)/w0) < 1e-12
    assert np.max(np.abs(x1 - x0)/np.abs(x0)) < 1e-12


def semicircle(e):
    return np.sqrt(max(1.0 - e*e, 0.0))


def tilted(e):
    return 1.0 + 0.8*e + 0.5*e*e


@pytest.mark.parametrize("dos,band", [(semicircle, (-1.0, 1.0)),
                                      (tilted, (-0.7, 1.0))],
                         ids=["semicircle", "tilted"])
def test_the_twist_average_of_the_star_is_the_density_of_states(dos, band):
    """Averaged over z, a level E_k(z) of weight w_k(z) spreads its
    weight as w_k/|dE_k/dz| over the energies it sweeps, so the average
    of the star is rho(e) at every energy exactly when
    rho(E_k) |dE_k/dz| = w_k for every interval (Zitko and Pruschke,
    PRB 79, 085106). Checked by central differences in z, for every
    interval but the remainder, on a semicircle and on an asymmetric band
    with a tilted density. The mean mesh misses it, by more than 0.1 at
    the top and by A_Lambda - 1 = 0.04 in the deep half, where rho is
    flat, which shows that the check sees an error at both places."""
    Lambda, nint, h = 2.0, 20, 1e-5
    norm = quad(dos, *band, epsabs=0.0, epsrel=1e-13)[0]
    side = nint + 2 # the top interval, nint more, the remainder
    deep = [i for i in range(2*side) if nint//2 <= i % side < side - 1]
    for mesh in ("zp", "mean"):
        worst, least_deep = 0.0, np.inf
        for z in (0.25, 0.6):
            x, w = wc.star_levels(Lambda=Lambda, band=band, dos=dos, z=z,
                                  nint=nint, mesh=mesh)
            xp, _ = wc.star_levels(Lambda=Lambda, band=band, dos=dos,
                                   z=z + h, nint=nint, mesh=mesh)
            xm, _ = wc.star_levels(Lambda=Lambda, band=band, dos=dos,
                                   z=z - h, nint=nint, mesh=mesh)
            assert len(x) == len(xp) == len(xm) == 2*side
            keep = [i for i in range(2*side) if i % side != side - 1]
            slope = np.abs(xp - xm)/(2.0*h)
            rho = np.array([dos(e) for e in x])/norm
            dev = np.abs(rho*slope/w - 1.0)
            worst = max(worst, np.max(dev[keep]))
            least_deep = min(least_deep, np.min(dev[deep]))
        if mesh == "zp":
            assert worst < 1e-6
        else:
            assert worst > 1e-1 and least_deep > 3e-2


def test_the_levels_are_continuous_across_a_full_twist():
    """The condition of the mesh fixes the levels up to a constant, which
    the boundary condition E = edge at the top sets. A wrong constant
    breaks the mesh at z = 0, where interval k of the twist z -> 1 and
    interval k+1 of z -> 0 both become interval k of z = 0. Checked on
    the tilted density of an asymmetric band, both sides."""
    band, nint, d = (-0.7, 1.0), 20, 1e-9
    x0, _ = wc.star_levels(Lambda=2.0, band=band, dos=tilted, z=0.0,
                           nint=nint, mesh="zp")
    x1, _ = wc.star_levels(Lambda=2.0, band=band, dos=tilted, z=1.0 - d,
                           nint=nint, mesh="zp")
    x2, _ = wc.star_levels(Lambda=2.0, band=band, dos=tilted, z=d,
                           nint=nint, mesh="zp")
    for sign in (1, -1):
        s0, s1, s2 = (v[np.sign(v) == sign] for v in (x0, x1, x2))
        ref = np.abs(s0[:nint])
        assert np.max(np.abs(s1[:nint] - s0[:nint])/ref) < 1e-8
        assert np.max(np.abs(s2[1:nint + 1] - s0[:nint])/ref) < 1e-8
