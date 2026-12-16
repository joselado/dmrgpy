"""The band edges of the julia_live KPM window are solved once per
Hamiltonian and kept on the chain (mpsjulialive/dynamics.py, band_edge),
as the "python" session keeps its own. Each edge is a cold solve from a
random start, so before the cache two KPM calls on the same state could
differ (up to 1.6e-3 of the peak on 30 sites at Sz=0)."""
import numpy as np
import pytest

from dmrgpy import spinchain
from _helpers import julia_live_param

ES = np.linspace(-1.0, 5.0, 300)


def _heisenberg(n=8):
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(n-1))
    sc.set_hamiltonian(h)
    return sc, h


@pytest.mark.parametrize("version", [julia_live_param()])
def test_two_calls_give_the_same_curve(version):
    """<Sz_3 Sz_3> twice on one chain: the second call takes the window of
    the first, so the two curves are equal."""
    sc, _ = _heisenberg()
    sc.setup_julia()
    sc.maxm, sc.nsweeps = 40, 10
    y1 = np.asarray(sc.get_dynamical_correlator(name=(sc.Sz[3], sc.Sz[3]),
                                                es=ES, delta=0.15)[1])
    y2 = np.asarray(sc.get_dynamical_correlator(name=(sc.Sz[3], sc.Sz[3]),
                                                es=ES, delta=0.15)[1])
    assert np.max(np.abs(y1 - y2)) == 0.0


@pytest.mark.parametrize("version", [julia_live_param()])
def test_a_new_hamiltonian_or_sector_solves_the_edge_again(version):
    """The top of the 8-site Heisenberg spectrum is the ferromagnet,
    E = 7/4, which the short edge solve (maxm 20, 5 sweeps) finds to about
    2e-8 at 8 sites. After 2H it is 7/2, and the cache is not reused for
    another sector either."""
    from dmrgpy.mpsjulialive.dynamics import band_edge
    sc, h = _heisenberg()
    sc.setup_julia()
    sc.maxm, sc.nsweeps = 40, 10
    assert band_edge(sc, sc.hamiltonian, "max") == pytest.approx(1.75,
                                                                abs=1e-6)
    sc.set_hamiltonian(2*h)
    assert band_edge(sc, sc.hamiltonian, "max") == pytest.approx(3.5,
                                                                abs=1e-6)
    cache = sc._julia_band_edges
    sc.set_conserved_sector(Sz=0)
    band_edge(sc, sc.hamiltonian, "max")
    assert sc._julia_band_edges is not cache
