"""A fresh ground-state solve in a conserved sector, when H conserves a
charge the sector does not fix: the energy against ED in the sector, over
several draws of H and of the start."""
import warnings

import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain
from dmrgpy.pyitensor import chain as pychain
from dmrgpy.pyitensor import sector as sectortk
from dmrgpy.pyitensor.autompo import AutoMPO
from dmrgpy.pyitensor.sites import SiteX


def _solve(build, sector, version, maxm):
    ref = build(None)
    ref.set_conserved_sector(**sector)
    ed = float(np.real(ref.gs_energy(mode="ED")))
    c = build(version)
    c.maxm, c.nsweeps = maxm, 20
    c.set_conserved_sector(**sector)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return float(np.real(c.gs_energy())), ed


def test_lowest_product_state_of_a_field_is_exact():
    """60 spins in a random field at 2Sz = 0: the lowest state has the 30
    up spins on the lowest fields. No draw of product states finds it."""
    n = 60
    h = np.random.RandomState(3).uniform(-1, 1, n)
    codes = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python").sites
    sites = SiteX(list(codes))
    ampo = AutoMPO.from_terms(sites, [(float(h[i]), [("Sz", i + 1)])
                                      for i in range(n)])
    e, plan = sectortk.lowest_product_state(sites, [("Sz", 0)], ampo, 16)
    s = np.sort(h)
    assert e == pytest.approx(0.5*(s[:30].sum() - s[30:].sum()), abs=1e-10)
    q = [sites.state_charge(i + 1, x + 1, ("Sz",))[0]
         for i, x in enumerate(plan)]
    assert sum(q) == 0
    assert 0.5*np.dot(h, q) == pytest.approx(e, abs=1e-10)


@pytest.mark.parametrize("unit", [1.0, 1e-6])
@pytest.mark.parametrize("version", ["python", 3])
def test_a_solve_that_starts_in_a_wrong_block_reaches_ed(version, unit,
                                                         monkeypatch):
    """One up spin in a field with minima on the first site and, lower, on
    the last one. Every Sz_i is conserved, and a solve that starts with the
    spin on the first site stays there, 0.5 above the ground state."""
    n, h = 6, [-0.5, 1.0, 1.0, 1.0, 1.0, -1.0]
    exact = unit*(h[-1] - 0.5*sum(h))
    c = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    c.maxm, c.nsweeps = 12, 10
    H = sum(unit*h[i]*c.Sz[i] for i in range(n))
    c.set_conserved_sector(Sz=2 - n)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if version == "python": # the fresh start itself is in that block
            def start(self, maxm=None, real=False):
                q = [1] + [-1]*(n - 1)
                return sectortk.sector_product_mps(self.sites, [
                    next(s for s in (1, 2)
                         if self.sites.state_charge(i + 1, s, ("Sz",))[0] == x)
                    for i, x in enumerate(q)])
            monkeypatch.setattr(pychain.Chain, "_default_mps", start)
            c.set_hamiltonian(H)
        else:
            c.set_hamiltonian(-5*c.Sz[0] + sum(1.0*c.Sz[i]
                                               for i in range(1, n)))
            c.gs_energy()
            wf = c.get_gs()
            c.set_hamiltonian(H)
            c.set_initial_wf_guess(wf)
        e = float(np.real(c.gs_energy()))
        assert e == pytest.approx(exact, abs=1e-6*unit)
        # the state kept is the one of that energy
        assert np.real(c.vev(H)) == pytest.approx(exact, abs=1e-6*unit)


@pytest.mark.parametrize("version", ["python", 3])
@pytest.mark.parametrize("twosz", [-4, -2, 0, 2])
def test_fields_only_in_a_sector_against_ed(twosz, version):
    """H = sum_i h_i Sz_i conserves every Sz_i, and its ground state in a
    sector of the total Sz is one product state."""
    for draw in range(4):
        h = np.random.RandomState(40 + draw).uniform(-1, 1, 6)

        def build(version):
            c = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version=version)
            c.set_hamiltonian(sum(float(h[i])*c.Sz[i] for i in range(6)))
            return c
        e, ed = _solve(build, dict(Sz=twosz), version, 12)
        assert e == pytest.approx(ed, abs=1e-6)


@pytest.mark.parametrize("nf", [2, 4])
def test_hubbard_in_a_strong_field_at_nf_only_against_ed(nf):
    """A Hubbard chain with long-range hopping conserves S^z, which a
    sector of Nf alone does not fix. In a field larger than the hopping
    the blocks of S^z are far apart."""
    n = 4
    for draw in range(3):
        rng = np.random.RandomState(70 + draw)
        ts = rng.uniform(-0.2, 0.2, (n, n))
        bs = rng.uniform(-2, 2, n)

        def build(version):
            c = fermionchain.Spinful_Fermionic_Chain(n, itensor_version=version)
            H = 0
            for i in range(n):
                for j in range(i + 1, n):
                    H = H + float(ts[i, j])*(c.Cdagup[i]*c.Cup[j]
                                             + c.Cdagdn[i]*c.Cdn[j])
            H = H + H.get_dagger()
            for i in range(n):
                H = H + 2.0*c.Nup[i]*c.Ndn[i] + float(bs[i])*c.Sz[i]
            c.set_hamiltonian(H)
            return c
        e, ed = _solve(build, dict(Nf=nf), "python", 24)
        assert e == pytest.approx(ed, abs=1e-6)
