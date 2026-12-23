"""Sector solves on hard landscapes, excited levels of blocks that H does not
join, and the units of a charge gap (hunt 12 of 2026-12-23)."""
import itertools
import warnings

import numpy as np
import pytest
from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy import effectivehamiltonian as eh
from dmrgpy.multioperatortk.charge import chain_sites
from dmrgpy.pyitensor import sector as sectortk
from dmrgpy.pyitensor.autompo import AutoMPO

BACKENDS = ["python"] + ([3] if cppext.available(3) else [])
v3 = pytest.mark.skipif(not cppext.available(3), reason="no v3 extension")


@pytest.mark.parametrize("seed", range(6))
def test_lowest_product_state_against_all_of_them(seed):
    rng = np.random.default_rng(seed)
    n = 8
    J = np.triu(rng.normal(size=(n, n))*(rng.random((n, n)) < .5), 1)
    B, K = rng.normal(size=n), rng.normal(size=n)
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    h = 0
    for i in range(n):
        h = h + B[i]*sc.Sz[i]
        for j in range(i + 1, n):
            h = h + J[i, j]*sc.Sz[j]*sc.Sz[i]
        if i < n - 1:
            h = h + .3*(sc.Sx[i]*sc.Sx[i + 1] + sc.Sy[i]*sc.Sy[i + 1])
        if i < n - 3:
            h = h + K[i]*sc.Sz[i]*sc.Sz[i + 1]*sc.Sz[i + 3]
    s = np.array(list(itertools.product((.5, -.5), repeat=n)))
    e = s@B + np.einsum("ai,ij,aj->a", s, J, s) + sum(
        K[i]*s[:, i]*s[:, i + 1]*s[:, i + 3] for i in range(n - 3))
    sites = chain_sites(sc)
    for sz in (-4, 0, 2):
        q = [("Sz", sz)]
        ampo = AutoMPO.from_terms(
            sites, sectortk.sector_terms(sites, q, h.to_terms()))
        found, plan = sectortk.lowest_product_state(sites, q, ampo, 8)
        inside = np.abs(2*s.sum(axis=1) - sz) < 1e-9
        assert found == pytest.approx(e[inside].min(), abs=1e-12)
        assert sum(1 - 2*p for p in plan) == sz


@pytest.mark.parametrize("version", BACKENDS)
def test_domains_of_a_ferromagnet_in_random_fields(version):
    """The sweeps stay in a wrong pattern of domains, the exact lowest
    product state does not."""
    n = 14
    for seed in range(3):
        rng = np.random.default_rng(seed)
        J, B = -rng.uniform(.7, 1.3, n - 1), rng.uniform(-.6, .6, n)
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
        h = 0
        for i in range(n):
            h = h + B[i]*sc.Sz[i]
        for i in range(n - 1):
            h = h + J[i]*(sc.Sz[i]*sc.Sz[i + 1] + .05*(
                sc.Sx[i]*sc.Sx[i + 1] + sc.Sy[i]*sc.Sy[i + 1]))
        sc.maxm = 24
        sc.set_hamiltonian(h)
        sc.set_conserved_sector(Sz=0)
        np.random.seed(seed)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            e = sc.gs_energy()
        assert e == pytest.approx(sc.gs_energy(mode="ED"), abs=1e-6)


@pytest.mark.parametrize("version", BACKENDS)
def test_levels_of_groups_that_h_does_not_join(version):
    """Eight fermions sites in three unconnected groups: the lowest levels sit
    in different particle numbers of the groups."""
    rng = np.random.default_rng(5)
    fc = fermionchain.Fermionic_Chain(8, itensor_version=version)
    h = 0
    for i in range(8):
        h = h + rng.uniform(-.6, .6)*fc.N[i]
    for i in (0, 1, 3, 4, 5, 6):
        h = h - (fc.Cdag[i]*fc.C[i + 1] + fc.Cdag[i + 1]*fc.C[i])
        h = h - 2.*fc.N[i]*fc.N[i + 1]
    fc.maxm = 20
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=4)
    exact = np.sort(np.real(fc.get_excited(n=5, mode="ED")))
    for seed in range(3):
        np.random.seed(seed)
        c = fc.copy()
        levels = np.sort(np.real(c.get_excited(n=5)))
        assert levels == pytest.approx(exact, abs=1e-5)


@v3
def test_energy_truncation_of_kpm_in_a_sector():
    """The states of the sum had links of opposite arrows, and the process
    was aborted."""
    n, es = 6, np.linspace(-1., 4., 120)
    curves = []
    for truncate in (True, False):
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=3)
        h = 0
        for i in range(n - 1):
            h = h + sc.Sx[i]*sc.Sx[i + 1] + sc.Sy[i]*sc.Sy[i + 1]
            h = h + sc.Sz[i]*sc.Sz[i + 1]
        sc.set_hamiltonian(h)
        sc.set_conserved_sector(Sz=0)
        sc.kpm_energy_truncate = truncate
        curves.append(sc.get_dynamical_correlator(
            name=(sc.Sz[0], sc.Sz[0]), es=es, delta=.2, submode="KPM")[1])
    # the truncation changes the shape of a line and not its weight
    weight = [np.sum(np.real(c))*(es[1] - es[0]) for c in curves]
    assert weight[0] == pytest.approx(weight[1], abs=2e-2*abs(weight[1]))


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("unit", [1e-3, 1e3])
def test_charge_gap_does_not_depend_on_the_units(version, unit):
    n = 6
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h - unit*(fc.Cdag[i]*fc.C[i + 1] + fc.Cdag[i + 1]*fc.C[i])
    fc.set_hamiltonian(h - .1*unit*sum(fc.N))
    band = np.sort(-2*np.cos(np.pi*np.arange(1, n + 1)/(n + 1))) - .1
    exact = band[band > 0].min() # free fermions
    assert fc.get_charge_gap()/unit == pytest.approx(exact, abs=1e-6)


def test_effective_couplings_say_what_they_miss():
    """On two sites next to half filling a product of the spins is nearly the
    identity and is left out of the fit, with the part of H it carries."""
    fc = fermionchain.Spinful_Fermionic_Chain(2)
    h = 4.*(fc.Nup[0]*fc.Ndn[0] + fc.Nup[1]*fc.Ndn[1])
    h = h - (fc.Cdagup[0]*fc.Cup[1] + fc.Cdagup[1]*fc.Cup[0])
    h = h - (fc.Cdagdn[0]*fc.Cdn[1] + fc.Cdagdn[1]*fc.Cdn[0])
    fc.set_hamiltonian(h - 2.*sum(fc.Ntot))
    ops = {"a": fc.Sz[0]}
    with pytest.warns(RuntimeWarning, match="miss"):
        eh.get_effective_hamiltonian_couplings(fc, mode="ED", n=4,
                                               method="full", operators=ops)
    full = {name + str(i): getattr(fc, name)[i] for name in ("Sx", "Sy", "Sz")
            for i in range(2)}
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        got = eh.get_effective_hamiltonian_couplings(
            fc, mode="ED", n=4, method="full", operators=full)
    assert len(got) > 0
