"""What a chain keeps when its sector, its settings or its state change
(docs/audit_2026_12_23_hole_hunt.md, hunt 14). Each number is compared with
the dense matrix, or with a new chain."""
import numpy as np
import pytest

from dmrgpy import cppext, spinchain

BACKENDS = ["python"] + ([3] if cppext.available(3) else [])


def _heisenberg(n, itensor_version, seed=0):
    r = np.random.default_rng(seed)
    sc = spinchain.Spin_Chain(["1/2"]*n, itensor_version=itensor_version)
    h = sum(float(x)*sc.SS(i, i+1)
            for i, x in enumerate(r.uniform(0.6, 1.4, n-1)))
    return sc, h


@pytest.mark.parametrize("itensor_version", BACKENDS)
def test_loss_that_vanishes_in_the_first_sector(itensor_version):
    """H = Heisenberg + i g Sz_tot is Hermitian at Sz = 0 only."""
    g = 0.4
    sc, h = _heisenberg(6, itensor_version)
    sc.maxm, sc.nsweeps = 40, 12
    sc.set_hamiltonian(h + 1j*g*sum(sc.Sz))
    ref, _ = _heisenberg(6, itensor_version)
    ref.set_hamiltonian(h)
    ref.set_conserved_sector(Sz=2)
    e2 = ref.gs_energy(mode="ED")
    sc.set_conserved_sector(Sz=0)
    sc.gs_energy()
    sc.set_conserved_sector(Sz=2)
    assert complex(sc.gs_energy()) == pytest.approx(e2 + 1j*g, abs=1e-5)


@pytest.mark.parametrize("itensor_version", BACKENDS)
def test_promotion_after_a_change_of_maxm(itensor_version):
    sc, h = _heisenberg(8, itensor_version)
    sc.set_hamiltonian(h)
    exact = sc.gs_energy(mode="ED")
    sc.maxm = 2
    sc.set_conserved_sector(Sz=0)
    assert sc.gs_energy() > exact + 1e-3
    sc.maxm = 40
    sc.promote_to_dense()
    assert sc.gs_energy() == pytest.approx(exact, abs=1e-6)


@pytest.mark.parametrize("itensor_version", BACKENDS)
def test_a_dropped_state_is_not_the_start_of_the_next_solve(itensor_version):
    """The polarized state is an eigenstate of H, and no sweep leaves it."""
    sc, h = _heisenberg(6, itensor_version)
    sc.set_hamiltonian(-1*sum(sc.Sz))
    up = sc.get_gs()
    sc.set_hamiltonian(h)
    sc.set_gs(up)
    assert sc.gs_energy() > 0
    sc.set_initial_wf(None)
    assert sc.gs_energy() == pytest.approx(sc.gs_energy(mode="ED"), abs=1e-6)


def test_an_ed_state_of_another_site_order_is_refused():
    a = spinchain.Spin_Chain(["1/2", "1", "1/2", "1"])
    b = spinchain.Spin_Chain(["1", "1/2", "1", "1/2"])
    for sc in (a, b):
        sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(3)) + sc.Sz[0])
    wf = a.get_gs(mode="ED")
    with pytest.raises(ValueError):
        b.vev(b.Sz[0], wf=wf, mode="ED")


@pytest.mark.parametrize("itensor_version", BACKENDS)
def test_purified_state_of_mixed_spins(itensor_version):
    """The start is the product of the singlets in closed form, and the band
    edges come from the physical sites."""
    from dmrgpy import thermal
    sites, T = ["1/2", "1", "3/2"], 0.7

    def energy(c):
        ss = [c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + c.Sz[i]*c.Sz[i+1]
              for i in range(2)]
        return ss[0] + 0.7*ss[1] + 0.4*c.Sz[0]
    sc = spinchain.Spin_Chain(sites)
    sc.set_hamiltonian(energy(sc))
    mat = np.asarray(sc.get_ED_obj().get_hamiltonian().todense())
    e = np.linalg.eigvalsh(mat)
    w = np.exp(-(e - e[0])/T)
    tc = thermal.Thermal_Spin_Chain(sites, T=T, itensor_version=itensor_version)
    tc.set_hamiltonian(energy(tc))
    wf = tc.get_gs()
    assert np.real(tc.MBChain.vev(energy(tc), wf=wf)) == pytest.approx(np.sum(w*e)/np.sum(w), abs=1e-5)
