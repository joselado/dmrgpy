"""Stored answers and their keys, and non-Hermitian chains in a sector
(docs/audit_2026_12_23_hole_hunt.md, hunt 15). The references are dense
matrices, ED, or a new chain with the same settings."""
import warnings

import numpy as np
import pytest
import scipy.linalg

from dmrgpy import cppext, fermionchain, spinchain, timedependent

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the ITensor v3 extension"))]


def _spins(n, version, maxm=32):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.maxm, sc.nsweeps = maxm, 12
    return sc


def _heisenberg(sc, n):
    return sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
               + sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("route", ["ED", "TDVP", "MPO"])
def test_average_along_a_no_jump_trajectory(version, route):
    """A uniform loss commutes with H, so the normalized average is that of
    the chain without the loss, at every time."""
    n, nt, dt, g = 4, 41, 0.02, 0.5
    curves = []
    for loss in (0., g):
        sc = _spins(n, version, 16)
        if route == "MPO": sc.tevol_method = "MPO"
        mode = "ED" if route == "ED" else "DMRG"
        sc.set_hamiltonian(sum((-1)**i*sc.Sz[i] for i in range(n)))
        wf = sc.get_gs(mode=mode)
        sc.set_hamiltonian(_heisenberg(sc, n) + 0.3*sc.Sx[0] - 1j*loss)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            curves.append(np.real(timedependent.evolve_and_measure(sc,
                mode=mode, operator=sc.Sz[0], wf=wf, nt=nt, dt=dt)[1]))
    assert abs(curves[0][-1]-curves[0][0]) > 0.05
    assert curves[1] == pytest.approx(curves[0], abs=2e-4)


@pytest.mark.parametrize("version", BACKENDS)
def test_charge_gap_next_to_pairing(version):
    """The sectors N-1 and N+1 lie below N when the electrons attract each
    other, and a mixture of the two has <N> = N."""
    n, t, U = 3, 0.05, -1.0
    fc = fermionchain.Spinful_Fermionic_Chain(n, itensor_version=version)
    h = sum(U*(fc.Nup[i]-0.5)*(fc.Ndn[i]-0.5) for i in range(n))
    for i in range(n-1):
        for c, cd in ((fc.Cup, fc.Cdagup), (fc.Cdn, fc.Cdagdn)):
            h = h - t*(cd[i]*c[i+1] + cd[i+1]*c[i])
    fc.set_hamiltonian(h)
    levels = {}
    for nf in (2, 3, 4, 5):
        fc.set_conserved_sector(Nf=nf)
        levels[nf] = fc.gs_energy(mode="ED")
    fc.set_conserved_sector()
    exact = [levels[3]-levels[2], levels[5]-levels[4]]
    for seed in range(6):
        np.random.seed(seed)
        gap = float(np.real(fc.clone().get_charge_gap()))
        assert min(abs(gap-x) for x in exact) < 1e-4


@pytest.mark.parametrize("version", BACKENDS)
def test_polarized_ground_state_of_a_lossy_chain(version):
    """At fixed Nf the ferromagnet is one product state of its S^z block,
    which a random start seldom holds."""
    n = 5
    def chain():
        fc = fermionchain.Spinful_Fermionic_Chain_Native(n,
                itensor_version=version)
        fc.maxm, fc.nsweeps = 16, 12
        h = 0
        for i in range(n-1):
            for c, cd in ((fc.Cup, fc.Cdagup), (fc.Cdn, fc.Cdagdn)):
                h = h - 0.3*(np.exp(0.2)*cd[i]*c[i+1]
                             + np.exp(-0.2)*cd[i+1]*c[i])
            h = h - 0.5*(fc.Nup[i]-fc.Ndn[i])*(fc.Nup[i+1]-fc.Ndn[i+1])
        for i in range(n):
            h = h + 6.*fc.Nup[i]*fc.Ndn[i] - 0.05*(fc.Nup[i]-fc.Ndn[i])
            h = h - 0.05j*i*(fc.Nup[i]+fc.Ndn[i])
        fc.set_conserved_sector(Nf=n)
        fc.set_hamiltonian(h)
        return fc
    # one electron per orbital, all up: no hopping is left
    exact = -0.5*(n-1) - 0.05*n - 0.05j*sum(range(n))
    for seed in range(2):
        np.random.seed(seed)
        assert complex(chain().gs_energy()) == pytest.approx(exact, abs=1e-5)


def test_sector_poles_after_a_change_of_mpomaxm():
    """One fermion with random hoppings: the pole is at minus its lowest
    level. The sectors were kept with the truncated H of mpomaxm=5."""
    from dmrgpy.sectordc import sector_poles
    n, site = 8, 3
    rng = np.random.default_rng(3)
    h = rng.normal(size=(n, n))
    h = (h + h.T)/2
    w, v = np.linalg.eigh(h)
    np.random.seed(1)
    fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
    fc.maxm, fc.nsweeps, fc.mpomaxm = 5, 12, 5
    fc.set_hamiltonian(sum(float(h[i, j])*fc.Cdag[i]*fc.C[j]
                           for i in range(n) for j in range(n)))

    def pole():
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            e, a, _ = sector_poles(fc, name=(fc.Cdag[site], fc.C[site]),
                                   sector={"Nf": 1}, nex=1)
        return [float(np.real(e[0])), float(np.real(a[0]))]
    assert abs(pole()[0] + w[0]) > 1e-2
    fc.mpomaxm = 5000
    assert pole() == pytest.approx([-w[0], v[site, 0]**2], abs=1e-4)


@pytest.mark.parametrize("version", BACKENDS)
def test_nh_kpm_of_bosons_in_a_sector(version):
    """E_max bounds H inside the sector only. Each truncation puts a little
    weight into the sectors with more bosons, where H is larger."""
    from dmrgpy import bosonchain
    n, es, delta = 3, np.array([0.4, 1.5]), 0.3
    def curve(mode):
        bc = bosonchain.Bosonic_Chain(n, maxnb=[3]*n, itensor_version=version)
        bc.maxm, bc.nsweeps = 30, 12
        h = 0
        for i in range(n-1):
            h = h + 0.7*np.exp(0.2)*bc.Adag[i]*bc.A[i+1]
            h = h + 0.7*np.exp(-0.2)*bc.Adag[i+1]*bc.A[i]
        for i in range(n):
            h = h + 1.2*bc.N[i]*bc.N[i] + (0.3*i - 0.1j*i)*bc.N[i]
        bc.set_conserved_sector(Nb=2)
        bc.set_hamiltonian(h)
        return np.asarray(bc.get_dynamical_correlator(submode="KPM",
            name=(bc.N[0], bc.N[0]), es=es, delta=delta, E_max=8., n=40,
            mode=mode)[1])
    ed = curve("ED")
    assert np.max(np.abs(curve("DMRG")-ed)) < 1e-3*np.max(np.abs(ed))


# ------------------------------------- non-Hermitian generalized eigenvalue

@pytest.mark.parametrize("version", BACKENDS)
def test_lowest_generalized_eigenvalue_of_a_lossy_chain(version):
    """H x = lambda A x with A = 1 + N/2, against the dense pencil. The metric
    moves the charge sectors against each other as lambda changes, and no
    sweep leaves the sector that the first lambda chose: "python" ended in a
    higher one in 6 of 12 such chains."""
    for seed in (2, 4, 6, 10):
        rng = np.random.RandomState(seed)
        fc = fermionchain.Fermionic_Chain(4, itensor_version=version)
        h = 0
        for i in range(3):
            h = h + rng.random()*(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i])
            h = h + rng.random()*(fc.N[i]-0.5)*(fc.N[i+1]-0.5)
        for i in range(4):
            h = h + 0.3j*(-1)**i*fc.N[i]
        a = 1 + 0.5*sum(fc.N)
        fc.maxm, fc.nsweeps = 20, 20
        fc.set_hamiltonian(h)
        ed = fc.get_ED_obj()
        w = scipy.linalg.eigvals(ed.MO2matrix(h).toarray(),
                                 ed.MO2matrix(a).toarray())
        lam = complex(fc.gs_energy_generalized(a))
        assert lam.real == pytest.approx(np.min(w.real), abs=1e-6), seed
        assert np.min(np.abs(w-lam)) < 1e-6, seed
