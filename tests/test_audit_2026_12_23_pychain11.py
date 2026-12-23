"""Speed of the "python" backend, each new route against the one it replaces
or against ED: the start of a sector solve compressed by charge blocks, the
dense route of a sector in float64, and METTS samples in float64 with one set
of right environments per step."""
import numpy as np
import pytest

from dmrgpy import fermionchain, groundstate, spinchain, ysr
from dmrgpy.pyitensor import backend as bk
from dmrgpy.pyitensor import chain as pch
from dmrgpy.pyitensor import metts, tdvp
from dmrgpy.pyitensor import sector as sectortk
from dmrgpy.pyitensor.mpsalgebra import inner, real_copy, sum_many


def _hubbard(n, phase=0.0, U=3.0):
    """Hubbard chain with first and second neighbor hopping; the phase of
    the second one is not a gauge"""
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n,
                                                     itensor_version="python")
    h = 0
    for c, cd in ((fc.Cup, fc.Cdagup), (fc.Cdn, fc.Cdagdn)):
        for i in range(n-1):
            h = h + cd[i]*c[i+1]
        for i in range(n-2):
            h = h + 0.4*np.exp(1j*phase)*cd[i]*c[i+2]
    h = h + h.get_dagger()
    h = h + sum(U*fc.Nup[i]*fc.Ndn[i] + 0.2*i*(fc.Nup[i] + fc.Ndn[i])
                for i in range(n))
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 40, 14
    return fc


def _heisenberg(n, const=0.0, dm=0.0):
    sc = spinchain.Spin_Chain(["1/2"]*n, itensor_version="python")
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
        h = h + (1.0 + 0.1*i)*sc.Sz[i]*sc.Sz[i+1]
        if dm:
            h = h + dm*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
    h = h + sum(0.3*sc.Sx[i] for i in range(n))
    if const:
        h = h + const
    sc.set_hamiltonian(h)
    return sc


# ------------------------------------------------- the start of a sector solve

def _direct_sum_start(sites, sector, m, seed, real):
    """The same draws added as product states and cut by dense SVD sweeps"""
    plans = []
    for p in sectortk.sector_state_arrangements(sites, sector, 4*m+8,
                                                seed=seed):
        if p not in plans:
            plans.append(p)
    rng = np.random.RandomState(9876+seed)
    states = [sectortk.sector_product_mps(sites, p)
              * (rng.randn() if real else complex(rng.randn(), rng.randn()))
              for p in plans]
    psi = states[0] if len(states) == 1 else sum_many(
        states, maxdim=m, method="exact")
    psi.normalize()
    return psi


def _spins(n):
    sc = spinchain.Spin_Chain(["1/2"]*n, itensor_version="python")
    sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(n-1)))
    return sc


@pytest.mark.parametrize("make,sector,m", [
    (lambda: _spins(12), {"Sz": 0}, 7),
    (lambda: _spins(6), {"Sz": 2}, 40),    # more draws than basis states
    (lambda: _spins(5), {"Sz": 5}, 4),     # one basis state
    (lambda: _hubbard(7), {"Nf": 6, "Sz": 2}, 9),
    (lambda: _hubbard(6), {"Nf": 6}, 9),
], ids=["spins", "full space", "polarized", "hubbard Nf Sz", "hubbard Nf"])
@pytest.mark.parametrize("real", [True, False], ids=["real", "complex"])
def test_the_start_of_a_sector_is_the_truncated_sum(make, sector, m, real):
    c = make()
    c.set_conserved_sector(**sector)
    s = c._session
    for seed in (3, 4):
        psi = sectortk.sector_mps(s.sites, s.sector, m, seed=seed, real=real)
        ref = _direct_sum_start(s.sites, s.sector, m, seed, real)
        assert complex(inner(psi, psi)) == pytest.approx(1.0, abs=1e-12)
        assert complex(inner(ref, psi)) == pytest.approx(1.0, abs=1e-10)
        assert s._grading().is_graded(psi)


def test_the_start_of_a_sector_with_padded_bonds():
    c = _spins(8)
    c.set_conserved_sector(Sz=0)
    s = c._session
    psi = sectortk.sector_mps(s.sites, s.sector, 5, seed=3)
    try:
        bk.set_pad_bonds(12)
        padded = sectortk.sector_mps(s.sites, s.sector, 5, seed=3)
    finally:
        bk.set_pad_bonds(None)
    assert complex(inner(psi, padded)) == pytest.approx(1.0, abs=1e-12)


# ------------------------------------------------ the dense route of a sector

def _is_real(psi):
    with bk.real_arithmetic():
        return real_copy(psi) is not None


@pytest.mark.parametrize("phase", [0.0, 0.7], ids=["real", "complex"])
def test_levels_of_a_sector_with_a_free_charge(phase):
    """Hubbard chain at fixed Nf: S^z is conserved and not fixed, so the
    ground state takes the dense route with the charge penalty"""
    ref = _hubbard(4, phase)
    ref.set_conserved_sector(Nf=4)
    ed = np.sort(np.real(ref.get_excited(n=3, mode="ED")))
    for seed in (1, 2):
        np.random.seed(seed)
        fc = _hubbard(4, phase)
        fc.set_conserved_sector(Nf=4)
        assert fc.gs_energy() == pytest.approx(ed[0], abs=1e-8)
        assert _is_real(fc._session.wf0) == (phase == 0.0)
        assert np.sort(np.real(fc.get_excited(n=3))) == pytest.approx(
            ed, abs=1e-6)


def test_kondo_chain_over_several_starts():
    """The occupation of the impurity is conserved and not fixed"""
    def make():
        fc = ysr.kondo_chain(4, J=0.6, Delta=0.1, itensor_version="python")
        fc.maxm, fc.nsweeps = 60, 15
        fc.set_conserved_sector(Sz=0)
        return fc
    ed = make().gs_energy(mode="ED")
    for seed in range(6):
        np.random.seed(seed)
        assert make().gs_energy() == pytest.approx(ed, abs=1e-8), seed


# ---------------------------------------------------------------------- METTS

def _plain_evolution(psi, H, beta_half, nsteps, cutoff, maxdim):
    """exp(-beta_half H)|psi>, normalized, every environment built again and
    every norm from the whole chain"""
    dt = -1j*beta_half/nsteps
    for _ in range(nsteps):
        e = complex(inner(psi, H, psi)).real/complex(inner(psi, psi)).real
        psi = tdvp.tdvp_step(psi, H, dt, cutoff=cutoff, maxdim=maxdim,
                             niter=30, shift=e if abs(dt*e) > 1.0 else 0.0)
        psi.normalize()
    return psi


@pytest.mark.parametrize("const", [0.0, 300.0])
def test_a_metts_sample_equals_the_plain_evolution(const):
    """Also with a constant in H, which the shift of each step removes"""
    vectors = [[np.cos(0.3*i), np.sin(0.3*i)*np.exp(0.5j*i)]
               for i in range(1, 9)]
    out = []
    for c in (0.0, const):
        sc = _heisenberg(8, const=c)
        groundstate.send_hamiltonian(sc)
        s = sc._session
        start = metts.product_state(s.sites, vectors)
        if not out:
            sites = s.sites
            out.append(_plain_evolution(start.copy(), s.H, 1.0, 20, 1e-12,
                                        32))
        new = metts.imaginary_time_evolve(start, s.H, 1.0, 20, 1e-12, 32)
        assert complex(inner(new, new)) == pytest.approx(1.0, abs=1e-10)
        out.append(sectortk.promote_chain(new, sites))
    for new in out[1:]:
        assert abs(complex(inner(out[0], new))) == pytest.approx(1.0, abs=1e-8)


@pytest.mark.parametrize("dm,basis,real", [
    (0.0, ("Sz", "Sx"), True),
    (0.0, ("Sz", "Sy"), False),
    (0.3, ("Sz", "Sx"), False),
], ids=["real", "Sy collapse", "complex H"])
def test_metts_in_real_arithmetic_gives_the_same_samples(dm, basis, real,
                                                         monkeypatch):
    taken = []
    choose = metts._real_hamiltonian

    def spy(*args):
        taken.append(choose(*args))
        return taken[-1]
    monkeypatch.setattr(metts, "_real_hamiltonian", spy)
    sc = _heisenberg(6, dm=dm)
    ops = [sc.hamiltonian, sc.Sz[0]*sc.Sz[1], sc.Sx[2], sc.Sy[3]*sc.Sy[5]]
    out = []
    for flag in (True, False):
        monkeypatch.setattr(pch, "REAL_ARITHMETIC", flag)
        got = sc.metts_vev(ops, T=0.6, nsamples=4, nwarmup=1, seed=5,
                           basis_ops=basis, itime="tdvp")
        out.append(np.array([complex(g[0]) for g in got]))
    assert out[0] == pytest.approx(out[1], abs=1e-8)
    assert [t is not None for t in taken] == [real, False]
