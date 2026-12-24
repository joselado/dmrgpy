"""Regressions of the review of 2026-12-24: small parts of a state that a
faster route dropped, and calls that gave no answer."""
import warnings

import numpy as np
import pytest

from dmrgpy import bosonchain, cppext, fermionchain, infinitechain, spinchain
from dmrgpy import timedependent
from dmrgpy.lindblad import Lindblad_Chain
from dmrgpy.pyitensor import qntdvp

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="needs the v3 extension"))]


def _heisenberg(n, version="python", field=0.0):
    c = spinchain.Spin_Chain(["1/2"]*n, itensor_version=version)
    c.set_hamiltonian(sum(c.SS(i, i+1) for i in range(n-1))
                      + sum(field*(-1)**i*c.Sz[i] for i in range(n)))
    c.maxm = 40
    return c


@pytest.mark.parametrize("version", BACKENDS)
def test_sum_of_states_of_two_sectors(version):
    """The sketch projected the sum on one sector and lost the other part"""
    b = _heisenberg(6, version)
    b.set_conserved_sector(Sz=2)
    b = b.get_gs()
    c = _heisenberg(6, version)
    c.set_conserved_sector(Sz=0)
    a = c.get_gs()
    x = c.mps_sum([a, a, a, b], [.5, .3, .2, .05]).contract()
    assert x.dot(x).real == pytest.approx(1.0025, abs=1e-8)
    assert abs(b.dot(x)) == pytest.approx(0.05, abs=1e-8)


def test_returned_state_keeps_a_small_part(monkeypatch):
    """<Sy> after a weak kick is linear in the part of another charge"""
    out = []
    for blocks in (False, "always"):
        monkeypatch.setattr(qntdvp, "ENABLED", blocks)
        c = _heisenberg(8, field=0.4)
        gs = c.get_gs()
        wf = timedependent.evolve_and_measure(
            c, operator=c.Sz[4], wf=gs + (-1e-5j)*(c.Sx[4]*gs), nt=6, dt=0.2,
            return_wf=True)[2]
        out.append(wf.dot(c.Sy[4]*wf).real/5e-6)
    assert abs(out[0]) > 0.05
    assert out[1] == pytest.approx(out[0], abs=1e-3)


def test_uniform_loss_brings_out_a_small_part(monkeypatch):
    """Under H - i N/2 the part with one particle less grows against the
    rest, so the block step may not drop it"""
    monkeypatch.setattr(qntdvp, "ENABLED", "always")

    def curve(mode):
        c = fermionchain.Fermionic_Chain(4, itensor_version="python")
        h = sum(-c.Cdag[i]*c.C[i+1] - c.Cdag[i+1]*c.C[i] for i in range(3))
        h = h - 1.1*sum(c.N)
        c.set_hamiltonian(h)
        gs = c.get_gs(mode=mode)
        wf = gs + 1e-5*(c.C[1]*gs)
        c.set_hamiltonian(h - 0.5j*sum(c.N))
        return np.real(timedependent.evolve_and_measure(
            c, mode=mode, operator=sum(c.N), wf=wf, nt=48, dt=0.4)[1])
    ed = curve("ED")
    assert ed[0] - ed[-1] > 1e-3
    assert np.max(np.abs(curve("DMRG") - ed)) < 0.1*(ed[0] - ed[-1])


@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_density_of_states_of_one_level(mode):
    c = fermionchain.Spinful_Fermionic_Chain(3, itensor_version="python")
    c.set_hamiltonian(sum(c.Nup[i]*c.Ndn[i] for i in range(3)) + 1.5)
    c.set_conserved_sector(Nf=0, Sz=0)
    x = np.linspace(-2, 5, 701)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        y = c.get_dos(es=x, delta=0.3, mode=mode)[1]
    assert np.trapezoid(y, x) == pytest.approx(1.0, abs=0.02)
    assert np.trapezoid(y*x, x) == pytest.approx(1.5, abs=0.02)


@pytest.mark.parametrize("sector,delta", [(-3, 0.1), (None, 0.6)])
def test_density_of_states_has_one_width_on_every_route(sector, delta):
    """The width of a level depends on the axis of the polynomials, so ED
    and DMRG take the same axis, in a sector and at a wide broadening."""
    sc = spinchain.Spin_Chain(["S=1/2"] * 5, itensor_version="python")
    h = sum((1. + .2 * i) * (sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1])
            + .7 * sc.Sz[i] * sc.Sz[i + 1] + .3 * i * sc.Sz[i]
            for i in range(4))
    sc.set_hamiltonian(h)
    if sector is not None:
        sc.set_conserved_sector(Sz=sector)
    es = np.linspace(-4., 4., 81)
    ed, mps = [sc.get_dos(es=es, delta=delta, mode=m)[1]
               for m in ("ED", "DMRG")]
    assert np.max(np.abs(ed - mps)) < 1e-6 * np.max(ed)



@pytest.mark.parametrize("version", BACKENDS)
def test_kpm_of_spinons_in_a_sector(version):
    c = fermionchain.Spinon_Chain(4, itensor_version=version)
    h = 0
    for i in range(3):
        t = c.Cdagup[i]*c.Cup[i+1] + c.Cdagdn[i]*c.Cdn[i+1]
        h = h - t - t.get_dagger() + 0.8*(
            c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + c.Sz[i]*c.Sz[i+1])
    c.set_hamiltonian(h + 6.*sum(c.Nup[i]*c.Ndn[i] for i in range(4)))
    c.maxm = 60
    c.set_conserved_sector(Nf=4, Sz=0)
    kw = dict(name=(c.Cdagdn[0]*c.Cup[0], c.Cdagup[1]*c.Cdn[1]), delta=0.3,
              es=np.linspace(-15, 40, 1101))
    y, z = (c.get_dynamical_correlator(mode=m, **kw)[1].real
            for m in ("DMRG", "ED"))
    dx = 0.05
    assert np.sum(y)*dx == pytest.approx(np.sum(z)*dx, abs=1e-3)
    assert np.sum(y*kw["es"])*dx == pytest.approx(np.sum(z*kw["es"])*dx,
                                                  abs=1e-2)


def test_seeded_lindbladian_of_spins_and_a_boson():
    c = bosonchain.SpinBoson_Chain(["1/2", "B", "1/2"], maxnb=[None, 3, None],
                                   itensor_version="python")
    t = (c.Adag[1]*(c.Sx[0] + 1j*c.Sy[0])
         + .7*c.Adag[1]*(c.Sx[2] + 1j*c.Sy[2]))
    c.set_hamiltonian(t + t.get_dagger() + .3*c.N[1])
    lc = Lindblad_Chain(c, [.8*c.N[1], .5*c.Sz[0]])
    obs = lc.get_spectrum(nk=20, start=([1, 0, 0], [0, 1, 0]))[2]
    # dephasing alone: the steady state is the identity of the sector of one
    # excitation, three states, one of them with the boson
    assert obs(c.N[1], 0).real == pytest.approx(1/3, abs=1e-3)


@pytest.mark.parametrize("version", BACKENDS)
def test_infinite_operator_with_a_bond_dimension_that_cuts(version):
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=version)
    ic.gs_method = "vumps"
    ic.maxm = 8
    ic.set_hamiltonian(-4*ic.SzC[0]*ic.SzR[0] - 2*ic.SxC[0] - 0.02*ic.SzC[0])
    ic.gs_energy()
    with pytest.raises(RuntimeError, match="larger maxdim"):
        ic.apply_operator(2*ic.SzC[0], maxdim=1)


def test_positional_arguments_of_a_spectral_function():
    """The fourth one is the number of states and not the temperature, also
    for an H that conserves no charge"""
    from dmrgpy import fermionchain
    c = fermionchain.Fermionic_Chain(4)
    h = sum(c.Cdag[i]*c.C[i+1] + 0.6*c.Cdag[i]*c.Cdag[i+1] for i in range(3))
    h = h + h.get_dagger()
    c.set_hamiltonian(h + 1.5*sum(c.N[i]*c.N[i+1] for i in range(3)))
    es = np.linspace(-4, 4, 41)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = c.get_spectral_function(1, 1, None, 20, 0.2, es, mode="ED")[1]
        b = c.get_spectral_function(1, delta=0.2, es=es, mode="ED")[1]
        hot = c.get_spectral_function(1, T=20, delta=0.2, es=es, mode="ED")[1]
    assert np.max(np.abs(a - b)) < 1e-10
    assert np.max(np.abs(a - hot)) > 1e-2


@pytest.mark.parametrize("version", ["python", 3])
def test_density_matrix_of_the_last_site(version):
    """Site -1 is the last one, as on ED; v3 stopped the process on it"""
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the v3 extension")
    c = spinchain.Spin_Chain(["1/2", "1", "1/2", "1"], itensor_version=version)
    c.set_hamiltonian(sum(c.SS(i, i+1) for i in range(3)) + 0.3*c.Sz[0]
                      + 0.2*c.Sx[2])
    ref = c.get_rdm(i=3, mode="ED")
    for i in (-1, 3):
        assert c.get_rdm(i=i) == pytest.approx(ref, abs=1e-6)
    with pytest.raises(IndexError):
        c.get_rdm(i=4)
