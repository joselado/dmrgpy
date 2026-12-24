"""Regressions of the bug hunt of the evening of 2026-12-24."""
import warnings

import numpy as np
import pytest

from dmrgpy import (cppext, fermionchain, functionfit, gap, infinitechain,
                    nrgspectral, spinchain, timedependent)
from dmrgpy.padetk import bruteforcepade

BACKENDS = ["python", 3]


def _skip(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the v3 extension")


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("route", ["set_gs", "sector"])
def test_a_state_not_read_yet_is_a_start_for_a_new_hamiltonian(version, route):
    """set_hamiltonian(H2, restart=False) after a state that no read took:
    the next energy is the ground state energy of H2, not <x|H2|x>"""
    _skip(version)
    n = 4
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h1 = sum(sc.SS(i, i+1) for i in range(n-1))
    h2 = sum(sc.Sx[i]*sc.Sx[i+1] for i in range(n-1)) + sum(
        (0.3 + 0.2*i)*sc.Sz[i] + 0.4*sc.Sx[i] for i in range(n))
    if route == "sector":
        sc.set_conserved_sector(Sz=2) # 2Sz
        sc.set_hamiltonian(h1)
        sc.gs_energy()
        sc.promote_to_dense()
    else:
        sc.set_hamiltonian(h1)
        sc.set_gs(sc.random_state())
    sc.set_hamiltonian(h2, restart=False)
    ref = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    ref.set_hamiltonian(h2)
    assert sc.gs_energy() == pytest.approx(ref.gs_energy(mode="ED"), abs=1e-6)
    assert sc.vev(sc.Sx[2]).real == pytest.approx(
        ref.vev(ref.Sx[2], mode="ED").real, abs=1e-5)


def test_static_correlators_read_the_same_sites_on_both_solvers():
    """A negative site counts from the end, and one past the end is refused:
    ED gave 0 for it"""
    fc = fermionchain.Fermionic_Chain(4, itensor_version="python")
    h = sum(fc.Cdag[i]*fc.C[i+1] + 0.4*fc.C[i]*fc.C[i+1] for i in range(3))
    fc.set_hamiltonian(h + h.get_dagger() + 0.3*fc.N[0])
    for name in ("cdc", "cc"):
        ed, neg, mps = [fc.get_correlator_spinless(pairs=p, name=name, mode=m)
                        for p, m in (([(3, 2)], "ED"), ([(-1, 2)], "ED"),
                                     ([(-1, 2)], "DMRG"))]
        assert abs(ed[0]) > 1e-3
        assert neg[0] == pytest.approx(ed[0], abs=1e-10)
        assert mps[0] == pytest.approx(ed[0], abs=1e-6)
    with pytest.raises(IndexError):
        fc.get_correlator_spinless(pairs=[(4, 2)], name="cdc", mode="ED")


def test_ed_refuses_a_mode_past_the_end():
    fc, big = [fermionchain.Fermionic_Chain(k, itensor_version="python")
               for k in (4, 6)]
    h = sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i] for i in range(3))
    fc.set_hamiltonian(h)
    with pytest.raises(IndexError):
        fc.vev(big.N[5], mode="ED")


def test_fit_of_a_function_with_a_large_minimum():
    x = functionfit.fit(lambda p: 1e9 + np.sum((p - 2.0)**2)*1e6, np.zeros(2),
                        ntries=2)
    assert x == pytest.approx(np.full(2, 2.0), abs=1e-3)


@pytest.mark.parametrize("version", BACKENDS)
def test_sector_spectrum_of_a_promoted_chain(version):
    """After promote_to_dense() the chain holds the state of its sector, and
    submode="SECTOR" measures that state, not the global ground state"""
    _skip(version)
    n, es, delta = 5, np.linspace(-6, 6, 61), 0.2
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
            + 0.7*fc.N[i]*fc.N[i+1] for i in range(n-1))
    fc.set_hamiltonian(h - 1.2*sum((1 + 0.2*i)*fc.N[i] for i in range(n)))
    pair = (fc.C[1], fc.Cdag[1])
    fc.set_conserved_sector(Nf=2)
    fc.gs_energy()
    fc.promote_to_dense()
    for _ in range(2): # before and after the state is read
        a, b = [fc.get_dynamical_correlator(name=pair, submode=s, es=es,
                                            delta=delta)[1]
                for s in ("SECTOR", "CVM")]
        assert np.max(np.abs(a - b)) < 1e-4
        assert fc.vev(sum(fc.N)).real == pytest.approx(2.0, abs=1e-8)
    fc.restart() # the global ground state again, with three particles
    a = fc.get_dynamical_correlator(name=pair, submode="SECTOR", es=es,
                                    delta=delta)[1]
    assert np.max(np.abs(a - b)) > 0.1


def test_a_state_set_on_an_ed_chain_is_measured():
    """set_initial_wf() of an ED state is that state, as set_gs() is"""
    n = 4
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python", mode="ED")
    neel = sum((-1)**i*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(-1.0*neel)
    x = sc.get_gs()
    sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(n-1)) + 0.1*sc.Sz[1])
    sc.set_initial_wf(x)
    assert sc.vev(sc.Sz[1]).real == pytest.approx(-0.5, abs=1e-8)
    sc.set_initial_wf_guess(x)
    assert abs(sc.vev(sc.Sz[1]).real) < 0.4


def _level(B, U=0.0, eps=0.0):
    a = np.array([[0., 1.], [0., 0.]])
    cu, cd = np.kron(a, np.eye(2)), np.kron(np.diag([1., -1.]), a)
    nu, nd = cu.T @ cu, cd.T @ cd
    H = 0.5*B*(nu - nd) + eps*(nu + nd) + U*nu @ nd
    E, F, ops = nrgspectral.dense_cluster_blocks(H, [cu], [cd], v=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning) # the flip average
        return nrgspectral.fermion_impurity_shell(E, F, ops=ops)


def test_didv_of_a_cluster_in_a_field_has_both_zeeman_lines():
    """The NRG dI/dV is the sum over spin, also when a field splits the
    level: a free level against its closed form, and A(B) = A(-B) with U.
    It was twice the spin-up line"""
    es, G = np.array([-0.1, 0.0, 0.1]), 0.03
    kw = dict(D=1.0, Lambda=4.0, nz=8, b=0.3, keep=300)

    def exact(B):
        L = G/np.pi*np.log(np.abs((es + 1)/(es - 1)))
        return sum(G/np.pi/((es - x - L)**2 + G*G) for x in (B/2, -B/2))

    A = nrgspectral.impurity_didv(es, _level(0.2), G, 1e-3, **kw)[1]
    assert list(A) == ["d_up"]
    assert A["d_up"] == pytest.approx(exact(0.2), rel=0.03)
    kw.update(nz=2, b=0.5)
    a, b = [nrgspectral.impurity_didv(es, _level(B, U=0.3, eps=-0.1), G,
                                      1e-3, **kw)[1]["d_up"]
            for B in (0.1, -0.1)]
    assert a == pytest.approx(b, rel=1e-6)


def test_sector_gap_of_a_density():
    """The gap to one particle more is the same for N and for N/L"""
    n = 12
    fc = fermionchain.Fermionic_Chain(n, itensor_version="python")
    h = sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i] for i in range(n-1))
    fc.set_hamiltonian(h - 0.2*sum(fc.N))
    e = 2*np.cos(np.pi*np.arange(1, n+1)/(n+1)) - 0.2 # free fermions
    for d in (1, -1):
        exact = np.min(e[e > 0]) if d == 1 else np.min(-e[e < 0])
        assert gap.sector_gap(fc, (1/n)*sum(fc.N), d=d/n, mode="ED") == (
            pytest.approx(exact, abs=1e-8))


def test_distribution_holds_the_largest_values_of_x():
    """P(x) of a polarized chain is one line at the largest value of X,
    which the default window of ED cut away for values from 9.5 to 10"""
    for n in (9, 10, 11):
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
        sc.set_hamiltonian(-1.0*sum(sc.Sz))
        for T in (0.0, 0.05)[:1 if n == 11 else 2]: # T>0 is dense
            x, y = sc.get_distribution(X=2*sum(sc.Sz), mode="ED", T=T)
            assert np.trapezoid(y.real, x) == pytest.approx(1.0, abs=1e-3)
            assert np.trapezoid(x*y.real, x) == pytest.approx(n, abs=0.02)


def test_continuation_of_a_function_of_few_poles():
    """The Pade fit through more points than the function needs"""
    w = np.linspace(-2, 2, 41) + 0.1j
    for poles in ([0.3], [-1.234], [-0.7, 0.7]):
        for n in (4, 10, 20):
            z = 1j*np.pi*0.1*(2*np.arange(n) + 1)
            g = lambda z: sum(1/(z - p) for p in poles)/len(poles)
            p = bruteforcepade.fit(z, g(z))
            assert np.max(np.abs(np.array([p(x) for x in w]) - g(w))) < 1e-6


@pytest.mark.parametrize("version", BACKENDS)
def test_spectrum_of_an_operator_that_annihilates_the_state(version):
    """Cdag on a full sector gives zero on every integrator; v3 aborted"""
    _skip(version)
    n, es = 4, np.linspace(-3, 3, 7)
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.set_hamiltonian(sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
                           for i in range(n-1)))
    fc.set_conserved_sector(Nf=n)
    pair, ops = (fc.C[1], fc.Cdag[1]), (fc.Cdag[1]*fc.C[2], fc.N[1])
    for method in ("TDVP", "TDVP_CBE", "TEBD", "MPO"):
        fc.tevol_method = method
        for kw in (dict(submode="TDZ"), dict(submode="TD", split=False)):
            y = fc.get_dynamical_correlator(name=pair, es=es, delta=0.5,
                                            **kw)[1]
            assert np.max(np.abs(y)) == 0.0
        c = timedependent.evolution_ABA(fc, A=ops[0], B=ops[1], nt=3,
                                        dt=0.1)[1]
        assert np.max(np.abs(c)) == 0.0


@pytest.mark.parametrize("version,method,submode", [
    (3, "TEBD", "TD"), ("python", "TEBD", "TD"), (3, "MPO", "TD"),
    (3, "MPO", "TDZ"), (3, "TEBD", "TDZ")])
def test_default_time_step_of_the_second_order_integrators(version, method,
                                                           submode):
    """The default dt keeps the error of TEBD and of the Taylor step small
    in any units of H: 2.8e-2 (TD) and 8.6e-2 (TDZ) of the peak before"""
    _skip(version)
    n, J = 6, 3.0
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.maxm = 20
    sc.set_hamiltonian(J*sum(sc.SS(i, i+1) for i in range(n-1)))
    kw = dict(name=(sc.Sz[0], sc.Sz[0]), delta=0.1*J,
              es=np.linspace(-0.5*J, 3*J, 101))
    ref = sc.get_dynamical_correlator(mode="ED", submode="ED", **kw)[1]
    sc.tevol_method = method
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        y = sc.get_dynamical_correlator(submode=submode, **kw)[1]
    assert np.max(np.abs(y - ref)) < 1e-2*np.max(np.abs(ref))


@pytest.mark.parametrize("version", ["ED"] + BACKENDS)
def test_kpm_of_a_space_with_one_energy_level(version):
    """One line of the full weight and of width delta at zero energy, in a
    polarized sector and in a full band: 0 on ED and NaN on v3 before"""
    _skip(version)
    mode = "ED" if version == "ED" else "DMRG"
    v = "python" if version == "ED" else version
    delta, es = 0.05, np.linspace(-3, 3, 3001)
    sc = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=v)
    sc.set_hamiltonian(sum(sc.SS(i, i+1) for i in range(3)))
    sc.set_conserved_sector(Sz=4)
    fc = fermionchain.Fermionic_Chain(4, itensor_version=v)
    fc.set_hamiltonian(sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
                           for i in range(3)))
    fc.set_conserved_sector(Nf=4)
    for c, A, weight in ((sc, sc.Sz[0], 0.25), (fc, fc.N[0], 1.0)):
        y = c.get_dynamical_correlator(name=(A, A), mode=mode, submode="KPM",
                                       es=es, delta=delta)[1].real
        assert np.sum(y)*(es[1]-es[0]) == pytest.approx(weight, rel=1e-2)
        above = es[y > np.max(y)/2]
        assert above[-1] - above[0] == pytest.approx(2*delta, rel=0.1)
        assert abs(es[np.argmax(y)]) < 0.1*delta


@pytest.mark.parametrize("version,solves", [(3, 150), ("python", 60)])
def test_vumps_does_not_end_in_the_false_vacuum(version, solves):
    """An Ising chain in a small longitudinal field at maxm=4: 5% of the
    solves gave the state against the field, at -1.044261 per site"""
    _skip(version)
    for _ in range(solves):
        ic = infinitechain.Infinite_Spin_Chain(["1/2"],
                                               itensor_version=version)
        ic.maxm = 4
        ic.set_hamiltonian(-4*ic.SxC[0]*ic.SxR[0] - ic.SzC[0]
                           - 0.04*ic.SxC[0])
        # a ring of 14 sites
        assert ic.gs_energy() == pytest.approx(-1.082848, abs=1e-5)
