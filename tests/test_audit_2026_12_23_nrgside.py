"""Regressions of the 2026-12-23 hunt in the NRG routes next to the engine:
the thermal continuum of a gapped bath, the charge rotation and the
certificates of a Josephson junction, the thermodynamics of kondo_nrg on
spin multiplets, the length of a Wilson chain, the current of a
superconducting tip, and the record a DMRG head reads."""

import warnings

import numpy as np
import pytest

from dmrgpy import nrgmps, nrgpairing, nrgthermo, wilsonchain, ysr
from test_nrg_junction import junction_shell, physical_ed

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


# the T > 0 dI/dV of a gapped bath

@pytest.mark.filterwarnings("ignore::RuntimeWarning")
@pytest.mark.parametrize("es,T", [(np.linspace(-0.02, 0.02, 5), 1e-3),
                                  (np.linspace(-0.3, 0.3, 20), 1e-4)],
                         ids=["zoom", "coarse"])
def test_a_bias_grid_inside_the_gap_reads_the_same_curve(es, T):
    """Every bias of the thermal dI/dV is an integral of its own, so a grid
    whose biases near the gap end more than 40 T below its edge gives the
    numbers of the same biases in a grid that holds the edge too."""
    Delta = 0.1

    def curve(e):
        return np.asarray(nrgpairing.pairing_spectrum(
            e, ns=1, JK=0.3, Delta=Delta, T=T, keep=60, nz=1,
            keep_check=False)[1])
    ref = curve(np.concatenate([es, [Delta]]))[:len(es)]
    assert np.max(np.abs(curve(es) - ref)) < 1e-10*np.max(np.abs(ref))


# the junction of a particle-hole symmetric cluster

U = 0.5
LEVEL = dict(e=[-U/2], hop={}, U=[U])
DIMER = dict(e=[-U/2, -U/2], hop={(0, 1): 0.3}, U=[U, U])
ONE, TWO = [1.0, 0.0], [0.0, 1.0]
G = (0.05, 0.03)


@pytest.mark.parametrize("model,vs,signs", [
    (LEVEL, [[1.0], [1.0]], [1, 1]), (DIMER, [ONE, TWO], [1, -1]),
    (DIMER, [ONE, ONE], [1, 1]),
    (dict(LEVEL, e=[-0.2]), [[1.0], [1.0]], None), # off its symmetric point
    # one orbital on both sublattices has no sign
    (DIMER, [[1.0, 1.0], ONE], None)])
def test_the_charge_rotation_is_found_where_it_exists(model, vs, signs):
    """The signs of the staggered charge rotation of a cluster: equal for
    two leads on one sublattice, opposite on two, none without the
    particle-hole symmetry."""
    got = nrgpairing._charge_signs(junction_shell(model, vs, {"d": 0}), 1.0)
    assert got is None if signs is None else np.array_equal(got, signs)


@pytest.mark.parametrize("model,vs,L,T", [
    (LEVEL, [[1.0], [1.0]], 2, 0.0), (LEVEL, [[1.0], [1.0]], 2, 0.03),
    (DIMER, [ONE, TWO], 1, 0.0)], ids=["level-T0", "level-T", "dimer-T0"])
def test_the_rotated_junction_is_the_physical_ed(model, vs, L, T):
    """Untruncated, the current of every lead and the ground energy of
    josephson_current at a phase are those of the dense model with its
    complex pairings (the current as dF/dphi, a central difference)."""
    st = junction_shell(model, vs, {"d": 0})
    kw = dict(n=L, D=1.0, keep=None, T=T, stop_gap=1e-9)
    Dl = [0.1*np.exp(0.4j), 0.07*np.exp(1.3j)]
    _, _, out = nrgpairing.josephson_current(
        st, Dl, G, [1.3], nz=1, keep_check=False, info=True, **kw)
    _, _, info = nrgpairing.junction_poles(st, Dl, G, check=False, **kw)
    chains, tD = info["chains"], info["leads"]["tD"]

    def free_energy(c, h):
        D2 = list(Dl)
        D2[c] = D2[c]*np.exp(1j*h)
        return physical_ed(model, vs, chains, tD, D2, None, T)
    if T == 0.0:
        assert out["E_gs"][0, 0] == pytest.approx(free_energy(0, 0.0),
                                                  abs=1e-11)
    for c in (0, 1):
        dF = (free_energy(c, 1e-4) - free_energy(c, -1e-4))/2e-4
        assert out["current"][0, c] == pytest.approx(dF, abs=1e-7)
    assert abs(out["current"][0, 0]) > 1e-6 # the phase is not dropped


@pytest.mark.parametrize("model,vs", [(LEVEL, [[1.0], [1.0]]),
                                      (DIMER, [ONE, TWO])],
                         ids=["level", "dimer"])
def test_the_rotated_junction_is_the_complex_pass(model, vs, monkeypatch):
    """On truncated chains the rotated real pass keeps the states of the
    complex one: the same currents, ground energy and parity."""
    st = junction_shell(model, vs, {"d": 0})
    starts, build = [], nrgpairing._junction_start

    def spy(*args, **kwargs):
        starts.append(build(*args, **kwargs))
        return starts[-1]
    monkeypatch.setattr(nrgpairing, "_junction_start", spy)

    def run():
        """The run, and whether its pass is complex."""
        out = nrgpairing.josephson_current(
            st, (0.1, 0.1), G, [1.3], nz=1, D=1.0, keep=80, z=0.3,
            keep_check=False, info=True)[2]
        return out, any(np.iscomplexobj(M) for M in
                        starts[-1].F[1].values())
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        real, c1 = run()
        monkeypatch.setattr(nrgpairing, "_charge_signs", lambda *a: None)
        cplx, c2 = run()
    assert c2 and not c1 # two different passes are compared
    assert np.max(np.abs(cplx["current"])) > 1e-5
    assert np.max(np.abs(real["current"] - cplx["current"])) < 1e-11
    assert np.max(np.abs(real["E_gs"] - cplx["E_gs"])) < 1e-11
    assert np.array_equal(real["parity"], cplx["parity"])


@pytest.mark.parametrize("e", [-U/2, -0.2], ids=["symmetric", "asymmetric"])
def test_a_current_that_vanishes_is_converged(e):
    """The exact current is zero at the phases 0 and pi and for a phase
    common to both leads: an exact run passes its checks there."""
    st = junction_shell(dict(LEVEL, e=[e]), [[1.0], [1.0]], {"d": 0})
    for Dl, phases in (((0.1, 0.1), [0.0, np.pi]),
                       ((0.1*np.exp(0.9j), 0.07*np.exp(0.9j)), [0.9])):
        _, I, out = nrgpairing.josephson_current(
            st, Dl, G, phases, nz=1, n=2, D=1.0, keep=None, info=True)
        assert np.max(np.abs(I)) < 1e-12
        assert out["converged"] and out["current_sum"] == 0.0


def test_a_truncated_current_still_fails_its_check():
    """At a phase of 1.3 and keep 30 the current moves with keep, and the
    check says so."""
    st = junction_shell(LEVEL, [[1.0], [1.0]], {"d": 0})
    with pytest.warns(RuntimeWarning, match="raise keep"):
        _, _, out = nrgpairing.josephson_current(
            st, (0.1, 0.1), G, [1.3], nz=1, D=1.0, keep=30, info=True)
    assert not out["converged"]


# kondo_nrg at B = 0

@pytest.mark.parametrize("J,z,mesh", [(0.3, 0.0, "mean"), (0.3, 0.4, "zp")])
def test_the_multiplet_pass_is_the_abelian_one(J, z, mesh):
    """Every shell of a truncated chain: the ground energy, the number of
    kept states, the partition function, <(S^z_tot)^2> and the spectrum of
    the pass on (Q, 2S) are those of the pass on (Q, 2 S^z_tot)."""
    eps, t = wilsonchain.wilson_chain(14, Lambda=4.0, z=z, mesh=mesh)
    ab = nrgthermo._abelian_shells(eps, t, J, 0.0, 200, 2.0*t[0])
    su = nrgthermo._multiplet_shells(eps, t, J, 200, 2.0*t[0])
    count = 0
    for a, s in zip(ab, su):
        count += 1
        assert s[0] == pytest.approx(a[0], rel=1e-14)
        assert s[1] == pytest.approx(a[1], abs=1e-11)
        assert s[3] == a[3]
        for k in (0, 2): # Z and the sum of (S^z_tot)^2
            x, y = (sum(b[k]*np.sum(np.exp(-0.75*b[3]/a[0])) for b in r[2])
                    for r in (a, s))
            assert y == pytest.approx(x, rel=1e-10)
        ea, es = a[4]()[0], s[4]()[0]
        assert np.allclose(np.sort(es), np.sort(ea), rtol=0, atol=1e-11)
    assert count == 14


# the length of a Wilson chain

def test_a_star_of_m_levels_has_a_chain_of_m_sites():
    """A band with a hard gap has a finite number of levels on the
    logarithmic mesh. The chain of that many sites has exactly the levels
    of the star, and a longer one does not exist."""
    L = 2.0

    def dos(e):
        return 1.0 if abs(e) > L**-4 else 0.0
    xi, _ = wilsonchain.star_levels(Lambda=L, dos=dos, nint=30)
    n = len(xi)
    eps, t = wilsonchain.wilson_chain(n, Lambda=L, dos=dos, nint=30)
    lev = np.linalg.eigvalsh(np.diag(eps) + np.diag(t, 1) + np.diag(t, -1))
    assert np.allclose(lev, np.sort(xi), rtol=0, atol=1e-12)
    with pytest.raises(ValueError):
        wilsonchain.wilson_chain(n + 1, Lambda=L, dos=dos, nint=30)


# the current of a superconducting tip

def ysr_lines(w, delta=0.01):
    return sum(wt*delta/np.pi/((w - e)**2 + delta**2)
               for e, wt in ((0.095, 0.2), (-0.095, 1.0)))


def tip_current(V, Dt, gamma):
    """int_0^V du rho_tip(u) A(V - u) (odd in V for the sign): with
    u = Dt cosh(x) at gamma = 0, which removes the edge, and on a fine
    midpoint mesh at gamma > 0, where rho_tip is smooth."""
    s, v, n = np.sign(V), abs(V), 40000
    if gamma == 0.0:
        if v <= Dt:
            return 0.0
        h = np.arccosh(v/Dt)/n
        u = Dt*np.cosh(h*(np.arange(n) + 0.5))
        return s*h*np.sum(u*ysr_lines(V - s*u))
    u = v*(np.arange(n) + 0.5)/n
    return s*v/n*np.sum(ysr.bcs_dos(u, Dt, gamma)*ysr_lines(V - s*u))


@pytest.mark.parametrize("Dt,gamma,m,tol", [
    (0.1, 0.0, 2, 2e-2), (0.1024, 0.0, 2, 2e-2), (0.1, 0.0, 8, 1e-3),
    (0.1024, 2e-3, 8, 1e-3)])
def test_tip_convolution_is_the_integral_over_the_bcs_edge(Dt, gamma, m, tol):
    """Two YSR lines of half width delta on a grid dw = delta/m, at biases
    on the grid and between its points, for a tip gap on and off the grid:
    the exact current, differenced over dw as documented."""
    dw = 0.01/m
    es = dw*np.arange(-60*m, 60*m + 1)
    Vs = np.concatenate([es[np.abs(es) < 0.4][::m],
                         es[np.abs(es) < 0.4][::m] + 0.5*dw,
                         [0.31*dw, 0.1947, -0.2013]])
    _, got = ysr.tip_convolution(es, ysr_lines(es), Dt, gamma=gamma, Vs=Vs)
    ref = np.array([(tip_current(V + 0.5*dw, Dt, gamma)
                     - tip_current(V - 0.5*dw, Dt, gamma))/dw for V in Vs])
    assert np.max(np.abs(got - ref)) < tol*np.max(np.abs(ref))


def test_a_flat_sample_gives_the_density_of_the_tip():
    """A = 1: the mean over dw of the BCS density, whose integral is
    sqrt(V^2 - Dt^2), also when the edge falls inside the step."""
    es = np.linspace(-1.0, 1.0, 201)
    dw, Dt = es[1] - es[0], 0.303
    Vs = np.array([-0.5, -0.31, -0.30, -0.2, 0.2, 0.30, 0.31, 0.5, 0.3071])

    def F(v):
        return np.sign(v)*np.sqrt(np.maximum(v*v - Dt*Dt, 0.0))
    _, got = ysr.tip_convolution(es, np.ones(len(es)), Dt, Vs=Vs)
    assert np.allclose(got, (F(Vs + dw/2) - F(Vs - dw/2))/dw, rtol=1e-8,
                       atol=1e-9)


# the record behind the tail of a DMRG head

def test_a_dmrg_head_refuses_a_hamiltonian_its_tail_does_not_know():
    """The field and the Wilson chain of the tail are those the builder
    recorded, so a chain with a field added by hand is refused, and the
    same H set again is taken."""
    fc = ysr.spin_chain_on_metal(1, 4, JK=0.4, Lambda=4.0,
                                 itensor_version="python")
    h = fc.hamiltonian
    fc.set_hamiltonian(h + 0.05*fc.Sz[0])
    with pytest.raises(ValueError, match="set_hamiltonian"):
        nrgmps.head_tail_poles(fc, m=2, keep=60, task=False, n_tail=12)
    with pytest.raises(ValueError, match="set_hamiltonian"):
        ysr.get_stm_spectrum(fc, np.array([0.01]), submode="NRG", nz=1)
    fc.set_hamiltonian(1.0*h)
    fc.maxm, fc.nsweeps = 40, 10
    r = nrgmps.head_tail_poles(fc, m=2, keep=60, task=False, n_tail=12)
    assert 0.0 < np.sum(r.weight) <= r.sum_rule*(1.0 + 1e-8)
