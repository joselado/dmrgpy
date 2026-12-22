"""Regressions of the 2026-12-23 hole hunt, the cluster route of
nrgclustermps and the STM routes of ysr:

1. at T > 0 near a Coulomb step the joined poles of the cluster route miss
   the lines of the charge states TASK does not read, and say so;
2. the certificates read the lines of a cluster above the band;
3. head_tail_poles(task=False) runs with its default join;
4. the TASK spectrum of a Kondo spin on a superconductor runs once the
   correlators that a symmetry makes equal;
5. the hopping that seeds the charge of the spins follows the units of H."""

import warnings

import numpy as np
import pytest

from dmrgpy import cppext, nrgclustermps, nrgspectral, wilsonchain, ysr
from dmrgpy.ysrtk import zaverage

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

D = 0.5
TIP = {"o0": 0}
KEY = "o0_up"


def level(eps, U):
    """One orbital of energy eps and repulsion U, as the hcluster of the
    cluster route."""
    def h(fc, pos):
        p = pos[0]
        return eps*(fc.Nup[p] + fc.Ndn[p]) + U*fc.Nup[p]*fc.Ndn[p]
    return h


def exact_shell(eps, U, Gamma, n, T):
    """The same level by the exact start shell of nrgspectral."""
    a, Z = np.array([[0., 1.], [0., 0.]]), np.diag([1., -1.])
    cu, cd = np.kron(a, np.eye(2)), np.kron(Z, a)
    nu, nd = cu.T @ cu, cd.T @ cd
    E, F, ops = nrgspectral.dense_cluster_blocks(
        eps*(nu + nd) + U*nu @ nd, [cu], [cd], v=[1.0], tips=TIP)
    st = nrgspectral.fermion_impurity_shell(E, F, ops)
    return nrgspectral.impurity_poles(st, Gamma, n=n, D=D, keep=150, T=T)


# ---------------------------------------------------------------------------
# 1. the weight of the joined poles
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("T,occupied", [(4e-3, True), (4e-5, False)])
def test_the_joined_weight_shows_the_lines_of_the_other_charge(T, occupied):
    """A level 0.004 above the Fermi level with Gamma = 1e-4 is occupied by
    0.2 per spin at T = 0.004, and then its line at eps + U holds that
    weight (the exact shell). TASK reads the empty ground state, which has
    no such line, so the joined poles miss it: the weight they lack is the
    weight of the line, the route warns and is not converged. At T = 4e-5
    the level is empty and nothing is said."""
    eps, U, Gamma, n = 0.004, 0.6, 1e-4, 20
    np.random.seed(0)
    with warnings.catch_warnings(record=True) as wl:
        warnings.simplefilter("always")
        r, info = nrgclustermps.cluster_poles(
            level(eps, U), [1.0], Gamma, TIP, nh=4, k0=1, n=n, D=D, maxm=32,
            nsweeps=10, keep=150, T=T, itensor_version="python", info=True,
            check_basis=False)
    said = [w for w in wl if "joined_weight" in str(w.message)]

    def upper(x):
        om, wt = x.by_operator[KEY]
        return float(np.sum(wt[(om > 0.45) & (om < 0.75)]))
    lacks = upper(exact_shell(eps, U, Gamma, n, T)) - upper(r)
    assert 1.0 - r.joined_weight[KEY] == pytest.approx(lacks, abs=0.01)
    assert (lacks > 0.15) == occupied
    assert len(said) == int(occupied)
    if occupied:
        assert info["converged"] is False


# ---------------------------------------------------------------------------
# 2. and 3. a level whose lines lie at six times the band edge
# ---------------------------------------------------------------------------

@pytest.fixture(scope="module")
def deep_level():
    """(head, chain) of a level at -3 with U = 6, so its lines are at 3 and
    -3 on a band of half width 0.5."""
    eps, t = wilsonchain.wilson_chain(16, Lambda=2.0, band=(-D, D), z=0.0,
                                      mesh="zp")
    np.random.seed(0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fc = nrgclustermps.cluster_head_chain(
            level(-3.0, 6.0), [1.0], nrgspectral.bath_hopping(0.05, D=D),
            eps[:4], t[:3], itensor_version="python", maxm=32, nsweeps=8)
        c, _ = nrgclustermps.sector_state(fc, 5)
    return c, (eps, t)


def test_the_certificates_read_the_lines_above_the_band(deep_level):
    """handover_change is in units of the peak of the curve, which sits on
    the lines at 3. The default energies must find the peak that energies
    going on to 30 find: ending at the band edge they took the tail of the
    line for its peak."""
    c, chain = deep_level
    kw = dict(wilson=chain, keep=100, Lambda=2.0, info=True,
              check_basis=False)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r, info = nrgclustermps.head_tail_poles(c, 1, TIP, **kw)
        x = nrgclustermps._check_grid(c, r.tail)
        x = x[len(x)//2:]
        assert x[-1] < 1.5 # the lines are above the band edge
        y = np.append(x, x[-1]*(x[1]/x[0])**np.arange(
            1, 1 + int(np.log(30.0/x[-1])/np.log(x[1]/x[0]))))
        wide = np.concatenate([-y[::-1], y])
        _, ref = nrgclustermps.head_tail_poles(c, 1, TIP, es=wide, **kw)
    om, wt = r.by_operator[KEY]
    peaks = [np.max(np.abs(nrgspectral.curve(es, om, wt,
                                             b=nrgclustermps.CHECK_B)))
             for es in (np.concatenate([-x[::-1], x]), wide)]
    assert peaks[0] < 0.5*peaks[1] # what the band edge cuts off
    assert info["handover_change"]["max"] == pytest.approx(
        ref["handover_change"]["max"], rel=1e-3, abs=1e-12)


def test_the_tail_alone_with_the_default_join(deep_level):
    """With task=False the tail is cut at w_join whatever the join, so the
    default call, which has no window, is the call with join="cut"."""
    c, _ = deep_level
    es = np.linspace(-1.0, 1.0, 41)
    A = []
    for kw in ({}, dict(join="cut")):
        r = nrgclustermps.head_tail_poles(c, 1, TIP, keep=100, task=False,
                                          **kw)
        A.append(nrgspectral.curve(es, *r.by_operator[KEY], b=0.5,
                                   omega_N=r.tail.omega_n[-1]))
    assert np.max(A[1]) > 0.0
    assert np.max(np.abs(A[0] - A[1])) < 1e-9*np.max(A[1])


# ---------------------------------------------------------------------------
# 4. the correlators of the STM spectrum that a symmetry makes equal
# ---------------------------------------------------------------------------

ES = np.linspace(-1.2, 0.9, 22) # not symmetric about zero


def kondo(J, itensor_version="python", **kw):
    fc = ysr.kondo_chain(4, J=J, Delta=0.1, Lambda=4.0,
                         itensor_version=itensor_version, **kw)
    fc.maxm, fc.nsweeps = 60, 15
    return fc


def runs(fc, U=0.0):
    return len(set(ysr.stm_twins(fc, ysr.tunneling_operators(fc, U=U),
                                 U=U).values()))


def against_ed(fc, U=0.0):
    ed = ysr.get_stm_spectrum(fc, ES, delta=0.08, U=U, mode="ED",
                              submode="CVM")[1]
    A = ysr.get_stm_spectrum(fc, ES, delta=0.08, U=U)[1]
    return np.max(np.abs(A - ed))/np.max(np.abs(ed))


CASES = [("python", 1.6, 1), ("python", 0.3, 2)]
if cppext.available(3):
    CASES.append((3, 1.6, 1))


@pytest.mark.parametrize("version,J,n", CASES)
def test_the_spectrum_from_the_runs_a_symmetry_leaves(version, J, n):
    """On a band symmetric about the Fermi level and without potential
    scattering the holes are the electrons of the other spin, and on the
    screened singlet both spins are equal: two runs on the free doublet and
    one on the singlet give the ED curve, and the poles of the four."""
    fc = kondo(J, version)
    assert against_ed(fc) < 5e-4
    assert runs(fc) == n
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        p = zaverage.stm_poles(fc, nkry=100, parity=False)
        q = zaverage.stm_poles(fc, nkry=100, parity=False,
                               operators=ysr.tunneling_operators(fc))
    A = [np.sum(x["weight"]/((ES[:, None] - x["omega"])**2 + 0.08**2), axis=1)
         for x in (p, q)]
    assert np.max(np.abs(A[0] - A[1])) < 1e-5*np.max(A[1])


def test_a_broken_symmetry_keeps_its_runs():
    """Potential scattering breaks the particle-hole symmetry and keeps the
    flip of the singlet, a field the reverse, and a level shift put on the
    bath after the build is not in the record of the builder: the curve is
    that of ED each time."""
    fc = kondo(1.6)
    assert runs(fc, U=0.3) == 2
    assert against_ed(fc, U=0.3) < 5e-4
    fc = kondo(0.3, B=0.2)
    assert runs(fc) == 2 and runs(fc, U=0.3) == 4
    assert against_ed(fc) < 5e-4
    fc = kondo(1.6)
    fc.set_hamiltonian(fc.hamiltonian + 0.2*(fc.Nup[1] + fc.Ndn[1]))
    assert runs(fc) == 4
    assert against_ed(fc) < 5e-4


# ---------------------------------------------------------------------------
# 5. the seed of the charges in the units of H
# ---------------------------------------------------------------------------

def spin_one(s):
    return ysr.kondo_chain(2, J=0.6*s, Delta=0.1*s, D=s, S="1",
                           itensor_version="python"), 2


def island(s):
    return ysr.island_chain(2, 1, 2, Js=0.5*s, JK=0.3*s, Delta=0.2*s,
                            t_c=0.3*s, t_island=0.5*s, D=s,
                            itensor_version="python"), 2


def on_metal(s):
    return ysr.spin_chain_on_metal(2, 2, Js=0.5*s, JK=0.3*s, D=s,
                                   itensor_version="python"), 2


@pytest.mark.parametrize("build", [spin_one, island, on_metal])
def test_the_seed_hopping_scales_with_the_band(build, monkeypatch):
    """H -> s H is a change of units, so the Hamiltonian of the seed solve
    has s times the ED ground energy it has at s = 1. A hopping of 0.1 in
    absolute units was 100 D at s = 1e-3."""
    energy = {}
    for s in (1.0, 1e-3):
        fc, ni = build(s)
        seen = []
        with monkeypatch.context() as m: # the Hamiltonian only, no solve
            m.setattr(fc, "set_hamiltonian", lambda h, **kw: seen.append(h))
            m.setattr(fc, "gs_energy", lambda *a, **kw: 0.0)
            m.setattr(fc, "get_gs", lambda *a, **kw: None)
            m.setattr(fc, "set_initial_wf_guess", lambda *a, **kw: None)
            ysr._seed_impurity_charge(fc, ni)
        e0 = fc.gs_energy(mode="ED")
        fc.set_hamiltonian(seen[0])
        energy[s] = np.real([e0, fc.gs_energy(mode="ED")])/s
    assert energy[1.0][1] < energy[1.0][0] - 1e-4 # the seed term acts
    assert energy[1e-3] == pytest.approx(energy[1.0], abs=1e-8)


def test_island_energies_in_small_units():
    """The sector energies of an island chain in units of 1e-3 D against
    ED."""
    fc = island(1e-3)[0]
    fc.maxm, fc.nsweeps = 40, 12
    ref = ysr.island_energies(fc, mode="ED")["sectors"]
    out = ysr.island_energies(fc)["sectors"]
    for q in ref:
        assert out[q] == pytest.approx(ref[q], abs=1e-8)
