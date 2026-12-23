"""Regressions of the 2026-12-23 hole hunt, certificates and projections:

1. the certificates of the cluster NRG read the spectrum and not a line of
   the finite chain far below its last shell;
2. the subgap level of twisted meshes on the two sides of the
   singlet-doublet crossing;
3. a Josephson current on chains that end above the gap;
4. the ground state of a Spinon_Chain is that of P H P;
5. effective couplings in any unit of energy, and the one-application route
   of method="full"."""

import warnings

import numpy as np
import pytest

from dmrgpy import (cppext, fermionchain, nrgclustermps, nrgpairing,
                    nrgspectral, spinchain, wilsonchain)
from dmrgpy import effectivehamiltonian as eh
from test_audit_2026_10_15_heff import dimer, splitting
from test_nrg_junction import free_level

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

BACKENDS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="v3 is not compiled"))]


# ---------------------------------------------------------------------------
# 1. the certificates of the cluster route at T = 0
# ---------------------------------------------------------------------------

def test_the_certificates_read_the_spectrum_above_the_last_shell():
    """A symmetric level on 24 Wilson sites has a zero mode of the finite
    chain, a pole far below omega_N. Its line took the place of the peak
    that divides basis_change and handover_change. The default energies must
    give the changes read from 30 omega_N up, where the curve is that of the
    metal."""
    D, U, Gamma = 0.5, 0.2, 0.05
    eps, t = wilsonchain.wilson_chain(24, Lambda=2.0, band=(-D, D), z=0.0,
                                      mesh="zp")

    def level(fc, pos):
        p = pos[0]
        return -0.5*U*(fc.Nup[p] + fc.Ndn[p]) + U*fc.Nup[p]*fc.Ndn[p]
    np.random.seed(0)
    kw = dict(wilson=(eps, t), keep=120, Lambda=2.0, info=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fc = nrgclustermps.cluster_head_chain(
            level, [1.0], nrgspectral.bath_hopping(Gamma, D=D), eps[:5],
            t[:4], itensor_version="python", maxm=8, nsweeps=8)
        c, _ = nrgclustermps.sector_state(fc, 6)
        r, info = nrgclustermps.head_tail_poles(c, 1, {"o0": 0}, **kw)
        omega_N = float(r.tail.omega_n[-1])
        x = np.geomspace(30.0*omega_N, 2.0, 200)
        _, ref = nrgclustermps.head_tail_poles(
            c, 1, {"o0": 0}, es=np.concatenate([-x[::-1], x]), **kw)
    om, _ = r.by_operator["o0_up"]
    assert np.min(np.abs(om)) < 1e-2*omega_N # the zero mode is there
    for name in ("basis_change", "handover_change"):
        assert ref[name]["max"] > 1e-3 # a change that is not rounding
        assert info[name]["max"] == pytest.approx(ref[name]["max"], rel=0.05)


# ---------------------------------------------------------------------------
# 2. the subgap level near the singlet-doublet crossing
# ---------------------------------------------------------------------------

def bdg_subgap(t, Delta, Jz):
    """The signed subgap level of an Ising exchange Jz S^z s^z_0, a field
    Jz/4 on site 0 of the chain t, from its BdG matrix."""
    N = len(t) + 1
    h = np.diag(t, 1) + np.diag(t, -1)
    H = np.block([[h, Delta*np.eye(N)], [Delta*np.eye(N), -h]])
    H[0, 0] += Jz/4
    H[N, N] += Jz/4
    e = np.linalg.eigvalsh(H)
    return e[np.argmin(np.abs(e))]


def test_the_subgap_level_of_meshes_on_two_sides_of_the_crossing():
    """Where the crossing lies between two meshes, E_sub_mean and
    E_sub_spread are those of the signed BdG levels, and the average is not
    certified. Away from it nothing changes."""
    Delta = 1e-3
    for Jz, crossing in ((2.942932, True), (2.0, False)):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            _, _, info = nrgpairing.pairing_spectrum(
                np.linspace(-3*Delta, 3*Delta, 7), JK=0.0, Jz=Jz, Delta=Delta,
                keep=400, nz=2, keep_check=False, info=True)
        s = np.array([bdg_subgap(np.asarray(p["t"])[:p["result"].nshells - 1],
                                 Delta, Jz) for p in info["poles"]])
        assert (s[0]*s[1] < 0.0) == crossing
        tol = 2e-4*Delta
        assert info["E_sub"] == pytest.approx(np.abs(s), abs=tol)
        assert info["E_sub_mean"] == pytest.approx(abs(np.mean(s)), abs=tol)
        assert info["E_sub_spread"] == pytest.approx(np.ptp(s), abs=2*tol)
        if crossing:
            assert not info["converged"]


# ---------------------------------------------------------------------------
# 3. the length of the chains of a Josephson junction
# ---------------------------------------------------------------------------

def bdg_current(chains, Delta, Gamma, phi, h=1e-3):
    """dE_gs/dphi of a free level at 0 between two leads, by BdG."""
    def energy(p):
        N = 1 + sum(len(e) for e, _ in chains)
        H, d, off = np.zeros((N, N)), np.zeros(N, complex), 1
        for c, (eps, t) in enumerate(chains):
            m = len(eps)
            H[off:off+m, off:off+m] = (np.diag(eps) + np.diag(t[:m-1], 1)
                                       + np.diag(t[:m-1], -1))
            H[0, off] = H[off, 0] = nrgspectral.bath_hopping(
                Gamma[c], D=1.0, Lambda=4.0, mesh="zp")
            d[off:off+m] = Delta*np.exp(1j*p*c)
            off += m
        E = np.linalg.eigvalsh(np.block([[H, np.diag(d)],
                                         [np.diag(d.conj()), -H]]))
        return np.sum(E[E < 0.0]) + np.trace(H)
    return (energy(phi + h) - energy(phi - h))/(2*h)


def test_a_current_on_chains_above_the_gap_is_not_converged():
    """Two sites per lead for a gap of 1e-3: the run is exact on them and
    11% off the current of long chains, so it is not converged. At a phase
    of 0 the current is zero on any chain, and it stays converged."""
    Delta, Gamma, phi = 1e-3, (0.02, 0.03), np.pi/2
    exact = bdg_current([wilsonchain.wilson_chain(
        24, Lambda=4.0, band=(-1.0, 1.0), z=c/4.0, mesh="zp")
        for c in (0, 1)], Delta, Gamma, phi)
    kw = dict(nz=1, n=2, D=1.0, keep=None, info=True)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        _, I, out = nrgpairing.josephson_current(
            free_level(0.0), (Delta, Delta), Gamma, [phi], **kw)
        _, I0, out0 = nrgpairing.josephson_current(
            free_level(0.0), (Delta, Delta), Gamma, [0.0], **kw)
    assert abs(I[0]/exact - 1.0) > 0.05
    assert not out["converged"]
    assert abs(I0[0]) < 1e-12 and out0["converged"]


# ---------------------------------------------------------------------------
# 4. Spinon_Chain
# ---------------------------------------------------------------------------

def spinon_chain(version, n=4):
    fc = fermionchain.Spinon_Chain(n, itensor_version=version)
    fc.maxm, fc.nsweeps = 40, 20
    return fc


def heisenberg(fc):
    return sum(fc.Sx[i]*fc.Sx[i+1] + fc.Sy[i]*fc.Sy[i+1]
               + fc.Sz[i]*fc.Sz[i+1] for i in range(len(fc.Sx) - 1))


def hop(fc, i, j):
    return fc.Cdagup[i]*fc.Cup[j] + fc.Cdagdn[i]*fc.Cdn[j]


def moves_charge(fc):
    """A Hamiltonian whose terms leave the space of one particle per site,
    with products of hoppings that come back to it: over a bond, over an
    orbital in between, and around a triangle."""
    K = -0.4*hop(fc, 0, 1)*hop(fc, 1, 0) + 0.3*hop(fc, 2, 0)*hop(fc, 0, 2)
    ring = (0.1 + 0.1j)*hop(fc, 0, 1)*hop(fc, 1, 2)*hop(fc, 2, 0)
    t = 0.3*np.exp(0.4j)*(hop(fc, 0, 1) + hop(fc, 2, 3))
    H = 0.6*heisenberg(fc) + K + ring + ring.get_dagger()
    H = H + t + t.get_dagger() - 0.8*fc.Nup[0]*fc.Ndn[0]
    return H + 0.3*fc.Nup[1]*fc.Ndn[2] + 0.2*fc.Sz[0] - 0.13*fc.Sx[2]


def projected_ground_state(fc, H, op):
    """(E, <op>) of the ground state of P H P, by cutting the dense matrix
    of H to the basis states with one particle on every orbital."""
    ed = fc.get_ED_obj()
    dense = lambda X: np.asarray(ed.get_operator(X).todense())
    one = np.ones(4**len(fc.Nup), dtype=bool)
    for q in eh.single_occupancy_projector(fc):
        one &= np.abs(np.diag(dense(q)) - 1.0) < 1e-12
    e, v = np.linalg.eigh(dense(H)[np.ix_(one, one)])
    assert np.sum(one) == 2**len(fc.Nup) and e[1] - e[0] > 1e-2
    return e[0], np.real(np.conj(v[:, 0]) @ dense(op)[np.ix_(one, one)]
                         @ v[:, 0])


@pytest.mark.parametrize("version", ["ED"] + BACKENDS)
@pytest.mark.parametrize("model", ["hopping", "products"])
def test_the_ground_state_of_a_spinon_chain_is_that_of_php(model, version):
    """The energy, an expectation value and the occupation of every site,
    against the dense P H P. A hopping has no part in P H P, so on top of a
    Heisenberg chain the energy is that of the chain, -1.61602540."""
    ed = version == "ED"
    fc = spinon_chain("python" if ed else version)
    mode = "ED" if ed else "DMRG"
    if model == "hopping":
        t = sum(hop(fc, i, i+1) for i in range(3))
        H = heisenberg(fc) + 0.3*(t + t.get_dagger())
    else:
        H = moves_charge(fc)
    fc.set_hamiltonian(H)
    op = fc.Sz[0]*fc.Sz[1] + 0.3*fc.Sx[1]*fc.Sx[2]
    e, x = projected_ground_state(spinon_chain_with(H), H, op)
    if model == "hopping":
        assert e == pytest.approx(-1.6160254037844386, abs=1e-10)
    tol = 1e-10 if ed else 1e-6
    assert fc.gs_energy(mode=mode) == pytest.approx(e, abs=tol)
    assert np.real(fc.vev(op, mode=mode)) == pytest.approx(
        x, abs=1e-8 if ed else 1e-4)
    for q in eh.single_occupancy_projector(fc):
        assert np.real(fc.vev(q, mode=mode)) == pytest.approx(1.0, abs=1e-6)
    wf = fc.get_gs(mode=mode)
    assert np.real(wf.dot(H*wf)) == pytest.approx(e, abs=tol)
    fc.maxm = 30 # another solve, not one of H itself
    assert fc.gs_energy(mode=mode) == pytest.approx(e, abs=tol)


def hopping_chain(version="python", n=4):
    """A Heisenberg chain with a hopping of 0.3, which P H P does not hold."""
    fc = spinon_chain(version, n)
    t = sum(hop(fc, i, i+1) for i in range(n-1))
    fc.set_hamiltonian(heisenberg(fc) + 0.3*(t + t.get_dagger()))
    return fc


def test_every_ed_reader_starts_from_the_projected_state():
    """The first reader of the ED object of a chain may be an evolution, a
    correlator, or a state set by hand. At t = 0 the double occupancy is
    zero, and the correlator of a pair at t = 0 is its equal-time value,
    with the phase of H - E measured from E = <H>."""
    from dmrgpy import timedependent
    fc = hopping_chain()
    double = fc.Nup[1]*fc.Ndn[1]
    _, x = timedependent.evolve_and_measure(fc, mode="ED", operator=double,
                                            nt=2, dt=0.5)
    assert abs(x[0]) < 1e-12 and abs(x[1]) > 1e-4 # the hopping makes pairs
    assert abs(fc.vev(double, mode="ED")) < 1e-12
    fc = hopping_chain()
    pair = (fc.Sz[0], fc.Sz[0])
    _, c = timedependent.evolution_DC(fc, mode="ED", name=pair, nt=2, dt=1e-3)
    wf = fc.get_gs(mode="ED")
    e, w = np.real(wf.dot(fc.hamiltonian*wf)), fc.Sz[0]*wf
    slope = np.real(w.dot(fc.hamiltonian*w)) - e*np.real(w.dot(w))
    assert c[0] == pytest.approx(0.25, abs=1e-12)
    assert abs(np.imag(c[1]))/1e-3 == pytest.approx(slope, rel=1e-4)
    fc = hopping_chain()
    fc.set_gs(fc.random_state(mode="ED")) # before any solve
    assert fc.gs_energy(mode="ED") == pytest.approx(-1.6160254037844386,
                                                    abs=1e-10)


@pytest.mark.parametrize("best", [False, True])
def test_the_state_read_first_is_the_projected_one(best):
    """get_gs() before any gs_energy(), and the lowest of two solves."""
    fc = hopping_chain()
    wf = fc.get_gs(best=best, n=2)
    assert np.real(wf.dot(fc.hamiltonian*wf)) == pytest.approx(
        -1.6160254037844386, abs=1e-6)
    assert abs(fc.vev(fc.Nup[1]*fc.Ndn[1])) < 1e-6


def test_the_lowest_eigenvalue_of_an_operator_is_not_projected():
    """lowest_eigenvalue and bandwidth are those of the whole space: the
    pair operator has the eigenvalues 0 and 1, and it is 0 on every state
    of one particle per site."""
    fc = hopping_chain()
    double = fc.Nup[1]*fc.Ndn[1]
    for mode in ("ED", "DMRG"):
        assert fc.lowest_eigenvalue(-1*double, mode=mode) == pytest.approx(
            -1.0, abs=1e-6)
        assert fc.bandwidth(double, mode=mode) == pytest.approx(1.0, abs=1e-6)


def test_a_sector_without_projected_states_is_refused_each_time():
    """Three particles on four sites leave no state with one on each: the
    second call must not return the energy of the solve that was refused."""
    fc = hopping_chain()
    fc.set_conserved_sector(Nf=3)
    for mode in ("DMRG", "DMRG", "ED", "ED"):
        with pytest.raises(ValueError):
            fc.gs_energy(mode=mode)


def spinon_chain_with(H):
    fc = spinon_chain("python")
    fc.set_hamiltonian(H)
    return fc


# ---------------------------------------------------------------------------
# 5. effective couplings
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("s", [1.0, 1e-3, 1e-8, 1e5])
def test_effective_couplings_scale_with_the_hamiltonian(s):
    """The exchange of a Hubbard dimer in units of s is s times the
    singlet-triplet splitting, the four lowest states are a clean cut, and
    two of them cut the triplet."""
    fc, _ = dimer(4.0)
    fc.set_hamiltonian(s*fc.hamiltonian)
    Q = eh.single_occupancy_projector(fc)
    coef = eh.get_effective_hamiltonian_couplings(fc, mode="ED", n=4,
                                                  projector=Q)
    assert len(coef) == 3
    for a in "xyz":
        J = np.real(coef[("S^%s_1" % a, "S^%s_2" % a)])
        assert J/s == pytest.approx(splitting(4.0), abs=1e-7)
    printed = eh.get_effective_hamiltonian(fc, mode="ED", n=4, projector=Q)
    J = float(printed.split("H = ")[1].split()[0]) # the common factor
    assert J/s == pytest.approx(splitting(4.0), rel=2e-3)
    with pytest.raises(ValueError, match="degenerate multiplet"):
        eh.get_manifold(fc, 2, mode="ED")


def test_a_small_exchange_next_to_a_large_penalty_is_not_zero():
    """A penalty of 1e5 on the charge puts the exchange 0.0400 of U = 100
    below the accuracy that the scale of H promises for DMRG levels. The
    coupling is returned, and the call says that it is not certified."""
    fc, ops = dimer(100.0, lam=1e5)
    accuracy, rounding = eh.level_accuracy(fc, "DMRG", 0.0)
    J = splitting(100.0)
    assert rounding < J < accuracy
    coef = {"Id": 5.0, "J": J}
    with pytest.warns(RuntimeWarning):
        assert eh.keep_couplings(coef, 1e-4, accuracy, rounding) == {"J": J}
    j = np.real(fc.get_heff(operators=ops, n=4, mode="ED",
                            projector=eh.single_occupancy_projector(fc)))
    assert j == pytest.approx([J]*3, abs=1e-6)


@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_one_application_per_operator_gives_the_matrix_of_the_product(mode):
    """<v_i|A B|v_j> from A^dag|v_i> and B|v_j>, for operators that are not
    Hermitian, against the product applied as one operator."""
    n = 4
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                           + 0.7*sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
                       + 0.21*sc.Sz[0] + 0.13*sc.Sx[2])
    _, vs = sc.get_excited_states(n=3, mode=mode)
    op = {"plus": sc.Sx[0] + 1j*sc.Sy[0], "x": sc.Sx[1],
          "mix": sc.Sy[2]*sc.Sz[3] + 0.4j*sc.Sx[3]}
    left, right = eh.applied_operators(vs, op)
    for a in op:
        for b in op:
            got = [[x.overlap(y) for y in right[b]] for x in left[a]]
            ref = eh.get_representation(vs, op[a]*op[b])
            assert np.max(np.abs(np.array(got) - ref)) < 1e-9
