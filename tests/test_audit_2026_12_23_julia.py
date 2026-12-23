"""The live Julia backend against exact diagonalization: the sign of the
correction vector, the start of an evolution or a solve that a term of H
skipping a site cannot open, METTS under a constant and with samples that
the operator annihilates, and the difference of two close MPOs."""
import warnings

import numpy as np
import pytest
import scipy.linalg as sla

from dmrgpy import entropy, fermionchain, multioperator, spinchain
from dmrgpy import timedependent

from _helpers import julia_live_param

JL = pytest.mark.parametrize("version", [julia_live_param()])


def _dense(sc, op):
    M = sc.get_ED_obj().MO2matrix(op)
    return np.array(M.todense() if hasattr(M, "todense") else M)


def _heisenberg(sc):
    return sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
               for i in range(sc.ns-1))


def off(y, ref):
    return np.max(np.abs(y - ref))/np.max(np.abs(ref))


# ------------------------------------------------------ the correction vector

@JL
def test_cvm_at_its_own_bond_dimension_has_the_right_sign(version):
    """cvm_maxm above maxm, both above the full bond: every call gives the
    spectrum of ED and leaves the ground state of the chain as it was"""
    es = np.linspace(0.2, 2.6, 3)
    sc = spinchain.Spin_Chain(["S=1/2"]*6, itensor_version=version)
    sc.set_hamiltonian(_heisenberg(sc) + 0.1*sc.Sz[0])
    sc.maxm, sc.nsweeps, sc.cvm_maxm = 20, 10, 30
    name = (sc.Sz[1], sc.Sz[1])
    ref = sc.get_dynamical_correlator(mode="ED", submode="ED", name=name,
                                      es=es, delta=0.3)[1]
    for _ in range(4): # the sign was random, right half of the time
        before = sc.get_gs().copy()
        y = sc.get_dynamical_correlator(mode="DMRG", submode="CVM", name=name,
                                        es=es, delta=0.3)[1]
        assert off(np.real(y), np.real(ref)) < 1e-3
        assert before.dot(sc.get_gs()) == pytest.approx(1., abs=1e-8)


# ------------------------------------ a start that a term of H cannot open

L, DELTA = 4, 0.3
ES = np.linspace(-1.0, 4.0, 21)


def hubbard(version):
    """Hubbard chain t=1, U=2 at half filling on interleaved spinless sites:
    every hopping skips a site, and Cdag_0|GS> is an eigenstate of n_0"""
    fc = fermionchain.Spinful_Fermionic_Chain(L, itensor_version=version)
    h = 0
    for i in range(L - 1):
        h = h - (fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagup[i+1]*fc.Cup[i])
        h = h - (fc.Cdagdn[i]*fc.Cdn[i+1] + fc.Cdagdn[i+1]*fc.Cdn[i])
    for i in range(L):
        h = h + 2.0*(fc.Nup[i] - 0.5)*(fc.Ndn[i] - 0.5)
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = 64, 20
    return fc


@JL
def test_expansion_keeps_the_state_and_opens_the_first_bond(version):
    from dmrgpy import mpsinterop
    from dmrgpy.mpsjulialive import timedependent as jtd
    from dmrgpy.mpsjulialive.mpo import MPO
    fc = hubbard(version)
    fc.maxm = 12 # the expansion of the inner bonds meets the cap
    b = fc.Cdag[0]*fc.get_gs()
    wf = jtd.expand_start(fc, MPO(fc.hamiltonian, MBO=fc), b, "TDVP")
    links = lambda x: [a.shape[2] for a in mpsinterop.export_arrays(x)[:-1]]
    assert links(b)[0] == 1 and links(wf)[0] > 1
    assert max(links(wf)) <= max(12, max(links(b)))
    d = wf + (-1.0)*b
    assert abs(d.dot(d)) < 1e-14*abs(b.dot(b))


@JL
@pytest.mark.parametrize("method,tol", [("AUTO", 1e-5), ("TDVP_CBE", 1e-3)])
def test_end_occupation_moves_as_in_ed(version, method, tol):
    nt, dt = 40, 0.1
    fc = hubbard(version)
    fc.tevol_method = method
    _, v = timedependent.evolution_ABA(fc, A=fc.Cdag[0], B=fc.N[0],
                                       nt=nt, dt=dt)
    ed = hubbard("python")
    _, ve = timedependent.evolution_ABA(ed, A=ed.Cdag[0], B=ed.N[0],
                                        nt=nt, dt=dt, mode="ED")
    assert np.ptp(np.real(ve)) > 0.1    # the occupation moves
    assert np.max(np.abs(np.array(v) - np.array(ve))) < tol


@JL
@pytest.mark.parametrize("submode,method,tol", [
    ("TD", "TDVP", 1e-5), ("TD", "TDVP_CBE", 1e-3), ("TDZ", "TDVP", 1e-3)])
def test_end_orbital_spectrum_matches_ed(version, submode, method, tol):
    out = []
    for v, kw in (("python", dict(mode="ED", submode="TD", predict=False)),
                  (version, dict(submode=submode, predict=False))):
        fc = hubbard(v)
        fc.tevol_method = method
        y = fc.get_dynamical_correlator(name=(fc.C[0], fc.Cdag[0]), es=ES,
                                        delta=DELTA, **kw)[1]
        out.append(np.real(np.asarray(y)))
    assert off(out[1], out[0]) < tol


@JL
def test_resolvent_of_the_end_orbital_matches_ed(version):
    """<b|(z - H)^-1|b> by the sweeps of applyinverse"""
    fc = hubbard(version)
    z = fc.gs_energy() + 1.0 + 1j*DELTA
    b = fc.Cdag[0]*fc.get_gs()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore") # the number is what is checked
        g = b.dot(fc.applyinverse(z - fc.hamiltonian, b))
    ed = hubbard("python")
    bed = ed.Cdag[0]*ed.get_gs(mode="ED")
    z = ed.gs_energy(mode="ED") + 1.0 + 1j*DELTA
    ged = bed.dot(ed.applyinverse(z - ed.hamiltonian, bed))
    assert abs(g - ged) < 1e-5*abs(ged)


# ---------------------------------------------------------------------- METTS

@JL
def test_one_metts_sample_takes_the_expansion_under_a_constant(version):
    """The energy of e^{-H/2T}|x> for a product state x and
    H = S0.S2 + 0.6 S1.S3: every term skips a site, so without the
    expansion x stays the product state of energy -0.4, and with it the
    bonds are full and the evolution is exact. A large constant in H must
    not push the new directions below the cutoff"""
    from dmrgpy.mpsjulialive.juliasession import Main
    from dmrgpy.mpsjulialive.mpo import MPO
    from dmrgpy.mpsjulialive.mps import MPS
    n, T = 4, 1.0
    out = []
    for C, order in ((0., 3), (2e4, 3), (0., 0)):
        sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
        dot = lambda i, j: (sc.Sx[i]*sc.Sx[j] + sc.Sy[i]*sc.Sy[j]
                            + sc.Sz[i]*sc.Sz[j])
        h = dot(0, 2) + 0.6*dot(1, 3)
        sc.set_hamiltonian(h + C*multioperator.identity() if C else h)
        H = MPO(sc.hamiltonian, MBO=sc).jlmpo
        x0 = Main.seval('s -> MPS(s, ["Up", "Dn", "Dn", "Up"])')(sc.jlsites)
        phi = MPS(Main.metts_evolve(x0, H, 1/(2*T), 10, 1e-12, 16,
                                    Main.nothing, gse_order=order), MBO=sc)
        out.append((phi.aMb(h, phi)/phi.dot(phi)).real)
    Hd = _dense(sc, h)
    x = np.zeros(2**n)
    x[0b0110] = 1.
    x = sla.expm(-Hd/(2*T))@x
    exact = (np.vdot(x, Hd@x)/np.vdot(x, x)).real
    assert exact < -0.7
    assert out[2] == pytest.approx(-0.4, abs=1e-6)  # frozen without it
    assert out[0] == pytest.approx(exact, abs=1e-4)
    assert out[1] == pytest.approx(exact, abs=1e-3)


@JL
def test_metts_average_does_not_see_a_constant(version):
    out = []
    for C in (0., 1000.):
        sc = spinchain.Spin_Chain(["S=1/2"]*4, itensor_version=version)
        h = _heisenberg(sc)
        sc.set_hamiltonian(h + C*multioperator.identity() if C else h)
        out.append(sc.metts_vev(h, T=1.0, nsamples=10, nwarmup=2, seed=3,
                                itime="tdvp")[0])
    assert out[1] == pytest.approx(out[0], abs=1e-4)


@JL
def test_a_sample_that_the_operator_annihilates_counts_as_zero(version):
    """<S+(t) S-> of an Ising chain in a field: S- annihilates the samples
    whose spin points down. Against the dense Lehmann sum"""
    n, T, nt, dt = 4, 0.6, 4, 0.4
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.maxm = 20
    h = sum(-1.0*sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
    h = h + sum(0.3*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h)
    A = sc.Sx[1] + 1j*sc.Sy[1]
    B = sc.Sx[1] - 1j*sc.Sy[1]
    ts, c, err = sc.metts_dynamical_correlator((A, B), T, nt=nt, dt=dt,
                                               nsamples=60, nwarmup=10, seed=5)
    e, U = np.linalg.eigh(_dense(sc, h))
    p = np.exp(-(e - e[0])/T)
    p = p/p.sum()
    a, b = [U.conj().T@_dense(sc, o)@U for o in (A, B)]
    exact = np.array([np.sum(p[:, None]*np.exp(1j*(e[:, None] - e[None, :])*t)
                             *a*b.T) for t in ts])
    assert np.all(np.isfinite(c))
    assert np.all(np.abs(c - exact) < 5*np.asarray(err))
    # an operator in small units is not one that annihilates the sample
    kw = dict(nt=2, dt=dt, nsamples=8, nwarmup=2, seed=5)
    c1 = sc.metts_dynamical_correlator((A, B), T, **kw)[1]
    c2 = sc.metts_dynamical_correlator((A, 1e-9*B), T, **kw)[1]
    assert np.max(np.abs(c2*1e9 - c1)) < 1e-5


# --------------------------------------------- operators and reduced states

@JL
def test_difference_of_two_close_mpos(version):
    """[(H + eps V) - H]/eps on the ground state against <V>"""
    eps = 1e-6
    sc = spinchain.Spin_Chain(["S=1/2"]*8, itensor_version=version)
    h = _heisenberg(sc) + 0.5*sum((-1)**i*sc.Sz[i] for i in range(8))
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 40, 10
    wf = sc.get_gs()
    d = sc.toMPO(h + eps*sc.Sz[3]) - sc.toMPO(h)
    exact = sc.vev(sc.Sz[3], mode="ED").real
    assert (sc.aMb(wf, d, wf)/eps).real == pytest.approx(exact, abs=1e-5)


@JL
def test_entropies_and_density_matrices_match_python(version):
    out = []
    for v in ("python", version):
        fc = fermionchain.Fermionic_Chain(6, itensor_version=v)
        h = sum(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
                + 0.7*fc.N[i]*fc.N[i+1] for i in range(5))
        fc.set_hamiltonian(h + sum((0.2*i - 0.7)*fc.N[i] for i in range(6)))
        fc.maxm, fc.nsweeps = 20, 12
        wf = fc.get_gs()
        out.append([entropy.all_bond_entropies(fc, wf), wf.get_entropy(),
                    fc.get_pair_entropy(wf, 1, 4),
                    fc.get_mutual_information(wf, 1, 4)])
    for x, y in zip(*out):
        assert np.max(np.abs(np.asarray(x) - np.asarray(y))) < 1e-5
