"""Regression for the hole hunt of 2026-12-13 (lens timeevol): the
default real-time evolution, two-site TDVP, from a product start under a
Hamiltonian whose terms skip a site.

The update of TDVP sees a term of H only through the sites it updates, so
on a product start a term that skips a site acts as a mean field and never
opens the bonds it crosses. On an interleaved spinful Hubbard chain of 3
orbitals (6 sites, every hopping skips a site) from a Neel start,
evolve_and_measure returned <O(t)> frozen at its t=0 value, 0.40 off expm,
with no warning, on "python" and v3, with tevol_method "TDVP" and
"TDVP_CBE" alike, while a nearest-neighbour chain was 4.4e-6 off. Now the
start takes a global subspace expansion before each of the first two
steps when a term of h skips a site and a bond of the start is below
full, as a METTS sample does; a nearest-neighbour chain runs the plain
loop, bit for bit."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, timedependent


BACKENDS = ["python",
            pytest.param(3, marks=pytest.mark.skipif(
                not cppext.available(3), reason="v3 extension not built"))]

NT, DT = 40, 0.05
# the nearest-neighbour control of the lead's measurement was 4.4e-6 off
# expm on both backends; the frozen trajectory was 0.40 off
TOL = 2e-5

L = 3                       # orbitals of the Hubbard chain, 2L sites
NEEL = [1, 0, 0, 1, 1, 0]   # up, down, up on the interleaved sites
N_SPINLESS = 6
CDW = [1, 0, 1, 0, 1, 0]


def hubbard(be):
    return fermionchain.Spinful_Fermionic_Chain(L, itensor_version=be)


def spinless(be):
    return fermionchain.Fermionic_Chain(N_SPINLESS, itensor_version=be)


def h0_hubbard(fc):
    return sum((-1.0 if NEEL[k] else 1.0)*(1.0 + 0.1*k)*fc.N[k]
               for k in range(2*L))


def h1_hubbard(fc):
    h = 0
    for i in range(L - 1):
        h = h + fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagup[i+1]*fc.Cup[i]
        h = h + fc.Cdagdn[i]*fc.Cdn[i+1] + fc.Cdagdn[i+1]*fc.Cdn[i]
    for i in range(L):
        h = h + 2.0*fc.Nup[i]*fc.Ndn[i]
    return h


def op_hubbard(fc):
    return fc.Nup[0] + 2.0*fc.Nup[1]*fc.Ndn[1]


def h0_spinless(fc):
    return sum((-1.0 if CDW[k] else 1.0)*(1.0 + 0.1*k)*fc.N[k]
               for k in range(N_SPINLESS))


def h1_spinless(t2):
    def f(fc):
        h = 0
        for i in range(N_SPINLESS - 1):
            h = h + fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i]
            h = h + 0.5*fc.N[i]*fc.N[i+1]
        for i in range(N_SPINLESS - 2):
            h = h + t2*(fc.Cdag[i]*fc.C[i+2] + fc.Cdag[i+2]*fc.C[i])
        return h
    return f


def op_spinless(fc):
    return fc.N[0] + fc.N[3]


CASES = {"hubbard": (hubbard, h0_hubbard, h1_hubbard, op_hubbard),
         "nnn": (spinless, h0_spinless, h1_spinless(0.8), op_spinless),
         "nn": (spinless, h0_spinless, h1_spinless(0.0), op_spinless)}


def dmrg_chain(case, be, method):
    """The chain at the diagonal h0, whose ground state is the product
    start; the evolution runs under h=h1, so the chain's own Hamiltonian
    has no term that skips a site and only h does."""
    make, h0f, _, _ = CASES[case]
    fc = make(be)
    fc.maxm = 64
    fc.nsweeps = 10
    fc.tevol_method = method
    fc.set_hamiltonian(h0f(fc))
    return fc, fc.get_gs()


def reference(case):
    make, h0f, h1f, opf = CASES[case]
    fc = make("python")
    fc.set_hamiltonian(h0f(fc))
    _, v = timedependent.evolve_and_measure(fc, mode="ED", operator=opf(fc),
                                            h=h1f(fc), nt=NT, dt=DT)
    return np.array(v)


@pytest.mark.parametrize("be", BACKENDS)
# TDVP_CBE stays frozen on the Hubbard case after the expansion (measured
# 2026-12-13, an open lead of the record), so it is not pinned here
@pytest.mark.parametrize("method", ["TDVP", "AUTO"])
@pytest.mark.parametrize("case", ["hubbard", "nnn"])
def test_product_start_under_site_skipping_terms_follows_expm(case, method, be):
    """Every hopping of the interleaved Hubbard chain skips a site (it was
    frozen, 0.40 off); the next-nearest hopping of the spinless chain
    also takes the expansion and must stay as close as before (2.5e-6)."""
    _, _, h1f, opf = CASES[case]
    ref = reference(case)
    fc, wf = dmrg_chain(case, be, method)
    _, v = timedependent.evolve_and_measure(fc, operator=opf(fc), wf=wf,
                                            h=h1f(fc), nt=NT, dt=DT)
    v = np.array(v)
    assert len(v) == NT
    assert np.ptp(ref.real) > 0.4   # the dynamics is not small
    assert np.abs(v - ref).max() < TOL


@pytest.mark.parametrize("be", BACKENDS)
def test_evolution_ABA_from_a_product_state(be):
    """evolution_ABA goes through the same route: A = Cdagdn[0] on the
    Neel product state is a product state, evolved under h1."""
    _, _, h1f, opf = CASES["hubbard"]
    ed = hubbard("python")
    ed.set_hamiltonian(h0_hubbard(ed))
    _, ref = timedependent.evolution_ABA(ed, A=ed.Cdagdn[0], B=opf(ed),
                                         mode="ED", h=h1f(ed), nt=NT, dt=DT)
    fc, _ = dmrg_chain("hubbard", be, "TDVP")
    _, v = timedependent.evolution_ABA(fc, A=fc.Cdagdn[0], B=opf(fc),
                                       h=h1f(fc), nt=NT, dt=DT)
    ref = np.array(ref)
    assert np.ptp(ref.real) > 0.1
    assert np.abs(np.array(v) - ref).max() < TOL


@pytest.mark.parametrize("be", BACKENDS)
def test_nearest_neighbour_chain_is_bit_identical(be, monkeypatch):
    """A chain with only one-site and neighbour terms runs the plain loop:
    the public route returns exactly what the session's own loop gives,
    and on "python" no expansion is taken."""
    _, _, h1f, opf = CASES["nn"]
    fc, wf = dmrg_chain("nn", be, "TDVP")
    if be == "python":
        def no_expansion(*args, **kwargs):
            raise AssertionError("a nearest-neighbour chain was expanded")
        monkeypatch.setattr(fc._session, "global_subspace_expand",
                            no_expansion)
    h, op = h1f(fc), opf(fc)
    _, v = timedependent.evolve_and_measure(fc, operator=op, wf=wf, h=h,
                                            nt=NT, dt=DT)
    plain, _ = fc._session.evolve_and_measure_tdvp(
        h.to_terms(), op.to_terms(), wf.cpp_handle, NT, DT)
    assert np.array_equal(np.array(v), np.array(plain))
    ref = reference("nn")
    assert np.abs(np.array(v) - ref).max() < TOL
