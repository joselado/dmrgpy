"""Conserved-sector (quantum-number) targeting: Many_Body_Chain.
set_conserved_sector(), backed by mpscpp3's QN-carrying site sets.

The reference in every energy test here is ED restricted to the sector
*exactly*, not ED filtered by an expectation value: the conserved
operator is diagonal in the ED product basis, so a sector is a set of
basis states and the restriction is a submatrix (see ed_sector_energy
below). Filtering full-spectrum eigenvectors by <N> instead looks
equivalent and is not -- degenerate eigenvalues shared across sectors
come back as arbitrary superpositions, and numpy hands out mixtures whose
<N> matches no sector at all. That mistake produced a 0.48 "discrepancy"
against a DMRG answer that was in fact correct.

These tests all run on itensor_version=3, dmrgpy's block-sparse QN
implementation of sector mode. itensor_version="python" implements the
same API by a different mechanism (dense storage plus a charge penalty,
see pyitensor/sector.py) and is covered by
test_sector_conservation_python.py; the backends that have no quantum
numbers at all still refuse rather than silently answering with the
global ground state, which is what
test_ed_and_other_backends_refuse_rather_than_answering_globally checks.
"""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.multioperator import MO2matrix

DMRG_TOL = 1e-6


def ed_sector_energy(chain, hamiltonian, charge, target):
    """Lowest eigenvalue of `hamiltonian` restricted to the sector where
    the (diagonal) operator `charge` equals `target`, by dense ED."""
    ed = chain.get_ED_obj()
    H = np.array(MO2matrix(hamiltonian, ed).todense())
    N = np.array(MO2matrix(charge, ed).todense())
    assert np.allclose(N, np.diag(np.diag(N))), "charge operator is not diagonal"
    sel = np.abs(np.diag(N).real - target) < 1e-9
    assert sel.any(), "empty sector in the ED reference"
    return float(np.linalg.eigvalsh(H[np.ix_(sel, sel)])[0])


def tV_chain(n, v=2.0):
    """Spinless t-V chain plus its total-number operator."""
    fc = fermionchain.Fermionic_Chain(n)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i] * fc.C[i + 1] + fc.Cdag[i + 1] * fc.C[i]
        h = h + v * fc.N[i] * fc.N[i + 1]
    return fc, h, sum(fc.N)


def heisenberg_chain(n):
    """Heisenberg chain written the way dmrgpy's examples write it --
    Sx.Sx+Sy.Sy+Sz.Sz -- which is exactly the case where no individual
    term conserves Sz and only their sum does (see mo_terms.h)."""
    sc = spinchain.Spin_Chain([2] * n)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] + sc.Sz[i] * sc.Sz[i + 1]
    return sc, h, sum(sc.Sz)


@pytest.mark.parametrize("nf", [3, 8])
def test_fermion_number_sector_matches_ed(nf):
    """Particle-number sectors of an 8-site t-V chain."""
    n = 8
    fc, h, number = tV_chain(n)
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=nf)
    e = fc.gs_energy()
    assert e == pytest.approx(ed_sector_energy(fc, h, number, nf), abs=DMRG_TOL)
    # the state really is in that sector, not merely close in energy
    assert fc.vev(number).real == pytest.approx(nf, abs=1e-8)


def test_lowest_sector_reproduces_the_unconstrained_ground_state():
    """min over sectors == the ordinary, sector-free ground state, and the
    sector containing it returns exactly the same energy."""
    n = 8
    fc, h, number = tV_chain(n)
    fc.set_hamiltonian(h)
    e_dense = fc.gs_energy()
    energies = []
    for nf in range(n + 1):
        fc.set_conserved_sector(Nf=nf)
        energies.append(fc.gs_energy())
    assert min(energies) == pytest.approx(e_dense, abs=DMRG_TOL)
    # ...and switching sector targeting back off restores the same answer
    fc.set_conserved_sector()
    assert fc.gs_energy() == pytest.approx(e_dense, abs=DMRG_TOL)


@pytest.mark.parametrize("two_sz", [-6, 0])
def test_total_sz_sector_matches_ed(two_sz):
    """Total-Sz sectors of a Heisenberg chain, in ITensor's 2*Sz units.
    Passing at all requires the Sx/Sy -> S+/S- expansion and the
    cancellation of the S+S+/S-S- strings, since AutoMPO aborts on a
    flux-violating term even when its coefficient cancels exactly."""
    n = 8
    sc, h, sz = heisenberg_chain(n)
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=two_sz)
    e = sc.gs_energy()
    assert e == pytest.approx(ed_sector_energy(sc, h, sz, two_sz / 2.0), abs=DMRG_TOL)
    assert sc.vev(sz).real == pytest.approx(two_sz / 2.0, abs=1e-8)


def test_hubbard_conserves_a_chosen_subset_of_its_quantum_numbers():
    """A native Hubbard chain offers Nf and Sz independently: asking for
    Nf alone must leave Sz free (and an Sz-breaking term legal), while
    asking for both must pin both."""
    n = 4
    hc = fermionchain.Spinful_Fermionic_Chain_Native(n)
    h = 0
    for i in range(n - 1):
        for c, cdag in [(hc.Cup, hc.Cdagup), (hc.Cdn, hc.Cdagdn)]:
            h = h + cdag[i] * c[i + 1] + cdag[i + 1] * c[i]
    h = h + sum(4.0 * hc.Nup[i] * hc.Ndn[i] for i in range(n))
    # a spin-flip term: conserves Nf, breaks Sz
    hflip = h + sum(0.3 * (hc.Cdagup[i] * hc.Cdn[i] + hc.Cdagdn[i] * hc.Cup[i])
                    for i in range(n))

    hc.set_hamiltonian(hflip)
    hc.set_conserved_sector(Nf=n)
    e_nf = hc.gs_energy()
    assert hc.vev(sum(hc.Ntot)).real == pytest.approx(n, abs=1e-8)

    # the same Sz-breaking Hamiltonian is not buildable once Sz is pinned
    hc.set_conserved_sector(Nf=n, Sz=0)
    with pytest.raises(ValueError):
        hc.gs_energy()

    # ...while the Sz-conserving Hamiltonian is, and sits above the
    # Sz-free answer (a smaller variational space, same particle number)
    hc.set_hamiltonian(h)
    hc.set_conserved_sector(Nf=n, Sz=0)
    e_nf_sz = hc.gs_energy()
    hc.set_conserved_sector(Nf=n)
    assert e_nf_sz >= hc.gs_energy() - DMRG_TOL
    assert np.isfinite(e_nf)  # the Nf-only run above produced a real energy


def test_excited_states_stay_inside_the_sector():
    """The overlap-penalty excited states are confined to the sector too,
    so they reproduce the sector's own low-lying ED spectrum."""
    n = 6
    sc, h, sz = heisenberg_chain(n)
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    got = np.sort(np.array(sc.get_excited(n=3)).real)

    ed = sc.get_ED_obj()
    H = np.array(MO2matrix(h, ed).todense())
    S = np.array(MO2matrix(sz, ed).todense())
    sel = np.abs(np.diag(S).real) < 1e-9
    want = np.linalg.eigvalsh(H[np.ix_(sel, sel)])[:3]
    assert got == pytest.approx(want, abs=1e-5)


def test_conserving_observables_work_and_others_raise_by_name():
    """Everything built on a sector-mode chain is flux-checked first: a
    conserving observable just works, a non-conserving one raises a
    ValueError naming it -- rather than aborting the interpreter, which
    is what ITensor does on its own for both of these.
    """
    n = 8
    sc, h, sz = heisenberg_chain(n)
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    sc.gs_energy()

    assert sc.vev(sc.Sz[0] * sc.Sz[1]).real == pytest.approx(
        sc.vev(sc.Sz[6] * sc.Sz[7]).real, abs=1e-6)  # translation invariance
    with pytest.raises(ValueError, match="Sz=2|Sz=-2|definite charge"):
        sc.vev(sc.Sx[0])
    # a Sz-conserving dynamical correlator is fine on a sector chain
    _, spectrum = sc.get_dynamical_correlator(name=(sc.Sz[0], sc.Sz[0]),
                                              es=np.linspace(-1.0, 3.0, 20))
    assert np.all(np.isfinite(spectrum))
    # an Sx one splits into its Sz+2 and Sz-2 channels
    # (test_kpm_sector_charged.py checks it against ED)


def test_non_conserving_hamiltonian_is_rejected():
    """A transverse field breaks Sz; no expansion can rescue it."""
    n = 6
    sc = spinchain.Spin_Chain([2] * n)
    h = sum(sc.Sz[i] * sc.Sz[i + 1] for i in range(n - 1)) \
        + sum(0.3 * sc.Sx[i] for i in range(n))
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    with pytest.raises(ValueError):
        sc.gs_energy()


def test_a_rejected_request_leaves_the_chain_untouched():
    """Switching sector rebuilds the site set, so a request that turns out
    to be impossible must roll back rather than leave the chain half
    switched into a sector whose every later call would fail."""
    n = 8
    fc, h, _ = tV_chain(n)
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=3)
    e3 = fc.gs_energy()
    with pytest.raises(ValueError):
        fc.set_conserved_sector(Nf=99)
    assert fc.conserved_sector == {"Nf": 3}
    assert fc.gs_energy() == pytest.approx(e3, abs=DMRG_TOL)


def test_invalid_sector_requests_raise():
    n = 6
    fc, h, _ = tV_chain(n)
    fc.set_hamiltonian(h)
    with pytest.raises(ValueError, match="empty"):
        fc.set_conserved_sector(Nf=99)  # unreachable target
    with pytest.raises(ValueError):
        fc.set_conserved_sector(Sz=0)  # spinless fermions carry no Sz
    with pytest.raises(ValueError):
        fc.set_conserved_sector(Nq=1)  # not a quantum number at all
    with pytest.raises(ValueError):
        fc.set_conserved_sector(Nf=1.5)  # not an integer


def test_ed_answers_the_sector_and_backends_without_qns_still_refuse():
    """ED has quantum numbers of its own now (a charge is diagonal in its
    product basis, so a sector is a submatrix -- edtk/edchain.py), so a
    sector-mode chain answered by ED returns the *sector's* ground state
    instead of refusing. The solvers that have none -- DMRG on
    itensor_version=2 -- must still refuse rather than silently answering
    with the global one."""
    n = 6
    nf = 5  # deliberately not the filling that minimizes the energy
    fc, h, number = tV_chain(n)
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=nf)
    e_ed = fc.gs_energy(mode="ED")
    assert e_ed == pytest.approx(fc.gs_energy(), abs=DMRG_TOL)  # ED == v3
    assert e_ed == pytest.approx(ed_sector_energy(fc, h, number, nf),
                                 abs=DMRG_TOL)
    fc_global, h_global, _ = tV_chain(n)
    fc_global.set_hamiltonian(h_global)
    # ...and it is emphatically not the unconstrained answer
    assert e_ed > fc_global.gs_energy(mode="ED") + 1e-3
    fc2, h2, _ = tV_chain(n)
    fc2.setup_cpp(version=2)
    with pytest.raises(NotImplementedError):
        fc2.set_conserved_sector(Nf=3)
    # ...unless the chain says up front that ED is what will answer
    fc2.mode = "ED"
    fc2.set_hamiltonian(h2)
    fc2.set_conserved_sector(Nf=nf)
    assert fc2.gs_energy(mode="ED") == pytest.approx(e_ed, abs=DMRG_TOL)


def test_switching_to_the_python_backend_keeps_the_sector():
    """itensor_version="python" does have quantum numbers (it grades its
    site indices and penalizes charge excursions instead of storing blocks
    -- see pyitensor/sector.py), so switching a sector-mode chain to it is
    allowed, and must carry the sector across rather than silently
    dropping it."""
    n, nf = 8, 3
    fc, h, number = tV_chain(n)
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=nf)
    e_v3 = fc.gs_energy()
    fc.setup_python()
    assert fc.conserved_sector == {"Nf": nf}
    assert fc.gs_energy() == pytest.approx(e_v3, abs=DMRG_TOL)
    assert fc.vev(number).real == pytest.approx(nf, abs=1e-8)


def test_dense_only_algorithms_refuse_instead_of_aborting():
    """METTS and TEBD assemble tensors by hand (dense links, bond gates
    summed before their fluxes agree). Under QN indices ITensor does not
    fail cleanly there -- it calls abort() -- so these paths must refuse
    up front. TDVP, the default time-evolution method, does work."""
    n = 6
    sc, h, _ = heisenberg_chain(n)
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    sc.gs_energy()

    with pytest.raises(ValueError, match="conserved-sector mode"):
        sc.metts_vev(sc.Sz[0], T=1.0, nsamples=1, nwarmup=1)

    sc.tevol_method = "TEBD"
    with pytest.raises(ValueError, match="conserved-sector mode"):
        sc.get_dynamical_correlator(name=(sc.Sz[0], sc.Sz[0]), submode="TD",
                                    es=np.linspace(-1.0, 3.0, 8))

    sc.tevol_method = "TDVP"
    _, spectrum = sc.get_dynamical_correlator(name=(sc.Sz[0], sc.Sz[0]),
                                              submode="TD", nt=50,
                                              es=np.linspace(-1.0, 3.0, 8))
    assert np.all(np.isfinite(spectrum))


def test_sector_survives_a_clone():
    """clone()/deepcopy build a fresh session; it has to be told about the
    sector again or the clone would search the whole Hilbert space."""
    n = 8
    fc, h, number = tV_chain(n)
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=5)
    e = fc.gs_energy()
    clone = fc.clone()
    assert clone.conserved_sector == {"Nf": 5}
    assert clone.gs_energy() == pytest.approx(e, abs=DMRG_TOL)


def test_changing_sector_between_calls_actually_re_solves():
    """The session caches its energy across a skipped Hamiltonian re-send,
    so the sector has to be part of groundstate.py's send-cache key."""
    n = 8
    fc, h, _ = tV_chain(n)
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=3)
    e3 = fc.gs_energy()
    fc.set_conserved_sector(Nf=6)
    e6 = fc.gs_energy()
    assert abs(e3 - e6) > 1.0


# -- itensor_version="julia_live" ------------------------------------------
#
# The same API on the live Julia backend, with ITensors.jl's QN site
# indices (mpsjulialive/sector.py). Every solve starts from an unseeded
# random MPS in the sector, so the energies are checked on more than one
# fresh start.

from _helpers import julia_live_param  # noqa: E402

JL = [julia_live_param()]


def _jl(chain):
    chain.setup_julia()
    return chain


def _julia_has_electron_sites():
    """True once mpsjulialive/sites.jl builds spinful (code 1) sites"""
    from dmrgpy.mpsjulialive.juliasession import Main, to_julia_strvec
    try:
        Main.get_sites(to_julia_strvec(["1", "1"]))
    except Exception:
        return False
    return True


@pytest.mark.parametrize("version", JL)
@pytest.mark.parametrize("nf", [0, 1, 3, 6, 8])
def test_julia_live_fermion_number_sector_matches_ed(version, nf):
    fc, h, number = tV_chain(8)
    _jl(fc)
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=nf)
    ref = ed_sector_energy(fc, h, number, nf)
    for _ in range(2):  # two random starts
        fc.restart()
        assert fc.gs_energy() == pytest.approx(ref, abs=DMRG_TOL)
        assert fc.vev(number).real == pytest.approx(nf, abs=1e-8)


@pytest.mark.parametrize("version", JL)
@pytest.mark.parametrize("two_sz", [-6, 0, 2, 8])
def test_julia_live_total_sz_sector_matches_ed(version, two_sz):
    sc, h, sz = heisenberg_chain(8)
    _jl(sc)
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=two_sz)
    ref = ed_sector_energy(sc, h, sz, two_sz / 2.0)
    for _ in range(2):
        sc.restart()
        assert sc.gs_energy() == pytest.approx(ref, abs=DMRG_TOL)
        assert sc.vev(sz).real == pytest.approx(two_sz / 2.0, abs=1e-8)


@pytest.mark.parametrize("version", JL)
def test_julia_live_higher_spin_sz_sectors_match_ed(version):
    """S=3/2, 2 and 5/2 sites carry Sz on julia_live too (the QN spaces of
    sites_custom.jl): sectors of short mixed chains against ED restricted
    to them, a Heisenberg coupling on S=2 and S=1/2 sites and an
    Sz-diagonal model on S=3/2 and S=5/2 (their XY coupling is in
    test_xy_coupling_of_large_spins_in_a_sector)."""
    sc = spinchain.Spin_Chain(["S=2", "S=1/2", "S=2", "S=1/2"])
    h = 0
    for i in range(3):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] \
              + 1.3*sc.Sz[i]*sc.Sz[i+1]
    h = h + 0.2*sc.Sz[0]*sc.Sz[0]
    cases = [(sc, h, (-10, -2, 0, 4))]   # 2Sz is even here, up to 10
    sd = spinchain.Spin_Chain(["S=3/2", "S=5/2", "S=3/2"])
    hd = sd.Sz[0]*sd.Sz[1] + 0.7*sd.Sz[1]*sd.Sz[2] + 0.3*sd.Sz[1]*sd.Sz[1] \
         - 0.1*sd.Sz[2]
    cases.append((sd, hd, (-11, -1, 3)))  # 2Sz is odd here, up to 11
    for chain, ham, sectors in cases:
        sz = sum(chain.Sz)
        _jl(chain)
        chain.set_hamiltonian(ham)
        for two_sz in sectors:
            chain.set_conserved_sector(Sz=two_sz)
            ref = ed_sector_energy(chain, ham, sz, two_sz / 2.0)
            assert chain.gs_energy() == pytest.approx(ref, abs=DMRG_TOL)
            assert chain.vev(sz).real == pytest.approx(two_sz / 2.0, abs=1e-8)
        # the last sector's state, promoted to the dense sites, keeps its
        # Sz and its energy, and a non-conserving operator is legal again
        e = chain.gs_energy()
        chain.promote_to_dense()
        assert not chain.conserved_sector
        assert chain.vev(sz).real == pytest.approx(sectors[-1] / 2.0,
                                                   abs=1e-8)
        assert chain.vev(ham).real == pytest.approx(e, abs=1e-8)
        chain.vev(chain.Sx[0])


@pytest.mark.parametrize("version", JL)
def test_julia_live_lowest_sector_is_the_ground_state(version):
    n = 6
    fc, h, number = tV_chain(n)
    _jl(fc)
    fc.set_hamiltonian(h)
    e_ed = fc.gs_energy(mode="ED")
    energies = []
    for nf in range(n + 1):
        fc.set_conserved_sector(Nf=nf)
        energies.append(fc.gs_energy())
    assert min(energies) == pytest.approx(e_ed, abs=DMRG_TOL)
    fc.set_conserved_sector()
    assert fc.gs_energy() == pytest.approx(e_ed, abs=DMRG_TOL)


@pytest.mark.parametrize("version", JL)
def test_julia_live_excited_states_stay_inside_the_sector(version):
    n = 8
    sc, h, sz = heisenberg_chain(n)
    _jl(sc)
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    got = np.sort(np.array(sc.get_excited(n=3)).real)
    ed = sc.get_ED_obj()
    H = np.array(MO2matrix(h, ed).todense())
    S = np.array(MO2matrix(sz, ed).todense())
    sel = np.abs(np.diag(S).real) < 1e-9
    want = np.linalg.eigvalsh(H[np.ix_(sel, sel)])[:3]
    assert got == pytest.approx(want, abs=1e-5)


@pytest.mark.parametrize("version", JL)
def test_julia_live_conserving_observables_work_and_others_raise(version):
    sc, h, sz = heisenberg_chain(8)
    _jl(sc)
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    sc.gs_energy()
    assert sc.vev(sc.Sz[0] * sc.Sz[1]).real == pytest.approx(
        sc.vev(sc.Sz[6] * sc.Sz[7]).real, abs=1e-6)
    with pytest.raises(ValueError, match="Sz=2|Sz=-2|definite charge"):
        sc.vev(sc.Sx[0])


@pytest.mark.parametrize("version", JL)
def test_julia_live_sector_kpm_correlator_matches_ed(version):
    """The in-sector KPM correlator runs on QN sites (the naive MPO
    application of sites_qn.jl) and on the sector's own band window. For
    even n the Sz=0 sector holds the global ground state, and its highest
    state is the Sz=0 member of the ferromagnetic multiplet, so the curve
    is the ED KPM curve of the same chain with no sector, at the same es
    and delta. Its integral is <Sz_0^2> = 1/4."""
    n, delta = 8, 0.1
    es = np.linspace(-1.0, 7.0, 801)
    sc, h, _ = heisenberg_chain(n)
    _jl(sc)
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    ref = spinchain.Spin_Chain([2] * n)
    ref.set_hamiltonian(h)
    _, ye = ref.get_dynamical_correlator(mode="ED", submode="KPM",
                                         name=(ref.Sz[0], ref.Sz[0]),
                                         es=es, delta=delta)
    ye = np.asarray(ye).real
    for _ in range(2):  # two random starts
        sc.restart()
        _, y = sc.get_dynamical_correlator(name=(sc.Sz[0], sc.Sz[0]),
                                           es=es, delta=delta)
        y = np.asarray(y)
        assert np.max(np.abs(y.imag)) < 1e-8
        assert np.max(np.abs(y.real - ye)) < 1e-3 * np.max(np.abs(ye))
        assert np.trapezoid(y.real, es) == pytest.approx(0.25, abs=2e-3)


@pytest.mark.parametrize("version", JL)
def test_julia_live_long_chain_witness_is_not_a_basis_state(version):
    """Past 24 sites is_hermitian() probes with maxm=1. In a sector the
    witness has to stay a random in-sector state and not become the
    in-sector product state, on which an exchange between two equal spins
    reads 0, and a non-Hermitian H would then go to Hermitian DMRG."""
    from dmrgpy.operatornames import name2MO
    n = 26
    sc, h, sz = heisenberg_chain(n)
    _jl(sc)
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    plan = sc._jl_sector_plan
    Sp, Sm = name2MO("Sp", sc), name2MO("Sm", sc)
    same = [j for j in range(1, n) if plan[j] == plan[0]]
    for j in (same[0], same[-1]):  # the nearest and the farthest equal spin
        assert not sc.is_hermitian(h + 1j * (Sp[0] * Sm[j] + Sm[0] * Sp[j]))
    assert sc.is_hermitian(h)
    sc.maxm = 1
    wf = sc.random_state()
    sc.maxm = 30
    assert wf.dot(wf).real == pytest.approx(1.0, abs=1e-8)
    assert wf.dot(sz * wf).real == pytest.approx(0.0, abs=1e-8)
    # every <Sz_k> is +-1/2 on a basis state
    szk2 = sum(abs(wf.dot(sc.Sz[k] * wf)) ** 2 for k in range(n))
    assert szk2 < 0.99 * n / 4


@pytest.mark.parametrize("version", JL)
def test_julia_live_random_state_is_inside_the_sector(version):
    """random_state() is the witness of is_hermitian()'s probe, so it has to
    work on the QN site set, where ITensors needs an in-sector state"""
    sc, h, sz = heisenberg_chain(6)
    _jl(sc)
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=2)
    for _ in range(2):
        wf = sc.random_state()
        assert wf.dot(wf).real == pytest.approx(1.0, abs=1e-8)
        assert wf.dot(sz * wf).real == pytest.approx(1.0, abs=1e-8)
    assert sc.is_hermitian(h)
    assert not sc.is_hermitian(h + 1j * sc.Sz[0])


@pytest.mark.parametrize("version", JL)
def test_julia_live_non_conserving_hamiltonian_is_rejected(version):
    n = 6
    sc = _jl(spinchain.Spin_Chain([2] * n))
    h = sum(sc.Sz[i] * sc.Sz[i + 1] for i in range(n - 1)) \
        + sum(0.3 * sc.Sx[i] for i in range(n))
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=0)
    with pytest.raises(ValueError):
        sc.gs_energy()


@pytest.mark.parametrize("version", JL)
def test_julia_live_invalid_and_rejected_requests(version):
    fc, h, _ = tV_chain(8)
    _jl(fc)
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=3)
    e3 = fc.gs_energy()
    with pytest.raises(ValueError, match="empty"):
        fc.set_conserved_sector(Nf=99)
    assert fc.conserved_sector == {"Nf": 3}
    assert fc.gs_energy() == pytest.approx(e3, abs=DMRG_TOL)
    # the state kept is still on the chain's site set: operators reach it
    assert fc.vev(sum(fc.N)).real == pytest.approx(3, abs=1e-8)
    with pytest.raises(ValueError):
        fc.set_conserved_sector(Sz=0)  # spinless fermions carry no Sz
    with pytest.raises(ValueError):
        fc.set_conserved_sector(Nq=1)
    with pytest.raises(ValueError):
        fc.set_conserved_sector(Nf=1.5)
    assert fc.conserved_sector == {"Nf": 3}
    assert fc.vev(sum(fc.N)).real == pytest.approx(3, abs=1e-8)


@pytest.mark.parametrize("version", JL)
def test_julia_live_sector_survives_a_clone_and_a_switch(version):
    fc, h, number = tV_chain(8)
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=5)
    ref = ed_sector_energy(fc, h, number, 5)
    _jl(fc)  # switching onto julia_live keeps the sector
    assert fc.conserved_sector == {"Nf": 5}
    assert fc.gs_energy() == pytest.approx(ref, abs=DMRG_TOL)
    clone = fc.clone()
    assert clone.conserved_sector == {"Nf": 5}
    assert clone.gs_energy() == pytest.approx(ref, abs=DMRG_TOL)
    # the clone shares the original's indices, so their states contract
    assert abs(fc.get_gs().dot(clone.get_gs())) == pytest.approx(1.0, abs=1e-6)
    fc.set_conserved_sector(Nf=2)
    assert fc.gs_energy() == pytest.approx(
        ed_sector_energy(fc, h, number, 2), abs=DMRG_TOL)


@pytest.mark.parametrize("version", JL)
def test_julia_live_hubbard_conserves_a_chosen_subset(version):
    if not _julia_has_electron_sites():
        pytest.skip("needs package C's code-1 (Electron) sites on julia_live")
    n = 4
    hc = _jl(fermionchain.Spinful_Fermionic_Chain_Native(n))
    # the default schedule stops 7e-6 above ED here; 40 sweeps reach 1e-14
    hc.maxm, hc.nsweeps = 64, 40
    h = 0
    for i in range(n - 1):
        for c, cdag in [(hc.Cup, hc.Cdagup), (hc.Cdn, hc.Cdagdn)]:
            h = h + cdag[i] * c[i + 1] + cdag[i + 1] * c[i]
    h = h + sum(4.0 * hc.Nup[i] * hc.Ndn[i] for i in range(n))
    hflip = h + sum(0.3 * (hc.Cdagup[i] * hc.Cdn[i] + hc.Cdagdn[i] * hc.Cup[i])
                    for i in range(n))
    ntot = sum(hc.Ntot)
    szop = sum(hc.Nup) + (-1) * sum(hc.Ndn)
    hc.set_hamiltonian(hflip)
    hc.set_conserved_sector(Nf=n)
    assert hc.gs_energy() == pytest.approx(
        ed_sector_energy(hc, hflip, ntot, n), abs=DMRG_TOL)
    hc.set_conserved_sector(Nf=n, Sz=0)
    with pytest.raises(ValueError):
        hc.gs_energy()
    hc.set_hamiltonian(h)
    hc.set_conserved_sector(Nf=n, Sz=2)
    ed = hc.get_ED_obj()
    H = np.array(MO2matrix(h, ed).todense())
    dn = np.diag(np.array(MO2matrix(ntot, ed).todense())).real
    dz = np.diag(np.array(MO2matrix(szop, ed).todense())).real
    sel = (np.abs(dn - n) < 1e-9) & (np.abs(dz - 2) < 1e-9)
    ref = float(np.linalg.eigvalsh(H[np.ix_(sel, sel)])[0])
    assert hc.gs_energy() == pytest.approx(ref, abs=DMRG_TOL)


@pytest.mark.parametrize("version", [
    pytest.param(3, marks=pytest.mark.skipif(not cppext.available(3),
                                             reason="needs itensor_version=3")),
    "python"])
def test_a_sector_that_fixes_only_nf_reaches_every_sz(version):
    """A sector that fixes Nf alone, on a Hubbard chain whose H also
    conserves S^z, must give the lowest state over every S^z. The start was
    a sum of permutations of one product state, all with its S^z, so the
    solve could not leave it: on v3, one draw in three returned -1.42009
    (the lowest state of another S^z) for the exact -2.22009. The start now
    varies every quantity the sector does not fix."""
    n = 3
    ref = None
    for seed in range(4):
        np.random.seed(seed)
        fc = fermionchain.Spinful_Fermionic_Chain_Native(n)
        if version == "python":
            fc.setup_python()
        else:
            fc.setup_cpp(version=version)
        h = 0
        for i in range(n - 1):
            h = h + fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1]
        h = h + h.get_dagger()
        for i in range(n):
            h = h + 2.0*fc.Nup[i]*fc.Ndn[i] + 0.4*(fc.Nup[i] - fc.Ndn[i])
        fc.set_hamiltonian(h)
        fc.maxm, fc.nsweeps = 30, 10
        fc.set_conserved_sector(Nf=3)
        if ref is None:
            ref = fc.gs_energy(mode="ED")
        assert fc.gs_energy() == pytest.approx(ref, abs=1e-8)


@pytest.mark.parametrize("version", [
    pytest.param(3, marks=pytest.mark.skipif(
        not cppext.available(3), reason="v3 not compiled")), "python"] + JL)
def test_xy_coupling_of_large_spins_in_a_sector(version):
    """Spins 3/2 and 5/2 with an XY coupling, a Dzyaloshinskii-Moriya term
    and an anisotropy, in the sector one flip below the polarized state
    and at the lowest Sz, against ED in the sector"""
    sc = spinchain.Spin_Chain(["S=3/2", "S=5/2", "S=1/2", "S=3/2"])
    if version == "julia_live": _jl(sc)
    elif version == "python": sc.setup_python()
    else: sc.setup_cpp(version=version)
    h = 0
    for i in range(3):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
        h = h + 0.4*sc.Sz[i]*sc.Sz[i+1] - 0.3*sc.Sz[i]*sc.Sz[i]
        h = h + 0.2*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
    sc.set_hamiltonian(h)
    for sz in (10, 0):
        sc.set_conserved_sector(Sz=sz)
        assert sc.gs_energy() == pytest.approx(sc.gs_energy(mode="ED"),
                                               abs=1e-6)
