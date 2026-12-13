"""Coverage for Infinite_Many_Body_Chain / Infinite_Spin_Chain (iDMRG,
pyitensor/idmrg.py, or mpscpp3/chain_session.h's Chain::idmrg_ground_state
for itensor_version=3) -- see infinitechain.py's own docstring for the
L/C/R-suffixed Hamiltonian convention this exercises. Most tests below run
only the default itensor_version="python" backend; the
test_itensor_version3_* tests near the end of this file are the only ones
exercising the ITensor v3 C++ backend, skipped automatically if mpscpp3
isn't compiled.

There is no ED oracle for a genuinely infinite system, so these tests
cross-check via: the exact Bethe-ansatz Heisenberg energy density
(1/4 - ln(2)), a model-agnostic self-consistency identity (<H_uc> must
equal n_uc*e0_density by translational invariance, independent of
whether the *value* of e0_density itself is even known in closed form),
and a finite-chain-size extrapolation cross-check via ED (mode="ED",
so this needs no compiled C++ backend).

n_uc>=3 is out of scope for now (Infinite_Many_Body_Chain's constructor
raises NotImplementedError -- see its own docstring and idmrg.py's
module docstring for why), so only n_uc in {1, 2} is exercised here.
"""
import numpy as np
import pytest

from dmrgpy import cppext
from dmrgpy import infinitechain
from dmrgpy import spinchain
from dmrgpy.pyitensor import idmrg


def _converged_uniform_chain(n_uc, maxm=40, maxiter=200, etol=1e-9, itensor_version="python"):
    spins = ["1/2"] * n_uc
    ic = infinitechain.Infinite_Spin_Chain(spins, itensor_version=itensor_version)
    ic.gs_method = "idmrg"
    terms = []
    for i in range(n_uc - 1):
        terms.append(ic.SxC[i] * ic.SxC[i + 1] + ic.SyC[i] * ic.SyC[i + 1]
                     + ic.SzC[i] * ic.SzC[i + 1])
    terms.append(ic.SxC[n_uc - 1] * ic.SxR[0] + ic.SyC[n_uc - 1] * ic.SyR[0]
                 + ic.SzC[n_uc - 1] * ic.SzR[0])
    h = terms[0]
    for t in terms[1:]:
        h = h + t
    ic.maxm = maxm
    ic.maxiter = maxiter
    ic.etol = etol
    ic.set_hamiltonian(h)
    ic.gs_energy()
    return ic, h


def test_n_uc2_dimerized_chain_matches_finite_size_extrapolation():
    """A dimerized (alternating strong/weak bond) n_uc=2 chain, cross-
    checked against a finite-size ED extrapolation: two different large
    open chains' total ground-state energies, differenced and divided by
    the site-count difference, cancel boundary effects to leading order
    and converge to the bulk energy density."""
    j_strong, j_weak = 1.0, 0.4

    ic = infinitechain.Infinite_Spin_Chain(["1/2", "1/2"])
    ic.gs_method = "idmrg"
    h = (j_strong * (ic.SxC[0] * ic.SxC[1] + ic.SyC[0] * ic.SyC[1] + ic.SzC[0] * ic.SzC[1])
         + j_weak * (ic.SxC[1] * ic.SxR[0] + ic.SyC[1] * ic.SyR[0] + ic.SzC[1] * ic.SzR[0]))
    ic.maxm = 40
    ic.maxiter = 200
    ic.etol = 1e-9
    ic.set_hamiltonian(h)
    density = ic.gs_energy()
    assert ic.converged

    def finite_energy(n_sites):
        sc = spinchain.Spin_Chain(["1/2"] * n_sites)
        hf = 0
        for i in range(n_sites - 1):
            j = j_strong if i % 2 == 0 else j_weak
            hf = hf + j * (sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
                           + sc.Sz[i] * sc.Sz[i + 1])
        sc.set_hamiltonian(hf)
        return sc.gs_energy(mode="ED")

    n1, n2 = 12, 16
    e1, e2 = finite_energy(n1), finite_energy(n2)
    extrapolated_density = (e2 - e1) / (n2 - n1)
    assert density == pytest.approx(extrapolated_density, abs=5e-3)


def test_n_uc_above_2_is_constructible_and_idmrg_still_rejects_it():
    """Construction no longer rejects a big cell: gs_method="vumps" (the
    default) handles any n_uc via the sequential multi-site algorithm. The
    restriction now lives with the algorithm that actually has it -- the
    growing algorithm's micro-step pairing, which is only adjacent for
    n_uc<=2 -- so gs_method="idmrg" must still refuse."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2", "1/2", "1/2"])
    assert ic.n_uc == 3
    ic.gs_method = "idmrg"
    ic.set_hamiltonian(ic.SzC[0] * ic.SzC[1] + ic.SzC[1] * ic.SzC[2]
                        + ic.SzC[2] * ic.SzR[0])
    with pytest.raises(NotImplementedError):
        ic.gs_energy()


def test_itensor_version_other_than_python_or_3_not_implemented():
    """itensor_version=3 (the ITensor v3 C++ backend) is implemented -- see
    the itensor_version3_* tests below; 2 (no mpscpp2 iDMRG port) is not.
    "julia_live" has a native Julia VUMPS ground state with vev/correlator
    (tests/test_infinite_chain_julia_live.py) and nothing else: every other
    gs_method, cell or method raises NotImplementedError before any Julia
    is started, so this part needs no Julia toolchain."""
    with pytest.raises(NotImplementedError):
        infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=2)
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version="julia_live")
    ic.set_hamiltonian(ic.SzC[0] * ic.SzR[0] + ic.SxC[0])
    ic.gs_method = "idmrg"
    for call in (ic.gs_energy, lambda: ic.vev("Sz", 0),
                 lambda: ic.correlator("Sz", 0, "Sz", 1)):
        with pytest.raises(NotImplementedError, match="julia_live"):
            call()
    ic.gs_method = "vumps"
    for call in (lambda: ic.excitation_energies(0.0),
                 lambda: ic.excitation_gap(),
                 lambda: ic.spectral_weights("Sz", 0.0),
                 lambda: ic.local_excitation_gap(),
                 lambda: ic.kpm_finite("Sz", 0, "Sz", 1, 10),
                 lambda: ic.td_dynamical_correlator("Sz", 0, "Sz", 10),
                 lambda: ic.apply_operator(ic.SxC[0]),
                 lambda: ic.overlap(ic),
                 lambda: ic.summps(ic)):
        with pytest.raises(NotImplementedError, match="julia_live"):
            call()
    # a three-site cell and a reach-2 coupling need the sequential solver
    ic3 = infinitechain.Infinite_Spin_Chain(["1/2"] * 3, itensor_version="julia_live")
    ic3.set_hamiltonian(ic3.SzC[2] * ic3.SzR[0])
    with pytest.raises(NotImplementedError, match="n_uc=3"):
        ic3.gs_energy()
    ic2 = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version="julia_live")
    ic2.set_hamiltonian(ic2.SzC[0] * ic2.get_operator("Sz", 0, group=2))
    with pytest.raises(NotImplementedError, match="reach 2"):
        ic2.gs_energy()


@pytest.mark.skipif(not cppext.available(3),
                     reason="requires the compiled mpscpp3 (ITensor v3) extension")
def test_itensor_version3_matches_python_backend():
    """Cross-backend agreement at identical (maxm, maxiter, etol, niter):
    both solvers should land on the same truncated-bond-dimension energy
    density, not just agree in the maxm->infinity limit. Confirmed directly
    to agree to ~1e-8 (well inside the 1e-6 tolerance here) and to be stable
    run over run to ~1e-8 despite iDMRG's unseeded random starting MPS.

    Unlike the energy-only version this test used to be, it now also
    compares the converged *state* -- vev and a short correlator sweep --
    which is what actually guards the three things the C++ port was long
    missing relative to pyitensor/idmrg.py (McCulloch's wavefunction
    prediction, the theta-cell unit-cell extraction, and the per-site
    energy baseline; all three are ported now, see
    Chain::idmrg_ground_state's own comment). The energy density alone
    could not: the first two are state/gauge quality and leave it alone,
    and the third is exactly compensated on both sides.

    The state comparison uses a *dimerized* (gapped) chain rather than the
    uniform critical one the energy check above uses. On a gapless chain
    at finite maxm the growing algorithm settles onto a slightly,
    arbitrarily symmetry-broken state whose residual depends on its own
    unseeded random starting MPS -- measured at <Sz> ~ +4e-4 on one
    backend against ~ -3e-4 on the other here, both legitimate
    approximations to the exact 0, but not equal to each other. That is a
    property of the model, not of either implementation; comparing two
    backends' states needs a model whose state is unique. (The correlators
    would in fact have squeaked through, since the residual enters them
    quadratically -- which is exactly why the vev comparison is the one
    worth having.)"""
    ic_py, _ = _converged_uniform_chain(2, maxm=30, maxiter=30, etol=1e-9,
                                         itensor_version="python")
    ic_v3, _ = _converged_uniform_chain(2, maxm=30, maxiter=30, etol=1e-9,
                                         itensor_version=3)
    assert ic_v3.e0 == pytest.approx(ic_py.e0, abs=1e-6)

    dim_py = _dimerized_chain_for_state_check("python")
    dim_v3 = _dimerized_chain_for_state_check(3)
    assert dim_v3.e0 == pytest.approx(dim_py.e0, abs=1e-6)
    for p in (0, 1):
        assert dim_v3.vev("Sz", p) == pytest.approx(dim_py.vev("Sz", p), abs=1e-5)
    for r in (0, 1, 2, 3):
        assert (dim_v3.correlator("Sz", 0, "Sz", r)
                == pytest.approx(dim_py.correlator("Sz", 0, "Sz", r), abs=1e-5))


def _dimerized_chain_for_state_check(itensor_version, j_strong=1.0, j_weak=0.2):
    """A gapped, moderately dimerized n_uc=2 Heisenberg chain -- the same
    model test_unit_cell_expectation_self_consistency uses, including its
    etol=1e-14 "run the full maxiter" trick (see that test's docstring)."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2", "1/2"],
                                            itensor_version=itensor_version)
    ic.gs_method = "idmrg"
    h = (j_strong * (ic.SxC[0] * ic.SxC[1] + ic.SyC[0] * ic.SyC[1]
                     + ic.SzC[0] * ic.SzC[1])
         + j_weak * (ic.SxC[1] * ic.SxR[0] + ic.SyC[1] * ic.SyR[0]
                     + ic.SzC[1] * ic.SzR[0]))
    ic.maxm, ic.maxiter, ic.etol = 8, 150, 1e-14
    ic.set_hamiltonian(h)
    ic.gs_energy()
    return ic


@pytest.mark.skipif(not cppext.available(3),
                     reason="requires the compiled mpscpp3 (ITensor v3) extension")
def test_itensor_version3_vev_and_correlator_rejects_bad_arguments():
    """vev/correlator ARE implemented on the v3 backend under
    gs_method="idmrg" now (see test_idmrg_correlator_v3.py for the value
    checks) -- what must still be rejected is out-of-range input."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=3)
    ic.gs_method = "idmrg"
    h = ic.SxC[0] * ic.SxR[0] + ic.SyC[0] * ic.SyR[0] + ic.SzC[0] * ic.SzR[0]
    ic.set_hamiltonian(h)
    with pytest.raises(ValueError):
        ic.vev("Sz", 1)
    with pytest.raises(ValueError):
        ic.correlator("Sz", 0, "Sz", -1)


# -- idmrg.imps_overlap: per-site overlap/fidelity between two converged
# infinite MPS -- see idmrg.py's own docstring for the mixed-transfer-matrix
# construction and the physical meaning of the normalized (per-site
# fidelity) vs raw (normalize=False) return value.

def test_imps_overlap_rejects_dimension_mismatch():
    """Different local Hilbert-space dimensions per sublattice (spin-1/2
    vs spin-1) is a meaningless overlap -- must raise, not silently
    contract mismatched-size physical legs."""
    ic_half = infinitechain.Infinite_Spin_Chain(["1/2"])
    ic_half.gs_method = "idmrg"
    ic_half.maxm, ic_half.maxiter, ic_half.etol = 4, 20, 1e-8
    ic_half.set_hamiltonian(ic_half.SxC[0] * ic_half.SxR[0]
                             + ic_half.SyC[0] * ic_half.SyR[0]
                             + ic_half.SzC[0] * ic_half.SzR[0])
    ic_half.gs_energy()

    ic_one = infinitechain.Infinite_Spin_Chain(["1"])
    ic_one.gs_method = "idmrg"
    ic_one.maxm, ic_one.maxiter, ic_one.etol = 4, 20, 1e-8
    ic_one.set_hamiltonian(ic_one.SxC[0] * ic_one.SxR[0]
                            + ic_one.SyC[0] * ic_one.SyR[0]
                            + ic_one.SzC[0] * ic_one.SzR[0])
    ic_one.gs_energy()

    with pytest.raises(ValueError):
        idmrg.imps_overlap(ic_half._result, ic_one._result)


# -- Regression tests for a real bug found while writing the imps_overlap
# tests above: _build_periodic_mpo wired a Hamiltonian's onsite terms onto
# the automaton's F,F self-loop instead of a direct S,F transition -- see
# that function's own docstring for the full derivation. This silently
# dropped onsite terms entirely for any bond-less Hamiltonian, and caused
# an exponential energy blow-up once at least one bond term was also
# present (both confirmed directly before the fix).

def test_onsite_field_matches_exact_solution():
    """A pure onsite (Zeeman-field) Hamiltonian with no bond term at all is
    exactly solvable (a decoupled product state at every site): the ground
    state aligns <Sz> with sign(B) (to minimize H=-B*Sz), so e0 must be
    -|B|/2 and <Sz> must be sign(B)*0.5 exactly, for either field
    direction. Before the fix, e0 stayed exactly 0 and <Sz> ~ 0 for every
    field strength tried, since W stayed block-diagonal between S and F
    with no bond term ever able to activate F -- confirmed directly."""
    for B in (5.0, -5.0, 2.0):
        ic = infinitechain.Infinite_Spin_Chain(["1/2"])
        ic.gs_method = "idmrg"
        ic.maxm, ic.maxiter, ic.etol = 4, 50, 1e-12
        ic.set_hamiltonian(-B * ic.SzC[0])
        e0 = ic.gs_energy()
        assert e0 == pytest.approx(-abs(B) / 2, abs=1e-6)
        sz = ic.vev("Sz", 0)
        assert sz.real == pytest.approx(0.5 if B > 0 else -0.5, abs=1e-6)


def test_two_point_correlator_same_site_composition_order():
    """two_point_correlator's r=0 branch must compose opname_i/opname_j in
    the same order idmrg.py's own onsite-term automaton builder
    (_classify_terms/_term_site_matrices, and through it, checked directly
    against HTerm.resolve()/MultiOperator.multiply_MO() -- see
    _term_site_matrices' own docstring) uses for an equivalent
    "opname_i[p]*opname_j[p]" term elsewhere in dmrgpy. An earlier version
    of this branch composed the opposite order (M_i @ M_j instead of
    M_j @ M_i, both in the stored (in,out) convention) -- invisible to
    every other test in this file, which all pass the *same* operator name
    twice (e.g. "Sz","Sz"), unable to distinguish the two orders for a
    commuting pair.

    Ground state: a strong field along Y gives an exact, known
    |Sy=+1/2> product state (same trick as
    test_onsite_field_matches_exact_solution) -- for this state <Sx*Sz>
    and <Sz*Sx> differ (their difference is the commutator expectation
    <[Sx,Sz]> = -i<Sy> != 0), so this is a genuine, order-sensitive check,
    with the expected value computed independently via
    idmrg._term_site_matrices (not via two_point_correlator itself)."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"])
    ic.gs_method = "idmrg"
    ic.maxm, ic.maxiter, ic.etol = 4, 50, 1e-12
    ic.set_hamiltonian(-5.0 * ic.SyC[0])
    ic.gs_energy()
    result = ic._result

    op_term = [1.0, ["Sx", 0], ["Sz", 0]]
    _, _, mats, _ = idmrg._term_site_matrices(op_term, result.sites_uc, 1)
    M = mats[0]
    cell, n_cell = idmrg._correlator_cell(result)
    Es = idmrg._transfer_matrices(cell, n_cell)
    rho_after, _ = idmrg._all_right_fixed_points(Es, n_cell)
    A = idmrg._to_array_lpr(cell[0])
    Aop = np.einsum('io,lir->lor', M, A)
    E4 = np.einsum('lpr,LpR->lLrR', Aop, np.conj(A))
    expected = idmrg._expectation(Es, E4, Es[0], rho_after[0], 0, n_cell)

    got = idmrg.two_point_correlator(result, "Sx", 0, "Sz", 0)
    assert got == pytest.approx(expected, abs=1e-8)
    swapped = idmrg.two_point_correlator(result, "Sz", 0, "Sx", 0)
    assert abs(got - swapped) > 1e-3  # confirms this case is order-sensitive


# -- kpm_finite: finite-window KPM dynamical correlator --
# (infinitechain.py's _window_hamiltonian + Infinite_Many_Body_Chain.
# kpm_finite, reusing kpmdmrg.get_dynamical_correlator /
# pyitensor/chain.py's KPM machinery verbatim on a temporary finite,
# open-boundary Many_Body_Chain -- see kpm_finite's own docstring for why
# this is a finite-window *approximation*, not an exact infinite-size
# method, and named accordingly).

def test_window_hamiltonian_matches_hand_built_finite_chain():
    """_window_hamiltonian's own construction (tiling h_intra/h_inter
    across n_window unit cells) must reproduce *exactly* the same
    Hamiltonian as hand-building the equivalent finite open chain term by
    term (the same pattern test_n_uc2_dimerized_chain_matches_finite_size_
    extrapolation already cross-checks iDMRG's own energy density
    against) -- checked via exact ED ground-state energy agreement, which
    only holds if every term (site indices, coefficients) matches
    exactly, not just approximately."""
    j_strong, j_weak = 1.0, 0.4
    ic = infinitechain.Infinite_Spin_Chain(["1/2", "1/2"])
    h = (j_strong * (ic.SxC[0] * ic.SxC[1] + ic.SyC[0] * ic.SyC[1] + ic.SzC[0] * ic.SzC[1])
         + j_weak * (ic.SxC[1] * ic.SxR[0] + ic.SyC[1] * ic.SyR[0] + ic.SzC[1] * ic.SzR[0]))
    ic.set_hamiltonian(h)

    n_window = 4  # 8 sites
    n_sites = n_window * ic.n_uc
    h_window = infinitechain._window_hamiltonian(ic._h_intra, ic._h_inter, ic.n_uc, n_window)

    sc_hand = spinchain.Spin_Chain(["1/2"] * n_sites)
    hf = 0
    for i in range(n_sites - 1):
        j = j_strong if i % 2 == 0 else j_weak
        hf = hf + j * (sc_hand.Sx[i] * sc_hand.Sx[i + 1] + sc_hand.Sy[i] * sc_hand.Sy[i + 1]
                       + sc_hand.Sz[i] * sc_hand.Sz[i + 1])
    sc_hand.set_hamiltonian(hf)
    e_hand = sc_hand.gs_energy(mode="ED")

    sc_window = spinchain.Spin_Chain(["1/2"] * n_sites)
    sc_window.set_hamiltonian(h_window)
    e_window = sc_window.gs_energy(mode="ED")

    assert e_window == pytest.approx(e_hand, abs=1e-10)


def test_kpm_finite_rejects_window_too_small_for_r():
    ic = infinitechain.Infinite_Spin_Chain(["1/2"])
    ic.set_hamiltonian(ic.SxC[0] * ic.SxR[0])
    with pytest.raises(ValueError):
        ic.kpm_finite("Sz", 0, "Sz", 10, n_window=3)


# -- td_dynamical_correlator: the actual infinite-boundary-condition
# (IBC), real-time-TDVP dynamical correlator (arXiv:1804.09163 Sec. V.1)
# -- see pyitensor/idmrg_window.py's own module docstring and
# tests/test_idmrg_window.py for the underlying construction's own
# (extensively validated) coverage; the tests here only exercise the
# public infinitechain.py wrapper itself (argument validation, gs_energy()
# auto-call, itensor_version gating), not re-derive that validation.

def test_td_dynamical_correlator_agrees_qualitatively_with_kpm_finite():
    """Cross-check the two independent dynamical-correlator approximations
    against each other, kpm_finite (open-boundary window + KPM/Chebyshev)
    and td_dynamical_correlator (IBC window + real-time TDVP), on a
    quantity where the answer is known: the local Sx,Sx spectrum of the
    transverse-field paramagnet 1.4*Sz + Sx*Sx, where Sx creates exactly
    one quasiparticle, eps(k) = 2*sqrt(0.5525 + 0.35*cos k), so the
    local line lives in the magnon band [0.9, 1.9] and at positive
    frequency only, D_n = E_n - E_0 > 0 (dynamics.py's convention). The
    two methods are not expected to agree pointwise, so the test asks
    where the weight sits: both argmax inside the band, the TD weight on
    omega < 0 small, and the two shapes correlated.

    The TD side goes through the public route at x_values=[0], i.e.
    sxt_to_skomega on a single series, so it carries that reduction's own
    conjugation. This test used to compare Sz,Sz at r=1, where kpm_finite
    (which subtracts no <A><B>) peaks on the elastic line at omega=0 and
    the TD route on a connected continuum, so it compared two different
    quantities, and it passed under both signs of omega: the infinite-
    chain S(k,omega) was mirrored, with this line at -1.115 where KPM puts
    it at +1.060, 0.943 of its weight below zero (2026-09-24b audit,
    finding 8). Measured after the fix, at these parameters: TD argmax
    +1.300, weight below zero 0.057, correlation with KPM +0.965 and with
    its mirror image -0.402. The window, delta*T = 1.8, is short on
    purpose (this is a qualitative check), which is what moves the TD
    argmax off KPM's; at delta*T = 3.6 it is at +1.120."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version="python")
    ic.gs_method = "idmrg"
    ic.maxm = 20
    ic.maxiter = 60
    ic.etol = 1e-12
    ic.niter = 30
    ic.set_hamiltonian(1.4 * ic.SzC[0] + ic.SxC[0] * ic.SxR[0])
    ic.gs_energy()

    es = np.linspace(-3.0, 3.0, 301)            # two-signed on purpose
    es_kpm, y_kpm = ic.kpm_finite("Sx", 0, "Sx", 0, n_window=12,
                                    window_chain_kwargs=dict(maxm=16, nsweeps=5),
                                    delta=0.3, es=es)
    y_kpm = np.asarray(y_kpm).real
    _ks, es_td, Skw = ic.td_dynamical_correlator(
        "Sx", 0, "Sx", n_window=8, dt=0.1, nt=60, x_values=[0],
        maxdim=30, cutoff=1e-10, niter=20, ks=[0.0], es=es, delta=0.3)
    y_td = Skw[0].real

    band = (0.9, 1.9)
    peak_kpm = es_kpm[np.argmax(y_kpm)]
    peak_td = es_td[np.argmax(y_td)]
    assert band[0] <= peak_kpm <= band[1]
    assert band[0] <= peak_td <= band[1]
    a = np.abs(y_td)
    w_neg = np.trapezoid(a[es_td < 0], es_td[es_td < 0]) / np.trapezoid(a, es_td)
    # a single Lorentzian at 1.1 of half-width 0.3 already puts 0.066 of
    # its weight on this grid below zero; the mirrored route had 0.94
    assert w_neg < 0.15
    assert np.corrcoef(y_td, y_kpm)[0, 1] > 0.8


# -- excitation_energies/excitation_gap: the tangent-space/quasiparticle
# excitation ansatz (pyitensor/idmrg_excitations.py) -- see that module's
# own docstring for the algorithm. Requires gs_method="vumps" (not the
# default "idmrg", see infinitechain.py's own class docstring): any
# converged bond dimension D>=1 is supported, including a genuinely
# entangled (D>1) ground state -- see idmrg_excitations.py's own "History"
# section for the investigation that used to make D>1 an explicit,
# rejected scope limit here.

def _polarized_xx_chain(J=1.0, h=3.0, maxm=4, maxiter=50, etol=1e-12, gs_method="idmrg"):
    """A field-polarized n_uc=1 XX chain (h > J, the XX chain's own
    saturation field) -- the ground state is the exact fully-polarized
    product state, so both iDMRG and VUMPS converge to a bond dimension
    D=1 unit cell. Exact single-magnon dispersion (free fermions via
    Jordan-Wigner): E(k) = 2*h - J*cos(k). `gs_method` defaults to
    "idmrg" (what local_excitation_gap's own tests below need);
    excitation_energies/excitation_gap's own tests pass "vumps" explicitly
    (see infinitechain.py's own class docstring for why the two features
    need different gs_method values)."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"])
    ic.gs_method = gs_method
    h_op = -J * (ic.SxC[0] * ic.SxR[0] + ic.SyC[0] * ic.SyR[0]) - 2 * h * ic.SzC[0]
    ic.maxm, ic.maxiter, ic.etol = maxm, maxiter, etol
    ic.set_hamiltonian(h_op)
    ic.gs_energy()
    return ic


def test_excitation_energies_matches_exact_xx_dispersion():
    """The exact ground state here is a product state, so it is represented
    exactly at bond dimension D=1 -- which is what `maxm=1` asks for, and
    what makes this test deterministic.

    It used to run at the helper's default `maxm=4` and was flaky, ~33% of
    runs missing the 1e-8 tolerance; that was blamed on `vumps.py`'s
    unseeded `_random_raw_tensor`. Seeding is why the failures move around
    run to run, but it is not the cause. Measured over 40 independent runs
    at maxm=4, the ground-state energy was always excellent (|e0 error| <=
    1.8e-9) while the excitation error ranged over six orders of magnitude,
    up to 1.6e-3 -- an amplification of ~1e6. Sweeping the bond dimension
    isolates it cleanly (12 runs each): maxm=1 and 2 never failed (worst
    error 1.8e-15 and 1.8e-10), maxm=4 failed 2/12, maxm=8 failed 10/12,
    with e0 staying <= 8e-10 throughout. Padding an exactly-D=1 state out to
    larger D leaves near-null directions in the bond space, and the
    excitation ansatz's (1-E)-type inverses are ill-conditioned there.

    So this asks for the bond dimension the state actually needs, which is
    both deterministic (30/30 runs within 1.8e-15) and a fair test of what
    it claims to test -- the magnon dispersion formula, not VUMPS's
    behaviour when over-parameterized. That behaviour is a real limitation
    and is pinned separately by
    test_excitation_accuracy_degrades_with_redundant_bond_dimension."""
    J, h = 1.0, 3.0
    ic = _polarized_xx_chain(J, h, maxm=1, gs_method="vumps")
    for k in np.linspace(0, 2 * np.pi, 9, endpoint=False):
        exact = 2 * h - J * np.cos(k)
        got = ic.excitation_energies(k, n=1)[0]
        assert got == pytest.approx(exact, abs=1e-8)


def test_redundant_bond_dimension_no_longer_costs_excitation_accuracy():
    """Representing an exactly-D=1 state at a larger bond dimension used to
    cost excitation accuracy catastrophically. It no longer does, and this
    test pins the fix rather than the defect.

    History, because the reversal is the point. This test previously
    asserted the OPPOSITE -- that `maxm=8` had to be at least a thousand
    times worse than `maxm=1` -- and its own docstring said "if someone
    fixes the conditioning, this test fails and should be updated to say
    so". That is exactly what happened. Measured over 12 runs at each bond
    dimension, the worst excitation error used to be 1.8e-15 (maxm=1),
    1.8e-10 (maxm=2), 1.7e-7 (maxm=4), 3.5e-3 (maxm=8), while |e0 error|
    stayed <= 8e-10 throughout -- and that ~1e12 spread was the real cause
    of a ~33% flake in the two exact-dispersion tests above.

    The diagnosis recorded at the time -- "the mechanism is conditioning,
    not convergence", padding leaving near-null bond directions that the
    excitation ansatz's (1-E)-type inverses amplify -- was only half right.
    The amplification is real and still there, but what it was amplifying
    was CONVERGENCE error in the VUMPS state itself: `_lanczos_ground_state`
    stopped on the lowest Ritz *value*, which for a Hermitian operator caps
    the eigenVECTOR at the square root of that tolerance, i.e. ~1e-6. Once
    the VUMPS solves run under the Ritz *residual* criterion instead (see
    `pyitensor/vumps.py` and `_lanczos_ground_state`'s own docstring) the
    state is converged to machine precision, and a bounded amplification of
    machine precision is still machine precision. Re-measured over 5 runs
    each, worst excitation error: 8.9e-16 (maxm=1), 2.1e-12 (maxm=2),
    1.4e-13 (maxm=4), 2.9e-13 (maxm=8), 2.1e-12 (maxm=16) -- no longer
    monotonic in maxm, which is itself the signature that the dominant
    error term changed.

    Asserted as a flat bound across the whole range rather than as a
    comparison between two bond dimensions: there is no longer a
    degradation to compare against, and a bound is what a future regression
    would actually violate."""
    J, h = 1.0, 3.0

    def worst_error(maxm):
        ic = _polarized_xx_chain(J, h, maxm=maxm, gs_method="vumps")
        return max(abs(ic.excitation_energies(k, n=1)[0] - (2 * h - J * np.cos(k)))
                   for k in np.linspace(0, 2 * np.pi, 5, endpoint=False))

    # 1e-9 is ~3 orders above the worst value measured anywhere in the sweep
    # above, and ~6 orders below the 3.5e-3 this used to reach at maxm=8 --
    # loose enough not to flake on the residual run-to-run spread, tight
    # enough that a return of the old behaviour cannot slip through.
    # maxm=1 and 2 never failed, even before the fix (1.8e-15 and 1.8e-10),
    # so the two bond dimensions that did fail carry the check.
    for maxm in (4, 8):
        err = max(worst_error(maxm) for _ in range(2))
        assert err < 1e-9, (maxm, err)


def test_excitation_energies_matches_exact_tfim_dispersion_d2():
    """A genuinely entangled (D=2) ground state -- the transverse-field
    Ising chain (J=1, g=2.5, gapped paramagnetic phase), same convention
    as test_vumps.py's own `_tfim_chain` (H = -4*SxC*SxR - 2*g*SzC =
    -sigma^x sigma^x - g*sigma^z) -- reproduces the exact free-fermion
    single-magnon dispersion eps(k) = 2*sqrt(J^2+g^2-2*J*g*cos(k)) to
    within VUMPS's own D=2 convergence, cross-checked independently
    against MPSKit.jl's own D=2 result to 6 significant figures (see
    idmrg_excitations.py's own "History" section and
    docs/idmrg_excitation_mpskit_port_plan.md)."""
    J, g = 1.0, 2.5
    ic = infinitechain.Infinite_Spin_Chain(["1/2"])
    ic.gs_method = "vumps"
    ic.maxm = 2
    ic.etol = 1e-12
    ic.vumps_nrestarts = 6
    ic.set_hamiltonian(-4.0 * J * ic.SxC[0] * ic.SxR[0] - 2.0 * g * ic.SzC[0])
    ic.gs_energy()
    assert ic.converged
    for k in [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
        exact = 2 * np.sqrt(J ** 2 + g ** 2 - 2 * J * g * np.cos(k))
        got = ic.excitation_energies(k, n=1)[0]
        assert got.real == pytest.approx(exact, abs=2e-3)


def test_excitation_energies_gs_method_idmrg_not_implemented():
    """excitation_energies/excitation_gap need VUMPSResult's own mixed-
    gauge {AL,AR,C,GL,GR} -- the default gs_method="idmrg" (the growing
    algorithm) has no equivalent, so it is rejected explicitly rather than
    silently misused."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"])
    ic.gs_method = "idmrg"
    ic.set_hamiltonian(ic.SxC[0] * ic.SxR[0] + ic.SyC[0] * ic.SyR[0] - 2.0 * ic.SzC[0])
    with pytest.raises(NotImplementedError):
        ic.excitation_gap()


# -- local_excitation_gap: the "local superblock gap" (pyitensor/idmrg.py's
# local_excitation_gap) -- a cheap, cruder alternative to excitation_gap
# above: re-diagonalizes the growing algorithm's own final 2-site effective
# Hamiltonian for its second-lowest eigenvalue instead of only its ground
# state. Unlike excitation_gap, it has no momentum label and does not
# require D=1 -- but is correspondingly less accurate (confirmed below: an
# exact ~10% overestimate on the one case an exact answer is available for).

def test_local_excitation_gap_matches_finite_size_dimerized_gap():
    """A genuinely entangled (D>1) ground state -- exactly the case
    excitation_gap cannot handle yet -- cross-checked against a large
    finite open chain's own ED gap (get_gap(mode="ED")), reusing the same
    dimerized model test_n_uc2_dimerized_chain_matches_finite_size_
    extrapolation already validates its own (energy-density) number
    against. Measured directly: local_excitation_gap=0.7631 vs. a finite
    open chain's own ED gap of 0.7591 (n=16 sites) -- well within the
    generous absolute tolerance below, which allows for the finite-size
    drift of the ED reference itself (0.7704 at n=12, 0.7591 at n=16)."""
    j_strong, j_weak = 1.0, 0.4
    ic = infinitechain.Infinite_Spin_Chain(["1/2", "1/2"])
    ic.gs_method = "idmrg"
    h = (j_strong * (ic.SxC[0] * ic.SxC[1] + ic.SyC[0] * ic.SyC[1] + ic.SzC[0] * ic.SzC[1])
         + j_weak * (ic.SxC[1] * ic.SxR[0] + ic.SyC[1] * ic.SyR[0] + ic.SzC[1] * ic.SzR[0]))
    ic.maxm, ic.maxiter, ic.etol = 40, 200, 1e-9
    ic.set_hamiltonian(h)
    ic.gs_energy()
    assert ic.converged
    local_gap = ic.local_excitation_gap()

    sc = spinchain.Spin_Chain(["1/2"] * 16)
    hf = 0
    for i in range(15):
        j = j_strong if i % 2 == 0 else j_weak
        hf = hf + j * (sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
                       + sc.Sz[i] * sc.Sz[i + 1])
    sc.set_hamiltonian(hf)
    finite_gap = sc.get_gap(mode="ED")

    assert local_gap == pytest.approx(finite_gap, abs=0.05)


def test_local_excitation_gap_itensor_version3_requires_gs_method_idmrg():
    """window=0 IS implemented on the v3 C++ backend now
    (Chain::idmrg_local_excitation_gap, see
    test_idmrg_correlator_v3.py's own value check) -- but, exactly like
    the pyitensor backend, only under gs_method="idmrg": the growing
    algorithm's final local superblock is what gets re-diagonalized, and
    VUMPS never produces one."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=3)
    ic.gs_method = "vumps"
    ic.set_hamiltonian(ic.SxC[0] * ic.SxR[0] + ic.SyC[0] * ic.SyR[0] - 2.0 * ic.SzC[0])
    with pytest.raises(NotImplementedError):
        ic.local_excitation_gap()


def _tfim_chain(J=1.0, h=2.0, maxm=12, maxiter=200, etol=1e-10):
    """A gapped (paramagnetic-phase, h>J), n_uc=1 transverse-field Ising
    chain -- unlike _polarized_xx_chain, the ground state is genuinely
    entangled (D>1), giving local_excitation_gap_windowed something
    nontrivial to work with. H = -4J*Sx_i*Sx_{i+1} - 2h*Sz_i (the 4/2
    factors convert dmrgpy's spin-1/2 S operators into Pauli matrices,
    sigma=2S, matching the textbook TFIM convention H = -J*sigmax*sigmax
    - h*sigmaz)."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"])
    ic.gs_method = "idmrg"
    h_op = -4 * J * ic.SxC[0] * ic.SxR[0] - 2 * h * ic.SzC[0]
    ic.maxm, ic.maxiter, ic.etol = maxm, maxiter, etol
    ic.set_hamiltonian(h_op)
    ic.gs_energy()
    return ic


# -- local_excitation_gap(window=...) / idmrg.local_excitation_gap_windowed:
# widens the local diagonalization block with real, free physical sites on
# each side instead of just re-diagonalizing the frozen 2-site block --
# window=0 (the default) reduces to exactly local_excitation_gap above;
# window>0 measurably tightens the gap at the cost of an exponentially
# larger local Hilbert space (d**(2*window) more), and is only supported
# for n_uc=1 (see local_excitation_gap_windowed's own docstring for why
# n_uc=2 isn't handled yet).

def test_local_excitation_gap_windowed_improves_accuracy_for_polarized_xx_chain():
    """D=1 sanity check, exact answer known (see
    test_local_excitation_gap_is_approximate_for_polarized_xx_chain for the
    window=0 baseline, ~10% high): widening the window with real free sites
    converges monotonically toward the exact gap -- measured directly,
    window=0/1/2/4/6 give rel. errors of 0.10/0.038/0.020/0.0081/0.0044."""
    J, h = 1.0, 3.0
    ic = _polarized_xx_chain(J, h)
    exact_gap = 2 * h - J
    g0 = ic.local_excitation_gap(window=0)
    g2 = ic.local_excitation_gap(window=2)
    assert abs(g2 - exact_gap) < abs(g0 - exact_gap)
    assert g2 == pytest.approx(exact_gap, rel=0.03)


def test_local_excitation_gap_windowed_matches_finite_size_tfim_gap():
    """D>1 sanity check: a gapped, genuinely entangled transverse-field
    Ising chain (n_uc=1), cross-checked against a finite open chain's own
    ED gap -- measured directly: window=2 gap=2.058, window=3 gap=2.047,
    vs. an 18-site open chain's own ED gap of 2.049 -- converging at least
    as fast as growing the finite chain itself does (n=10/12/14/16/18 ED
    gaps are 2.133/2.099/2.076/2.060/2.049)."""
    ic = _tfim_chain()
    assert ic.converged
    local_gap = ic.local_excitation_gap(window=2)

    sc = spinchain.Spin_Chain(["1/2"] * 16)
    hf = 0
    for i in range(15):
        hf = hf + (-4.0) * sc.Sx[i] * sc.Sx[i + 1]
    for i in range(16):
        hf = hf + (-4.0) * sc.Sz[i]
    sc.set_hamiltonian(hf)
    finite_gap = sc.get_gap(mode="ED")
    assert local_gap == pytest.approx(finite_gap, abs=0.05)


def test_local_excitation_gap_windowed_rejects_n_uc2():
    """local_excitation_gap_windowed needs to know which sublattice
    position each extra inserted site takes, which isn't tracked for
    n_uc=2 -- see its own docstring."""
    j_strong, j_weak = 1.0, 0.4
    ic = infinitechain.Infinite_Spin_Chain(["1/2", "1/2"])
    ic.gs_method = "idmrg"
    h = (j_strong * (ic.SxC[0] * ic.SxC[1] + ic.SyC[0] * ic.SyC[1] + ic.SzC[0] * ic.SzC[1])
         + j_weak * (ic.SxC[1] * ic.SxR[0] + ic.SyC[1] * ic.SyR[0] + ic.SzC[1] * ic.SzR[0]))
    ic.maxm, ic.maxiter, ic.etol = 10, 50, 1e-9
    ic.set_hamiltonian(h)
    with pytest.raises(NotImplementedError):
        ic.local_excitation_gap(window=1)


def test_local_excitation_gap_windowed_itensor_version3_not_implemented():
    """window>0 is deliberately NOT ported to the v3 C++ backend --
    idmrg.local_excitation_gap_windowed is an explicit prototype rather
    than stable API (see its own docstring), so it stays
    itensor_version="python"-only even though window=0 is now supported
    on both backends."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=3)
    ic.gs_method = "idmrg"
    ic.set_hamiltonian(ic.SxC[0] * ic.SxR[0] + ic.SyC[0] * ic.SyR[0] - 2.0 * ic.SzC[0])
    with pytest.raises(NotImplementedError):
        ic.local_excitation_gap(window=1)


# -- Jordan-Wigner threading in idmrg._term_site_matrices --
# Regression tests for a real bug: the function omitted the extra trailing F
# that autompo.HTerm.resolve() applies to a touched site whose own fermion
# parity differs from the parity carried in from its left (`need_F`). The
# omission is invisible for a Cdag-leading term (Cdag @ F == Cdag) but flips
# the sign of the first site's matrix for a C-leading one (F @ C == -C), so
# an ordinary Hermitian hopping `Cdag[i]*C[j] + C[i]*Cdag[j]` silently came
# out non-Hermitian. Not reachable through Infinite_Spin_Chain (spin sites
# are never fermionic), but Infinite_Many_Body_Chain accepts fermionic site
# codes and get_operator() accepts any operator name, so this is a latent
# public-API bug, not dead code. HTerm.resolve() is the oracle here: it is
# this codebase's own, independently tested transcription of ITensor's
# autompo.cc rewriteFermionic().

_FERMION_SITE_CODE = 0  # spinless fermion site (C/Cdag/F/N)


@pytest.mark.parametrize("ops", [
    [["C", 0], ["Cdag", 1]],        # C-leading, nearest neighbour
    [["C", 0], ["Cdag", 2]],        # C-leading, one site skipped (real JW string)
])
def test_term_site_matrices_matches_autompo_resolve(ops):
    """_term_site_matrices' per-site matrices (stored (in,out) convention)
    must equal HTerm.resolve()'s own (standard convention, hence the .T)
    for every touched site of a C-leading term, with and without a
    skipped site."""
    from dmrgpy.pyitensor.autompo import HTerm
    from dmrgpy.pyitensor.sites import SiteX

    n_uc = 2
    sites_uc = SiteX([_FERMION_SITE_CODE] * n_uc)
    sites_ref = SiteX([_FERMION_SITE_CODE] * 4)

    rel_sites, _coef, mats, _ferm = idmrg._term_site_matrices(
        [1.0] + ops, sites_uc, n_uc)

    ht = HTerm(1.0)
    for name, site in ops:
        ht.add(name, site + 1)  # resolve() is 1-based
    reference = ht.resolve(sites_ref)

    for k, site in enumerate(rel_sites):
        assert np.allclose(mats[k].T, reference[site]), (
            "site {} disagrees with HTerm.resolve()".format(site))


def test_term_site_matrices_applies_the_cross_site_reordering_sign():
    """`_term_site_matrices` sorts a term's factors by site itself, so it
    must supply the fermionic anticommutation sign that sorting implies --
    `autompo.HTerm.resolve()` never has to, because `HTerm.add()` already
    applied it while insertion-sorting.

    Without it `Cdag_1 C_0` and `C_0 Cdag_1` come out identical when they
    differ by exactly -1. Pinned against `HTerm.add`'s own coefficient, which
    is the authoritative implementation of the rule, over every 2-factor
    fermionic ordering plus random even-parity terms."""
    import random
    from dmrgpy.pyitensor.autompo import HTerm
    from dmrgpy.pyitensor.sites import SiteX

    sites_uc = SiteX([_FERMION_SITE_CODE, _FERMION_SITE_CODE])

    def coef_of(ops):
        _rel, coef, _mats, _ferm = idmrg._term_site_matrices([1.0] + ops, sites_uc, 2)
        ht = HTerm(1.0)
        for nm, st in ops:
            ht.add(nm, st + 1)
        return coef, ht.coef

    # the specific pair that motivated this
    a, b = coef_of([["Cdag", 1], ["C", 0]])
    assert a == b == -1
    a, b = coef_of([["C", 0], ["Cdag", 1]])
    assert a == b == 1

    random.seed(11)
    for _ in range(200):
        ops = []
        for _ in range(random.choice([1, 2])):
            ops.append([random.choice(["C", "Cdag"]), random.randint(0, 1)])
            ops.append([random.choice(["C", "Cdag"]), random.randint(0, 1)])
        if random.random() < 0.3:
            ops.insert(random.randint(0, len(ops)), ["N", random.randint(0, 1)])
        got, expected = coef_of(ops)
        assert abs(got - expected) < 1e-12, (ops, got, expected)


# ---------------------------------------------------------------------------
# End-to-end fermionic infinite chains (both backends).
#
# Everything above this point tests fermionic *term handling* in isolation
# (_term_site_matrices vs HTerm.resolve()); every test that actually runs
# gs_energy() is a spin chain. That gap is why itensor_version=3 shipped
# unable to run a fermionic infinite chain at all: infinitechain.py used to
# hand the C++ backend MultiOperator.to_terms(), i.e. the *finite*-chain
# Jordan-Wigner form whose strings start at site 1 of the chain, which both
# violates the documented "at most 2 distinct sites per term" contract (each
# explicit F factor lands on its own site) and hardcodes a string anchored
# at a site an infinite chain does not have. It happened to work whenever
# every fermionic term connected *adjacent* sites -- the global string then
# collapses to exactly the right endpoint-F composition with nothing left
# over -- which is the only case a spin-only test suite could ever have
# exercised. Both backends now take the raw, untransformed terms and thread
# the string locally themselves (pyitensor/idmrg.py's _term_site_matrices,
# mpscpp3/chain_session.h's idmrg_classify_terms + idmrg_build_row).
#
# The oracle is a free-fermion band integral: for a quadratic Hamiltonian
# the ground state fills every negative-energy single-particle level, so
# the exact energy density is an integral over the occupied bands of the
# Bloch matrix -- backend-independent, and exact to machine precision
# rather than a golden value pinned to some past commit.

_SPINFUL_SITE_CODE = 1  # native spinful (Electron/Hubbard) site, dim 4


def _free_fermion_energy_density(t1, t2, t3, nk=20001):
    """Exact ground-state energy per SITE of the periodic spinless chain
    with hoppings t1 (A_n-B_n), t2 (B_n-A_{n+1}) and t3 (A_n-A_{n+1}),
    two sites (A,B) per unit cell:

        H(k) = [[2 t3 cos k, t1 + t2 e^{-ik}], [t1 + t2 e^{ik}, 0]]

    t2 != t1 dimerizes the chain (opening a gap), and t3 is what makes this
    a genuine test of the Jordan-Wigner string: it couples the two A sites
    of adjacent cells, i.e. a term whose two endpoints have a site strictly
    between them, so its bond carries carry_ferm=True."""
    k = np.linspace(-np.pi, np.pi, nk, endpoint=False)
    H = np.zeros((len(k), 2, 2), dtype=complex)
    H[:, 0, 0] = 2 * t3 * np.cos(k)
    H[:, 0, 1] = t1 + t2 * np.exp(-1j * k)
    H[:, 1, 0] = np.conj(H[:, 0, 1])
    w = np.linalg.eigvalsh(H)
    return np.where(w < 0, w, 0.0).sum(axis=1).mean() / 2


def _free_fermion_chain(t1, t2, t3, itensor_version, gs_method, maxm=8,
                         spinful=False):
    site = _SPINFUL_SITE_CODE if spinful else _FERMION_SITE_CODE
    ic = infinitechain.Infinite_Many_Body_Chain(
        [site, site], itensor_version=itensor_version)
    ic.gs_method = gs_method
    ic.maxm = maxm
    ic.maxiter = 40
    H = 0
    # A native spinful site carries both flavours, so the same hoppings are
    # written once per flavour and the two decouple exactly.
    for suffix in (["up", "dn"] if spinful else [""]):
        C = [ic.get_operator("C" + suffix, i, "C") for i in range(2)]
        Cd = [ic.get_operator("Cdag" + suffix, i, "C") for i in range(2)]
        CR = [ic.get_operator("C" + suffix, i, "R") for i in range(2)]
        CdR = [ic.get_operator("Cdag" + suffix, i, "R") for i in range(2)]
        H = H + t1 * (Cd[0] * C[1] + Cd[1] * C[0])
        H = H + t2 * (Cd[1] * CR[0] + CdR[0] * C[1])
        H = H + t3 * (Cd[0] * CR[0] + CdR[0] * C[0])
    ic.set_hamiltonian(H)
    return ic


@pytest.mark.parametrize("itensor_version,gs_method", [
    ("python", "idmrg"),
    ("python", "vumps"),
    pytest.param(3, "idmrg", marks=pytest.mark.skipif(
        not cppext.available(3), reason="mpscpp3 extension not compiled")),
    pytest.param(3, "vumps", marks=pytest.mark.skipif(
        not cppext.available(3), reason="mpscpp3 extension not compiled")),
])
def test_free_fermion_energy_density_matches_band_integral(itensor_version,
                                                            gs_method):
    """A gapped, dimerized spinless chain including a next-cell A-A hopping
    (the term that needs a Jordan-Wigner string on the site between its two
    endpoints) must reproduce the exact band-integral energy density on
    every backend. Without the string this lands at a visibly different
    number, not a slightly less converged one; before the fix
    itensor_version=3 aborted outright on this Hamiltonian."""
    t1, t2, t3 = 1.0, 0.4, 0.1
    exact = _free_fermion_energy_density(t1, t2, t3)
    ic = _free_fermion_chain(t1, t2, t3, itensor_version, gs_method)
    assert ic.gs_energy() == pytest.approx(exact, abs=1e-6)


@pytest.mark.parametrize("itensor_version", [
    "python",
])
def test_native_spinful_free_chain_is_twice_the_spinless_one(itensor_version):
    """The same free chain on native spinful (site_type=1) sites: two
    decoupled flavours, so the exact energy density is exactly 2x the
    spinless one. This is the only test of ElectronSite's own on-site spin
    convention (electron.h defines Cdn = Fup.Adn, an intra-site string no
    spinless site type has) -- do not fold it into the spinless test above.

    The tolerance is loose because the tolerance is not the point: a
    dim-4 site at maxm=8 is genuinely under-converged (each flavour gets
    the entanglement budget the spinless test spends on one), while a
    missing/incorrect Jordan-Wigner string moves this by O(1). The tight
    check is the backend-vs-backend one in
    test_native_spinful_backends_agree."""
    t1, t2, t3 = 1.0, 0.4, 0.1
    exact = 2 * _free_fermion_energy_density(t1, t2, t3)
    ic = _free_fermion_chain(t1, t2, t3, itensor_version, "idmrg", spinful=True)
    assert ic.gs_energy() == pytest.approx(exact, abs=2e-3)


@pytest.mark.skipif(not cppext.available(3),
                     reason="mpscpp3 extension not compiled")
def test_native_spinful_backends_agree():
    """itensor_version=3 and itensor_version="python" must agree on a
    native-spinful chain far more tightly than either agrees with the
    under-converged exact value -- they run the same algorithm at the same
    bond dimension, so any disagreement here is a porting bug in one of the
    two Jordan-Wigner implementations, not a convergence difference."""
    t1, t2, t3 = 1.0, 0.4, 0.1
    e_py = _free_fermion_chain(t1, t2, t3, "python", "idmrg", spinful=True).gs_energy()
    e_v3 = _free_fermion_chain(t1, t2, t3, 3, "idmrg", spinful=True).gs_energy()
    assert e_v3 == pytest.approx(e_py, abs=1e-6)


@pytest.mark.skipif(not cppext.available(3),
                     reason="mpscpp3 extension not compiled")
def test_interacting_spinful_cell_backends_agree():
    """A genuinely interacting native-spinful unit cell -- one itinerant
    ("c") and one correlated ("f") orbital, with a Hubbard U on f, a Kondo
    exchange, and a hybridization written as a three-operator product
    confined to two sites. That last shape is what originally motivated
    this: it is a perfectly legal 2-site term, but the finite-chain
    Jordan-Wigner form of its inter-cell partners spilled onto extra sites
    and the C++ classifier rejected the whole Hamiltonian.

    What this test does NOT do is check the two backends' converged energies
    against each other tightly, and the reason is measured rather than
    assumed. This Kondo-lattice-like cell converges slowly and both backends
    start from unseeded random states, so repeated runs at maxm=8 scatter by
    as much as 5e-2 -- while deliberately dropping the Jordan-Wigner string
    (forcing carry_ferm=False, i.e. reintroducing exactly the bug this work
    fixed) moves the energy by only 2.9e-2. The noise is larger than the
    signal, so a cross-backend energy tolerance here would either be too
    tight to pass reliably or too loose to catch the bug it appears to guard.

    The numerical guard lives in the free-fermion tests above instead, where
    an exact band integral pins every backend to ~1e-6 and the same string
    machinery is exercised. What is left for this test is the thing those
    cannot cover and the thing that actually broke: that a three-operator
    product confined to two sites, with interacting partners across the cell
    boundary, is *accepted and runs* on both backends. Before the fix it
    aborted the v3 run outright, so "both produce a finite energy in the same
    ballpark" is a real regression check, and it is stated at the strength it
    actually has."""
    U1, tc, J = 0.5, 0.2, 0.2

    def build(itensor_version):
        ic = infinitechain.Infinite_Many_Body_Chain(
            [_SPINFUL_SITE_CODE] * 2, itensor_version=itensor_version)
        ic.gs_method = "idmrg"
        # maxm=12. At 8 this model is not converged: each backend's own
        # energy wandered by 4e-2 ("python") to 9e-2 (v3) between runs at
        # maxiter=30, and the cross-backend difference reached 1.145e-1.
        # Measured worst |e_v3-e_py| over 36 pairings: 1.145e-1 at maxm=8,
        # 3.7e-2 at 12, 1.145e-2 at 16. The test only claims that the
        # Hamiltonian is accepted and gives a sane energy, so 12 is enough.
        ic.maxm = 12
        ic.maxiter = 30
        g = ic.get_operator
        Cup = [g("Cup", i, "C") for i in range(2)]
        Cdup = [g("Cdagup", i, "C") for i in range(2)]
        Cdn = [g("Cdn", i, "C") for i in range(2)]
        Cddn = [g("Cdagdn", i, "C") for i in range(2)]
        Nup = [g("Nup", i, "C") for i in range(2)]
        Ndn = [g("Ndn", i, "C") for i in range(2)]
        Sx = [0.5 * Cdup[i] * Cdn[i] + 0.5 * Cddn[i] * Cup[i] for i in range(2)]
        Sy = [-0.5j * Cdup[i] * Cdn[i] + 0.5j * Cddn[i] * Cup[i] for i in range(2)]
        Sz = [0.5 * Nup[i] - 0.5 * Ndn[i] for i in range(2)]
        H = 0
        for suffix in ["up", "dn"]:
            Cd = [g("Cdag" + suffix, i, "C") for i in range(2)]
            C = [g("C" + suffix, i, "C") for i in range(2)]
            CdR = [g("Cdag" + suffix, i, "R") for i in range(2)]
            CR = [g("C" + suffix, i, "R") for i in range(2)]
            H = H + 1.0 * (Cd[0] * CR[0] + CdR[0] * C[0])   # c-orbital hopping
            H = H + 0.3 * (Cd[1] * CR[1] + CdR[1] * C[1])   # f-orbital hopping
        c, f = 0, 1
        Tup = -1j * (Cdup[f] * Cup[c] - Cdup[c] * Cup[f])
        H = H + U1 / 2 * (Nup[f] - 0.5) * (Ndn[f] - 0.5)
        H = H + tc / 2 * (Ndn[f] - 0.5) * Tup               # 3 factors, 2 sites
        H = H + J * (Sx[f] * Sx[c] + Sy[f] * Sy[c] + Sz[f] * Sz[c])
        ic.set_hamiltonian(H)
        return ic

    e_v3 = build(3).gs_energy()
    e_py = build("python").gs_energy()
    assert np.isfinite(e_v3) and np.isfinite(e_py)
    # At maxm=12 (see build) the worst of 36 pairings is 3.7e-2, so 0.1
    # keeps a 2.7x margin while still being far below the O(1) nonsense a
    # genuinely mis-built Hamiltonian gives -- which is all this particular
    # test claims. The tight backend-vs-backend check remains
    # test_native_spinful_backends_agree.
    assert e_v3 == pytest.approx(e_py, abs=0.1)


def test_odd_fermion_parity_term_is_rejected_before_the_backend_sees_it():
    """A term with odd total fermion parity opens a Jordan-Wigner string
    that can never close on an infinite chain. Both backends reject it, but
    the v3 one does so with an ITensor Error() that aborts the process, so
    set_hamiltonian has to catch it first -- on the raw terms, before any
    backend is chosen."""
    ic = infinitechain.Infinite_Many_Body_Chain([_FERMION_SITE_CODE] * 2)
    C = ic.get_operator("C", 0, "C")
    with pytest.raises(ValueError, match="odd total fermion parity"):
        ic.set_hamiltonian(C + ic.get_operator("Cdag", 0, "C"))


# ---------------------------------------------------------------------------
# Dense vs iterative linear algebra.
#
# The transfer-matrix eigenproblem and the environment solves both used to
# be done densely on chi^2 x chi^2 matrices, which is O(chi^6) twice over
# and is what made VUMPS impractical at any useful bond dimension (a
# profile of one chi=12 run spent 14.7s of ~20s inside np.linalg.eig
# alone). Both now switch to a Krylov method above a size threshold, with
# the dense route kept as an exact fallback. The thresholds are set low
# enough to be crossed in practice, and these tests pin them to 0/infinity
# to check the two routes actually agree.


def _random_transfer_tensors(chi, d, n_uc, seed):
    from dmrgpy.pyitensor import idmrg_excitations as idmrg_exc

    rng = np.random.default_rng(seed)
    Es = []
    for _ in range(n_uc):
        A = rng.normal(size=(chi, d, chi)) + 1j * rng.normal(size=(chi, d, chi))
        Es.append(idmrg_exc._op_transfer_matrix(A, A))
    return Es


@pytest.mark.parametrize("n_uc", [2])
def test_iterative_dominant_fixed_point_matches_dense(n_uc, monkeypatch):
    """The ARPACK route must return the same dominant eigenpair as the
    dense np.linalg.eig route, for both the left and the right problem."""
    Es = _random_transfer_tensors(5, 3, n_uc, seed=4)
    for fixed_point in (idmrg._dominant_right_fixed_point,
                         idmrg._dominant_left_fixed_point):
        monkeypatch.setattr(idmrg, "_DENSE_EIG_MAX", 10 ** 9)
        rho_dense, eta_dense = fixed_point(Es)
        monkeypatch.setattr(idmrg, "_DENSE_EIG_MAX", 0)
        rho_iter, eta_iter = fixed_point(Es)
        assert eta_iter == pytest.approx(eta_dense, rel=1e-10)
        assert np.allclose(rho_iter, rho_dense, atol=1e-8)


def test_excitation_iterative_eigensolver_matches_dense(monkeypatch):
    """`excitation_energies`' Lanczos route must reproduce the dense
    assemble-and-`eigh` route it replaces above `_DENSE_EIG_MAX`.

    The point of the iterative route is that it needs only tens of
    `_h_eff_action` applications instead of `dim = D*D*(d_g-1)` of them, so
    the two paths are only ever compared here -- in production one or the
    other runs, picked by size. Uses a D=2 TFIM (dim=4, normally dense) with
    the threshold monkeypatched both ways, the same style as
    test_iterative_linear_solve_matches_dense below."""
    from dmrgpy.pyitensor import idmrg_excitations as idmrg_exc

    J, g = 1.0, 2.5
    ic = infinitechain.Infinite_Spin_Chain(["1/2"])
    ic.gs_method = "vumps"
    ic.maxm = 2
    ic.etol = 1e-12
    ic.vumps_nrestarts = 6
    ic.set_hamiltonian(-4.0 * J * ic.SxC[0] * ic.SxR[0] - 2.0 * g * ic.SzC[0])
    ic.gs_energy()
    env = ic._get_excitation_environment()

    for k in [0.0, 0.7, 2.6]:
        monkeypatch.setattr(idmrg_exc, "_DENSE_EIG_MAX", 10 ** 9)
        dense = idmrg_exc.excitation_energies(env, k, n=2)
        monkeypatch.setattr(idmrg_exc, "_DENSE_EIG_MAX", 0)
        iterative = idmrg_exc.excitation_energies(env, k, n=2)
        assert np.allclose(iterative, dense, atol=1e-9), (k, dense, iterative)


def test_iterative_linear_solve_matches_dense(monkeypatch):
    """_solve_linear_map's GMRES route must reproduce the dense LU route."""
    from dmrgpy.pyitensor import idmrg_excitations as idmrg_exc

    D = 5
    rng = np.random.default_rng(9)
    M = (rng.normal(size=(D * D, D * D)) + 1j * rng.normal(size=(D * D, D * D))
         + 3 * np.eye(D * D))
    rhs = rng.normal(size=(D, D)) + 1j * rng.normal(size=(D, D))

    def action(X):
        return (M @ X.reshape(-1)).reshape(D, D)

    monkeypatch.setattr(idmrg_exc, "_DENSE_SOLVE_MAX", 10 ** 9)
    dense = idmrg_exc._solve_linear_map(D, action, rhs)
    monkeypatch.setattr(idmrg_exc, "_DENSE_SOLVE_MAX", 0)
    iterative = idmrg_exc._solve_linear_map(D, action, rhs)
    assert np.allclose(iterative, dense, atol=1e-10)


# ---------------------------------------------------------------------------
# Fermionic two-point correlators (the Jordan-Wigner string on the sites
# BETWEEN the two operators).
#
# These used to be refused outright: every correlator path inserted the bare
# operator into an otherwise-identity transfer matrix, which is the right
# thing for a spin/boson operator and silently wrong for a fermionic one --
# a stringless <Cdag_i C_j> is not merely imprecise, it is a different
# quantity, and one whose error grows with separation (so it corrupts a
# decay rate, which is usually what such a correlator is measured for).
#
# All three paths now thread the string, and all three take their endpoint
# matrices and their "is a string open at all" flag from the SAME helper
# that builds the Hamiltonian's own 2-site terms (idmrg._term_site_matrices
# / the C++ vumps_correlator_endpoints port of it), so a correlator and a
# Hamiltonian term written with the same operator names cannot drift apart.
#
# Oracle: a free-fermion one-body density matrix, exact by construction.
#
# Coverage note: every test here uses spinless (site_type=0) sites, because
# a native spinful (site_type=1, dim 4) chain is too slow to belong in a
# routine suite -- one v3/VUMPS correlator check at maxm=8 takes ~255s. It
# was verified by hand instead, on the same dimerized model, and the
# ElectronSite-specific part of the convention (electron.h defines
# Cdn = Fup.Adn, an intra-site string no spinless site type has) is
# exercised there: <Cdagup_0 Cup_r> for r=0..3 came out
# [0.511161, -0.478454, -0.029260, 0.089760] against an exact
# [0.510503, -0.477696, -0.027524, 0.092718], i.e. max error 3.0e-03 at
# maxm=8 and 4.5e-04 at maxm=10 -- ordinary under-convergence for dim-4
# sites at that bond dimension, with the sign structure exact, whereas a
# mis-threaded string moves these by O(0.1). The Hamiltonian side of the
# same ElectronSite convention IS covered automatically, by
# test_native_spinful_free_chain_is_twice_the_spinless_one above.


def _exact_one_body_density_matrix(t1, t2, t3, L=200):
    """P[i,j] = <c^dag_i c_j> for the periodic dimerized spinless ring of L
    cells (2 sites per cell, site index 2*cell+sublattice), all negative
    single-particle levels filled. Gapped, so the bulk of a large ring is
    the infinite-chain answer to far better than the tolerances below."""
    N = 2 * L
    H = np.zeros((N, N))
    for n in range(L):
        a, b, a2 = 2 * n, 2 * n + 1, (2 * n + 2) % N
        H[a, b] += t1; H[b, a] += t1
        H[b, a2] += t2; H[a2, b] += t2
        H[a, a2] += t3; H[a2, a] += t3
    w, v = np.linalg.eigh(H)
    occ = v[:, w < 0]
    return (occ.conj() @ occ.T).real


@pytest.mark.parametrize("itensor_version,gs_method,maxm,tol", [
    ("python", "idmrg", 20, 1e-6),
    ("python", "vumps", 12, 1e-5),
    pytest.param(3, "vumps", 12, 1e-5, marks=pytest.mark.skipif(
        not cppext.available(3), reason="mpscpp3 extension not compiled")),
])
def test_fermionic_correlator_matches_free_fermion_exact(itensor_version,
                                                          gs_method, maxm, tol):
    """<Cdag_0 C_r> across a range of separations, against the exact
    free-fermion one-body density matrix. r=2 and beyond have at least one
    site strictly between the two operators, so they are the ones that need
    the string; without it these come out as different numbers entirely
    (dropping the string was measured to move the r=0..8 values by up to
    ~0.5), not as slightly-less-converged ones."""
    t1, t2, t3 = 1.0, 0.4, 0.1
    P = _exact_one_body_density_matrix(t1, t2, t3)
    i0 = 2 * (P.shape[0] // 4)          # a bulk A site
    ic = _free_fermion_chain(t1, t2, t3, itensor_version, gs_method, maxm=maxm)
    for r in range(7):
        assert complex(ic.correlator("Cdag", 0, "C", r)).real == \
            pytest.approx(P[i0, i0 + r], abs=tol), "separation r={}".format(r)


@pytest.mark.parametrize("itensor_version,gs_method", [
    ("python", "vumps"),
    pytest.param(3, "vumps", marks=pytest.mark.skipif(
        not cppext.available(3), reason="mpscpp3 extension not compiled")),
])
def test_fermionic_correlator_n_uc_1_crosses_whole_cells(itensor_version,
                                                          gs_method):
    """With n_uc=1 every separation r>1 puts one or more COMPLETE unit cells
    between the two operators, which is a distinct code path from a string
    that stays inside one cell (in the VUMPS backends it is the branch that
    applies F to every sub-site of each fully-crossed cell's transfer
    tensor). The uniform half-filled chain has <Cdag_0 C_r> = 0 for every
    even r>0 by particle-hole symmetry -- a sharp, tolerance-free signature
    that survives even though this model is gapless and so converges only
    slowly in maxm. Without the string those entries are NOT small."""
    ic = infinitechain.Infinite_Many_Body_Chain(
        [_FERMION_SITE_CODE], itensor_version=itensor_version)
    ic.gs_method = gs_method
    ic.maxm = 16
    ic.maxiter = 60
    # This chain is gapless, which is VUMPS's documented weak spot (see
    # pyitensor/vumps.py's "Convergence robustness" section). The extra
    # restarts are about reaching a converged state to measure, not about
    # the correlator being delicate.
    #
    # They used to be covering for something else as well. Being
    # half-filled, this chain is critical with 2k_F = pi, so its transfer
    # matrix carries a peripheral eigenvalue at phase pi whose magnitude
    # approaches the leading one -- and idmrg's dominant-fixed-point guard
    # compared MAGNITUDES, so it rejected that perfectly well-posed state
    # as "(near-)degenerate". Measured at D=16: ~42% of individual VUMPS
    # attempts and ~16% of whole solves died there, i.e. this test failed
    # intermittently even at nrestarts=10. Fixed in
    # idmrg._check_dominant_eigenvalue_nondegenerate (a repeated
    # EIGENVALUE is degenerate; +rho and -rho are not) and pinned by
    # tests/test_transfer_degeneracy_guard.py, so the restarts below are
    # back to covering only what they say they cover.
    ic.vumps_nrestarts = 10
    Cd = ic.get_operator("Cdag", 0, "C")
    C = ic.get_operator("C", 0, "C")
    CdR = ic.get_operator("Cdag", 0, "R")
    CR = ic.get_operator("C", 0, "R")
    ic.set_hamiltonian(Cd * CR + CdR * C)
    ic.gs_energy()
    for r in (2, 4):
        assert abs(complex(ic.correlator("Cdag", 0, "C", r)).real) < 5e-3
    # ...while the odd separations are large and alternate in sign
    assert complex(ic.correlator("Cdag", 0, "C", 1)).real < -0.2
    assert complex(ic.correlator("Cdag", 0, "C", 3)).real > 0.05


def test_odd_total_parity_correlator_is_rejected():
    """A pair whose total fermion parity is odd (one fermionic operator and
    one parity-even one) opens a string that never closes. It vanishes
    identically in any parity-conserving state, and the v3 backend rejects
    it with an ITensor Error() that would abort the process, so it is caught
    in infinitechain.py before any backend sees it."""
    ic = _free_fermion_chain(1.0, 0.4, 0.1, "python", "idmrg", maxm=6)
    with pytest.raises(ValueError, match="odd total fermion parity"):
        ic.correlator("Cdag", 0, "N", 1)
