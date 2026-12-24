"""The convergence check of the Hermitian ground-state solve
(groundstate.check_gs_convergence): a solve whose energy still moves over
its last sweep warns naming nsweeps, a converged one is silent, and the
energy and state are returned either way.

The small case is the 8-site version of the two spins on a metal of
ysr.spin_chain_on_metal, whose 16-site version came out with a 10-sweep
state of overlap 0.970 with the ground state and no warning. At maxm=32 its
energy changes by 1e-4 to 2e-2 over the third sweep on v3, and by less than
1e-13 over the twentieth, on "python" and on v3, every seed. On "python" the
Lanczos first sweep (dmrg.FRESH_SWEEP_LANCZOS) leaves three sweeps within
2e-7 of ED since 2026-12-17, so its unconverged case runs two sweeps (1e-3
to 7e-3 over the second, 2e-6 to 9e-6 above ED)."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, mixedchain, spinchain, ysr
from dmrgpy.groundstate import TruncatedGroundStateWarning

BACKENDS = [pytest.param(b, id=str(b), marks=pytest.mark.skipif(
    b == 3 and not cppext.available(3), reason="needs the v3 extension"))
    for b in ("python", 3)]


def _case(seed, b):
    """One (seed, backend) case, with the id seed-backend"""
    return pytest.param(seed, b, id="%d-%s" % (seed, b),
                        marks=BACKENDS[("python", 3).index(b)].marks)


def metal(backend, nsweeps, maxm=32):
    JK = 2*0.15*ysr.lambda_factor(2.0)
    fc = ysr.spin_chain_on_metal(2, 3, site=[0, 1], Js=0.3, JK=JK,
                                 Lambda=2.0, order="sides",
                                 itensor_version=backend)
    fc.maxm, fc.nsweeps, fc.cutoff = maxm, nsweeps, 1e-10
    return fc


def heisenberg(backend, n=12):
    sc = spinchain.Spin_Chain([2]*n, itensor_version=backend)
    sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                           + sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)))
    return sc


def sweep_warnings(w):
    return [x for x in w if issubclass(x.category, RuntimeWarning)
            and "the DMRG ground state did not converge" in str(x.message)]


@pytest.mark.parametrize("seed,backend", [_case(0, "python"), _case(1, 3)])
def test_an_unconverged_solve_warns_naming_nsweeps(backend, seed):
    np.random.seed(seed)
    fc = metal(backend, nsweeps=2 if backend == "python" else 3)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        e = fc.gs_energy()
    sw = sweep_warnings(w)
    assert len(sw) == 1
    assert "nsweeps" in str(sw[0].message)
    cert = fc.gs_certificate
    assert cert["converged"] is False and cert["dE"] > 1e-6
    assert e == fc.e0 and fc.wf0 is not None # returned anyway
    e_ed = fc.gs_energy(mode="ED")
    assert e - e_ed > 1e-7 # and it really is above the ground state


@pytest.mark.parametrize("seed,backend", [_case(0, 3), _case(2, "python")])
def test_a_converged_solve_is_silent(backend, seed):
    np.random.seed(seed)
    fc = metal(backend, nsweeps=20)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        e = fc.gs_energy()
    assert sweep_warnings(w) == []
    assert fc.gs_certificate["converged"] is True
    assert e == pytest.approx(fc.gs_energy(mode="ED"), abs=1e-8)


@pytest.mark.parametrize("backend", [BACKENDS[0]])
def test_the_stored_state_repeats_the_warning_until_replaced(backend):
    """As NH-DMRG's mark does (groundstate.warn_unconverged): every reuse of
    the stored state warns again, and a state set with set_gs() does not"""
    np.random.seed(0)
    fc = metal(backend, nsweeps=3)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        fc.gs_energy()
        fc.gs_energy() # the stored answer
        fc.get_gs()
    assert len(sweep_warnings(w)) == 3
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wf = fc.get_gs()
    fc.set_gs(wf.copy()) # the caller's state now, not a solve's
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        fc.gs_energy()
        fc.get_gs()
    assert sweep_warnings(w) == []
    assert fc.gs_certificate is None # a set state, not a solve's


@pytest.mark.parametrize("backend", [BACKENDS[1]])
def test_a_converged_warm_start_is_silent(backend):
    """set_initial_wf_guess(), wf0= and restart=False sweep from a state
    that is already converged, and none of them warns"""
    np.random.seed(0)
    sc = heisenberg(backend)
    sc.maxm, sc.nsweeps = 30, 20
    e = sc.gs_energy()
    wf = sc.get_gs()
    h = sc.hamiltonian
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        sc.nsweeps = 4
        assert sc.gs_energy(wf0=wf) == pytest.approx(e, abs=1e-9)
        sc.set_initial_wf_guess(wf)
        assert sc.gs_energy() == pytest.approx(e, abs=1e-9)
        sc.set_hamiltonian(h, restart=False)
        assert sc.gs_energy() == pytest.approx(e, abs=1e-9)
    assert sweep_warnings(w) == []
    assert sc.gs_certificate["converged"] is True


@pytest.mark.parametrize("backend", BACKENDS)
def test_the_easy_chain_at_the_defaults_is_silent(backend):
    """A 20-site Heisenberg chain at the chain defaults (maxm=30,
    nsweeps=15) converges, and says nothing"""
    np.random.seed(0)
    sc = heisenberg(backend, n=20)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        sc.gs_energy()
    assert sweep_warnings(w) == []


@pytest.mark.parametrize("seed,backend", [_case(0, "python"), _case(1, 3)])
def test_a_truncation_limited_solve_names_maxm(backend, seed, monkeypatch):
    """At maxm=4 the energy of the small case wobbles from sweep to sweep,
    after 12 sweeps as after 20, while the local energies of the last
    sweep spread over thousands of times that, the truncation: the
    certificate says so, and a warning names maxm and not nsweeps. The
    wobble is 1e-8 to 1e-7 of the scale on "python" and 2e-9 to 2e-8 on
    v3 (16 solves, 2026-12-02), so on v3 it can fall below GS_SWEEP_TOL
    and the solve is then silent: the check reads the sweeps, it is not
    a check of maxm. The test accepts that case and pins the rest.

    "python" runs its complex route here (REAL_ARITHMETIC off): on the
    real route the wobble at maxm=4 is wider, 1.5e-10 to 2.6e-6 of the
    scale over 6 seeds (2026-12-06), so one draw in six is silent and
    another moves by more than its local spread, which says nothing
    about the check this test pins. The complex route can be silent too:
    with the thin SVD in the local split (dmrg._DMRG_SPLIT_GRAM,
    2026-12-06) the certificate's dE over seeds 0 to 7 was 1.0e-8 to
    5.0e-6, seed 0 converged, against 5.5e-7 to 5.9e-5 before it. Both
    are draws of the same truncation-limited wobble, so "python" is held
    to the same rule as v3."""
    from dmrgpy.pyitensor import chain as pch
    monkeypatch.setattr(pch, "REAL_ARITHMETIC", False)
    np.random.seed(seed)
    fc = metal(backend, nsweeps=12, maxm=4)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        fc.gs_energy()
    sw = sweep_warnings(w)
    c = fc.gs_certificate
    assert c["spread"] > 1000*c["dE"] # the truncation moves the energy
    assert len(sw) == (0 if c["converged"] else 1)
    for x in sw:
        assert "Raise maxm" in str(x.message)
        assert "nsweeps" not in str(x.message)
        assert c["truncation_limits"] is True


@pytest.mark.parametrize("backend", BACKENDS)
def test_a_state_that_maxm_truncates_warns(backend):
    """Four cells of a Kondo chain with four electrons, against ED. At
    maxm=24 the sweeps converge 1e-3 to 1e-2 above the ground state, by the
    start, and at maxm=48 the energy is exact."""
    n = 8
    for maxm in (24, 48):
        c = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2"]*4,
                                                itensor_version=backend)
        h = 0
        for i in range(0, n - 2, 2):
            h = h - c.Cdagup[i]*c.Cup[i+2] - c.Cdagdn[i]*c.Cdn[i+2]
        h = h + h.get_dagger()
        for i in range(0, n, 2):
            h = h + 0.3*c.SS(i, i+1) + 2.*c.Nup[i]*c.Ndn[i]
        c.set_hamiltonian(h)
        c.set_conserved_sector(Nf=4, Sz=2)
        c.maxm = maxm
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            e = c.gs_energy()
        off = e - c.gs_energy(mode="ED")
        seen = any(issubclass(x.category, TruncatedGroundStateWarning)
                   for x in w)
        if maxm == 24:
            assert seen and off > 1e-3
        else:
            assert not seen and abs(off) < 1e-9
