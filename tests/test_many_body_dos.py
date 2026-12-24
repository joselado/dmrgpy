"""The many-body density of states, chain.get_dos (manybodydos.py).

What is pinned: rho(E) = (1/D) sum_n delta(E-E_n) from KPM averaged over
random MPS agrees with the full ED spectrum on two models (a Heisenberg
chain and interacting spinless fermions) within the standard error the
method returns, on v3 and "python"; "python" agrees with v3 on a larger
chain; on the XX chain it agrees with the exact free-fermion density of
states beyond ED; a truncation that makes it wrong is warned; and a
random states in a conserved sector, whose start is biased, are refused.
Every DMRG check runs over several random states, with no seed pinned:
the bound is in units of the returned standard error."""
import warnings

import numpy as np
import pytest

from dmrgpy import (capabilities, cppext, fermionchain, kpmdmrg,
                    manybodydos, mixedchain, spinchain)
from dmrgpy.algebra.kpm import generate_profile

BACKENDS = [pytest.param(3, marks=pytest.mark.skipif(
                not cppext.available(3), reason="v3 extension not built")),
            "python"]
# max |rho - rho_ED|/stderr over the bulk; a quantity of order 2 to 3 with a
# long tail, since stderr comes from few draws. With exact vectors at 30
# draws it is above 5 in 1.5 percent of the sets and its 99.9 percent
# quantile is 7.9
Z_BOUND = 10.0


def heisenberg(n, iv):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=iv)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    sc.set_hamiltonian(h)
    return sc


def xx_chain(n, iv):
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=iv)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
    sc.set_hamiltonian(h)
    return sc


def spinless_fermions(n, iv):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=iv)
    h = 0
    for i in range(n - 1):
        h = h - (fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i])
        h = h + 0.8*fc.N[i]*fc.N[i+1]
    for i in range(n):
        h = h + 0.2*i*fc.N[i]
    fc.set_hamiltonian(h)
    return fc


def quiet(f, *args, **kwargs):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", capabilities.ExperimentalWarning)
        return f(*args, **kwargs)


def bulk_z(es, rho, ref, stderr):
    bulk = ref > 0.05*ref.max()
    return np.max(np.abs(rho - ref)[bulk]/stderr[bulk])


# the bound of the purified trace, deterministic, as a fraction of the
# peak. It is set by measurement (at most 1e-4 at the sizes and kpmmaxm of
# these tests) and is tighter than what a doubling gap of 1e-3 allows, so
# a certified result may still fail it; a wrong ancilla, normalization or
# remap of H is off by order 1.
PURIFIED_BOUND = 1e-3


@pytest.mark.parametrize("model", [heisenberg, spinless_fermions])
@pytest.mark.parametrize("iv", BACKENDS)
def test_mps_dos_matches_ed(model, iv):
    """Two models against the full spectrum, at the same broadening: the
    random states over two independent sets of draws, within their
    standard error, and on the spin chain the purified trace, within
    PURIFIED_BOUND of the peak."""
    ch = model(10 if model is heisenberg else 8, iv)
    es, ref = quiet(ch.get_dos, mode="ED")
    assert np.trapezoid(ref, es) == pytest.approx(1.0, abs=2e-3)
    for _ in range(2):
        es, rho, rep = quiet(ch.get_dos, es=es, nsamples=30,
                             method="random", info=True)
        assert rep["converged"]
        assert np.trapezoid(rho, es) == pytest.approx(1.0, abs=2e-3)
        assert bulk_z(es, rho, ref, rep["stderr"]) < Z_BOUND
    if model is heisenberg:
        ch.kpmmaxm = 128
        es, rho, rep = quiet(ch.get_dos, es=es, info=True)
        assert rep["converged"]
        assert np.max(np.abs(rho - ref))/ref.max() < PURIFIED_BOUND


def test_python_matches_v3_at_larger_size():
    """14 sites, beyond the full ED of the first test: the two backends
    agree, the random states within their combined standard error and the
    purified trace within PURIFIED_BOUND of the peak."""
    if not cppext.available(3):
        pytest.skip("v3 extension not built")
    out = []
    es = np.linspace(-6.0, 3.5, 200)
    for iv in (3, "python"):
        sc = heisenberg(14, iv)
        sc.maxm = 64
        es, rho, rep = quiet(sc.get_dos, es=es, delta=1.0, nsamples=20,
                             method="random", info=True)
        assert rep["converged"]
        es, pur, prep = quiet(sc.get_dos, es=es, delta=1.0, info=True)
        assert prep["converged"]
        out.append((rho, rep["stderr"], pur))
    (r3, s3, p3), (rp, sp, pp) = out
    bulk = r3 > 0.05*r3.max()
    z = np.abs(r3 - rp)[bulk]/np.sqrt(s3**2 + sp**2)[bulk]
    assert np.max(z) < Z_BOUND
    assert np.max(np.abs(p3 - pp))/p3.max() < PURIFIED_BOUND


def free_fermion_dos(n, es, rep):
    """rho of the XX chain on the axis and with the moments of rep: the
    levels are every sum of a subset of eps_k = cos(k pi/(n+1))."""
    eps = np.cos(np.arange(1, n+1)*np.pi/(n+1))
    levels = np.zeros(1)
    for e in eps:
        levels = np.concatenate([levels, levels + e])
    emin, emax = rep["band"]
    centre, scale = manybodydos._axis(emin, emax, 1.0)
    x = (levels - centre)/scale
    mus = manybodydos._cheb_mean(x, rep["nmoments"])
    xs = (es - centre)/scale
    return np.real(generate_profile(mus.astype(complex), xs,
                                    use_fortran=False))/scale


@pytest.mark.parametrize("method,n", [("purification", 20),
                                      ("random", 14), ("random", 20)])
def test_free_fermion_dos(method, n):
    """The XX chain against the exact free-fermion density of states,
    beyond ED at 20 sites: the purified trace within PURIFIED_BOUND of the
    peak, the random states within their standard error (20 sites in the
    full suite)."""
    iv = 3 if cppext.available(3) else "python"
    sc = xx_chain(n, iv)
    sc.maxm, sc.kpmmaxm = 64, 128     # the doubling check passes at 20 sites
    kw = {"nsamples": 20} if method == "random" else {}
    es, rho, rep = quiet(sc.get_dos, delta=1.0, method=method, info=True,
                         **kw)
    assert rep["converged"]
    ref = free_fermion_dos(n, es, rep)
    if method == "random":
        assert bulk_z(es, rho, ref, rep["stderr"]) < Z_BOUND
    else:
        assert np.max(np.abs(rho - ref))/ref.max() < PURIFIED_BOUND


def test_truncation_is_warned_when_it_moves_the_dos():
    """With the Chebyshev vectors cut at kpmmaxm=4 the DOS is off the ED
    one at the same broadening by more than half of its peak (1.3 to 2.1
    times the peak measured over six sets of draws on both backends), and
    the truncation is the warning and the certificate of the result."""
    iv = 3 if cppext.available(3) else "python"
    sc = heisenberg(10, iv)
    es, ref = quiet(sc.get_dos, mode="ED", delta=0.25)
    sc.kpmmaxm = 4
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        es, rho, rep = sc.get_dos(es=es, delta=0.25, nsamples=10,
                                  state_maxm=1, method="random", info=True)
    assert not rep["converged"]
    assert rep["certificate"] > kpmdmrg.KPM_DOUBLING_TOL
    assert any(issubclass(w.category, manybodydos.DOSWarning)
               for w in caught)
    assert np.max(np.abs(rho - ref))/ref.max() > 0.5


def test_random_vector_route_of_ed_matches_the_full_spectrum(monkeypatch):
    """Above ED_FULL_DIM, ED averages over dense random vectors; on 10
    sites with the threshold lowered it agrees with the full spectrum."""
    sc = heisenberg(10, "python")
    es, ref = quiet(sc.get_dos, mode="ED")
    monkeypatch.setattr(manybodydos, "ED_FULL_DIM", 64)
    es, rho, rep = quiet(sc.get_dos, mode="ED", es=es, nsamples=20,
                         info=True)
    assert rep["stderr"] is not None    # the random route, not the spectrum
    assert np.trapezoid(rho, es) == pytest.approx(1.0, abs=2e-3)
    assert bulk_z(es, rho, ref, rep["stderr"]) < Z_BOUND


def test_random_states_are_refused_in_a_sector():
    """The random start of a sector is not uniform in it."""
    sc = heisenberg(6, "python")
    sc.set_conserved_sector(Sz=0)
    with pytest.raises(capabilities.REFUSAL):
        quiet(sc.get_dos, method="random", nsamples=2)


def test_purified_trace_of_mixed_spins_matches_ed():
    """Spins 1/2 and 1 alternating, with a field and a constant term, on
    both backends: each ancilla has the dimension of its own site."""
    for iv in BACKENDS:
        iv = iv.values[0] if hasattr(iv, "values") else iv
        if iv == 3 and not cppext.available(3):
            continue
        sc = spinchain.Spin_Chain(["S=1/2", "S=1"]*3, itensor_version=iv)
        h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
                for i in range(5)) + 0.3*sum(sc.Sz) + 0.7
        sc.set_hamiltonian(h)
        sc.kpmmaxm = 128
        es, ref = quiet(sc.get_dos, mode="ED")
        es, rho, rep = quiet(sc.get_dos, es=es, info=True)
        assert rep["converged"]
        assert np.max(np.abs(rho - ref))/ref.max() < PURIFIED_BOUND


@pytest.mark.parametrize("version", ["python", 3])
def test_dos_of_a_sector_at_its_default_bond_dimension(version):
    """a Kondo chain with two electrons: the moments of the purified trace
    against those of the levels of the sector"""
    c = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F", "1"],
                                            itensor_version=version)
    h = (-np.exp(.3j)*(c.Cdagup[0]*c.Cup[2] + c.Cdagdn[0]*c.Cdn[2])
         + .3*c.Cdagup[0]*c.Cdn[2])
    h = (h + h.get_dagger() + .7*c.SS(0, 1) + .9*c.SS(2, 3) + 1.1*c.SS(1, 2)
         + .35*c.Sx[1] + .2*c.Sy[3] + 1.5*c.Nup[0]*c.Ndn[0] + .4*c.Ntot[2])
    c.set_hamiltonian(h)
    c.set_conserved_sector(Nf=2)
    e = np.linalg.eigvalsh(c._ed_reader().get_hamiltonian().toarray())
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = c.get_dos(es=np.linspace(-2, 2, 5), delta=.4, info=True)
    a, b = out[-1]["band"]
    x = 1.8*(e - (a + b)/2)/(b - a)
    mu = np.real(out[-1]["moments"])
    ref = [np.mean(np.cos(k*np.arccos(x))) for k in range(len(mu))]
    assert np.max(abs(mu - ref)) < 1e-6
    assert out[-1]["converged"] and not any(
        issubclass(x.category, manybodydos.DOSWarning) for x in w)
