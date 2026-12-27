"""Finite temperature: the truncation check of the KPM of two different
operators, the submodes of a thermal state on both solvers, METTS in a
conserved sector, and a chain of spinons. The references are the exact traces
and Lehmann sums, by ED or by hand."""
import warnings

import numpy as np
import pytest

from dmrgpy import (cppext, entanglement, fermionchain, spinchain,
                    timedependent)

BACKENDS = ["python", 3]
ES = np.linspace(-4, 4, 41)


def _need(version):
    if version == 3 and not cppext.available(3):
        pytest.skip("needs the v3 extension")


def _fermions(version, n):
    """Interacting fermions with complex hoppings, one of them long"""
    _need(version)
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = sum(np.exp(0.3j*(i + 1))*c.Cdag[i]*c.C[i+1] for i in range(n - 1))
    h = h + 0.5j*c.Cdag[0]*c.C[3]
    c.set_hamiltonian(h + h.get_dagger()
                      + 0.9*sum(c.N[i]*c.N[i+1] for i in range(n - 1)))
    return c


def _spins(version, n):
    """A chain with exchange, a chiral term, fields along z and a second
    neighbour"""
    _need(version)
    c = spinchain.Spin_Chain(["1/2"]*n, itensor_version=version)
    h = sum((1 + 0.2*i)*(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1])
            + 0.6*(c.Sx[i]*c.Sy[i+1] - c.Sy[i]*c.Sx[i+1])
            + 0.5*c.Sz[i]*c.Sz[i+1] for i in range(n - 1))
    c.set_hamiltonian(h + 0.5*(c.Sx[0]*c.Sx[2] + c.Sy[0]*c.Sy[2])
                      + 0.3*c.Sz[0])
    return c


def _off(y, ref):
    return np.max(np.abs(np.asarray(y) - ref))/np.max(np.abs(ref))


@pytest.mark.parametrize("version", BACKENDS)
@pytest.mark.parametrize("T", [0., 0.7])
def test_kpm_of_a_pair_checks_its_truncation(version, T):
    c = _fermions(version, 8 if T == 0. else 6)
    pair, kw = (c.C[0], c.Cdag[2]), dict(es=ES, delta=0.3, T=T)
    ref = c.get_dynamical_correlator(name=pair, mode="ED", submode="KPM",
                                     **kw)[1]
    c.maxm = 60
    for maxm, warns in ((6 if T == 0. else 10, True), (64, False)):
        c.kpmmaxm = maxm
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            y = c.get_dynamical_correlator(name=pair, **kw)[1]
        assert any("kpmmaxm" in str(x.message) for x in w) == warns
        assert (_off(y, ref) > 1e-2) == warns


@pytest.mark.parametrize("version", BACKENDS)
def test_the_submodes_of_a_thermal_state(version):
    """TDZ on DMRG, and the names of the DMRG submodes on ED"""
    c = _spins(version, 4)
    pair = (c.Sx[0] + 0.5j*c.Sy[1], c.Sx[2])
    for T in (0., 0.5):
        kw = dict(name=pair, es=ES, delta=0.4, T=T)
        ref = c.get_dynamical_correlator(mode="ED", submode="ED", **kw)[1]
        for submode in ("TDZ", "TASK", "CVMimag"):
            y = c.get_dynamical_correlator(mode="ED", submode=submode, **kw)[1]
            assert _off(y, ref) < (1e-2 if submode == "TDZ" else 1e-8)
        assert _off(c.get_dynamical_correlator(submode="TDZ", **kw)[1],
                    ref) < 1e-2


def test_the_spectral_functions_have_lorentzian_lines():
    """The default of DMRG and the one of ED have the same line shape"""
    f, s = _fermions(3, 5), _spins("python", 4)
    kw = dict(i=1, es=ES, delta=0.4, T=0.7)
    for call in (f.get_spectral_function, s.get_spin_spectral_function):
        assert _off(call(**kw)[1], call(mode="ED", **kw)[1]) < 3e-2


@pytest.mark.parametrize("version,T", [("python", 2.), (3, 0.8)])
def test_metts_in_a_sector(version, T):
    """Canonical averages, within the error of the sampling"""
    if version == 3:
        c = _spins(version, 5)
        c.set_conserved_sector(Sz=1)
        ops = [c.Sz[0], c.Sz[1]*c.Sz[3], c.Sx[0]*c.Sy[1] - c.Sy[0]*c.Sx[1]]
    else:
        c = _fermions(version, 7)
        c.set_conserved_sector(Nf=3)
        current = c.Cdag[0]*c.C[1]
        current = 1j*current + (1j*current).get_dagger()
        ops = [c.N[0], c.N[1]*c.N[3], current]
    ref = np.array([c.vev(o, T=T, mode="ED").real for o in ops])
    mean, err = np.real(np.array(c.metts_vev(ops, T=T, nsamples=30,
                                             nwarmup=5))).T
    assert np.all(np.abs(mean - ref) < 7*err)
    assert np.all(err < 0.15)


def test_the_error_bar_of_correlated_samples():
    """An autoregressive chain x_k = a x_{k-1} + noise: the variance of its
    mean is (1+a)/(1-a) times the one of independent samples"""
    from dmrgpy.vevtk.mettssector import errors_of
    rng, a = np.random.default_rng(), 0.7
    x = rng.normal(size=(20000, 4))
    for k in range(1, len(x)): x[k] = a*x[k - 1] + np.sqrt(1 - a**2)*x[k]
    naive = np.std(x, axis=0)/np.sqrt(len(x))
    assert np.mean(errors_of([x])/naive) == pytest.approx(
        np.sqrt((1 + a)/(1 - a)), rel=0.1)
    assert np.mean(errors_of(np.split(x, 10))/naive) == pytest.approx(
        np.sqrt((1 + a)/(1 - a)), rel=0.1)


def test_metts_with_electrons_between_two_spins():
    """Sz goes from one spin to the other over the electrons, and the blocks
    of the collapse are long enough for that"""
    from dmrgpy.mixedchain import Mixed_Spin_Fermion_Chain
    c = Mixed_Spin_Fermion_Chain(["S=1/2", "fermion", "S=1/2"],
                                 itensor_version="python")
    n = c.Nup[1] + c.Ndn[1]
    c.set_hamiltonian(0.7*sum(S[0]*S[1] + 0.6*S[1]*S[2]
                              for S in (c.Sx, c.Sy, c.Sz)) - 0.3*n
                      + 0.4*c.Sz[0])
    c.set_conserved_sector(Nf=1, Sz=1)
    ops = [c.Sz[0], c.Sz[1], c.Sz[2]]
    ref = np.array([c.vev(o, T=0.8, mode="ED").real for o in ops])
    mean, err = np.real(np.array(c.metts_vev(ops, T=0.8, nsamples=60,
                                             nwarmup=5))).T
    assert np.all(np.abs(mean - ref) < 7*err)


@pytest.mark.parametrize("version", BACKENDS)
def test_dynamical_metts_in_a_sector(version):
    """A pair that leaves the sector, a fermion added and removed later"""
    c = _fermions(version, 5)
    c.set_conserved_sector(Nf=2)
    kw = dict(T=0.8, nt=5, dt=0.3)
    pair = (c.C[0], c.Cdag[1])
    ref = np.conj(timedependent.evolution_DC(
        c, name=(c.C[1], c.Cdag[0]), mode="ED", **kw)[1])
    y, err = c.metts_dynamical_correlator(pair, nsamples=25, nwarmup=5,
                                          **kw)[1:]
    assert np.all(np.abs(y - ref) < 7*np.abs(err) + 1e-6)
    assert np.max(np.abs(err)) < 0.15


# -- spinons --------------------------------------------------------------

def _spinons(version, hopping):
    _need(version)
    c = fermionchain.Spinon_Chain(3, itensor_version=version)
    h = sum(c.Sx[i]*c.Sx[i+1] + c.Sy[i]*c.Sy[i+1] + 0.7*c.Sz[i]*c.Sz[i+1]
            for i in range(2)) + 0.5*c.Sz[0] + 0.4*c.Sx[2]
    h = h + 0.3*(c.Sx[0]*c.Sy[1] - c.Sy[0]*c.Sx[1])
    if hopping: # H leaves the space of one particle per site
        k = 0.3j*(c.Cdagup[0]*c.Cup[1] + c.Cdagdn[0]*c.Cdn[1])
        h = h + k + k.get_dagger() + 1.5*sum(c.Nup[i]*c.Ndn[i]
                                             for i in range(3))
    c.set_hamiltonian(h)
    return c


def _by_hand(c, T, A, B, delta):
    """(S_AB, G^R) of the thermal states of P H P that evolve with H"""
    full = fermionchain.Spinful_Fermionic_Chain(3)
    m = lambda o: np.asarray(full.get_ED_obj().get_operator(o).todense())
    H, D = m(c.hamiltonian), len(m(c.hamiltonian))
    counts = [np.diag(m(full.Nup[i] + full.Ndn[i])).real for i in range(3)]
    k = np.nonzero(np.all(np.abs(np.array(counts) - 1) < 1e-9, axis=0))[0]
    e, v = np.linalg.eigh(H[np.ix_(k, k)])
    V = np.zeros((D, len(k)), dtype=complex)
    V[k] = v
    E, W = np.linalg.eigh(H)
    p = np.exp(-(e - e[0])/T)
    p = (p/np.sum(p))[:, None]
    d = E[None, :] - e[:, None]
    M = p*(V.conj().T@m(A)@W)*(W.conj().T@m(B)@V).T
    N = p*(V.conj().T@m(B)@W)*(W.conj().T@m(A)@V).T
    z = ES + 1j*delta
    return (np.array([np.sum(M*delta/np.pi/((x - d)**2 + delta**2))
                      for x in ES]),
            np.array([np.sum(M/(x - d)) + np.sum(N/(x + d)) for x in z]))


@pytest.mark.parametrize("version,hopping", [("python", True), (3, False)])
def test_spinons_at_finite_temperature(version, hopping):
    c = _spinons(version, hopping)
    c.maxm = c.cvm_maxm = 60
    # without the hopping no electron goes from one site to another
    j = 2 if hopping else 1
    A, B = c.C[0], c.Cdag[j]
    S, G = _by_hand(c, 0.5, A, B, 0.4)
    kw = dict(es=ES, delta=0.4, T=0.5)
    assert _off(c.get_gr(i=0, j=j, mode="ED", **kw)[1], G) < 1e-8
    assert _off(c.get_dynamical_correlator(name=(A, B), mode="ED", **kw)[1],
                S) < 1e-8
    if version == 3:
        assert _off(c.get_dynamical_correlator(name=(A, B), submode="TDZ",
                                               **kw)[1], S) < 1e-2
    few = dict(kw, es=ES[::8])
    assert _off(c.get_gr(i=0, j=j, **few)[1], G[::8]) < 1e-3


def test_correlation_entropy_of_spinons():
    """The functions of the module average over one particle per site too"""
    c = _spinons("python", False)
    for mode in ("ED", "DMRG"):
        s = entanglement.get_correlation_entropy_density(c, T=0.4, mode=mode)
        assert np.sum(s) == pytest.approx(
            c.get_correlation_entropy(T=0.4, mode="ED"), abs=1e-4)
    from dmrgpy.entropytk.correlationentropy import (
        get_highorder_correlation_matrix)
    for mode in ("ED", "DMRG"):
        pairs = get_highorder_correlation_matrix(c, T=0.4, mode=mode)
        # <n_up n_dn> of one site vanishes with one particle per site
        assert abs(pairs[0, 0]) < 1e-6
        assert np.trace(pairs).real == pytest.approx(3, abs=1e-4)


def test_an_average_over_more_than_32_states_on_ed():
    """Six free spins in a small field: 64 states below dex"""
    c = spinchain.Spin_Chain(["1/2"]*6, itensor_version="python")
    c.set_hamiltonian(1e-3*sum(c.Sz) + 1e-3*c.Sz[0]*c.Sz[1])
    kw = dict(name=(c.Sx[0], c.Sx[0]), mode="ED", es=ES, delta=0.4, dex=1.)
    ref = c.get_dynamical_correlator(submode="ED", **kw)[1]
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        y = c.get_dynamical_correlator(submode="CVM", **kw)[1]
    assert not any("stops" in str(x.message) for x in w)
    assert _off(y, ref) < 1e-6


@pytest.mark.parametrize("loss", [0., 0.5])
def test_thermal_spectral_function_with_one_broadening_per_frequency(loss):
    """The part of the holes is read at -w, with the broadening of w. The
    reference is the resolvent of the hopping matrix."""
    n, rng = 4, np.random.RandomState(2)
    t = np.diag(rng.normal(size=n)) + 0j
    for i in range(n-1):
        t[i, i+1] = rng.normal() + 1j*rng.normal()
        t[i+1, i] = np.conj(t[i, i+1])
    t = t - 1j*loss*np.diag(rng.uniform(size=n))
    fc = fermionchain.Fermionic_Chain(n)
    fc.set_hamiltonian(sum(t[i, j]*fc.Cdag[i]*fc.C[j] for i in range(n)
                           for j in range(n) if t[i, j] != 0))
    es, delta = np.linspace(-2, 2, 9), 0.3 + 0.05*np.arange(9)
    out = fc.get_spectral_function(1, 2, T=0.7, es=es, delta=delta,
                                   mode="ED")[1]

    def g(z):
        return np.linalg.inv(z*np.eye(n) - t)[1, 2]
    exact = [0.5j/np.pi*(g(w + 1j*d) - g(w - 1j*d)) for w, d in zip(es, delta)]
    assert np.max(np.abs(exact)) > 0.05
    assert np.max(np.abs(out - np.array(exact))) < 1e-9
