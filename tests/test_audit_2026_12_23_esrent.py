"""The driven rate equation of the ESR spectrum on states and on pairs, the
reference sector of a site sweep, the correlation entropy per site, and the
four-point tensor of itensor_version=3 by the batched engine."""
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, entanglement, fermionchain, sectordc, spinchain
from dmrgpy.entropytk import correlationentropy
from dmrgpy.esrtk import lineshape, spectrum

H = 4.135667696e-6 # eV/GHz
KB = 8.617333262e-5 # eV/K

needs_v3 = pytest.mark.skipif(not cppext.available(3),
                              reason="no compiled mpscpp3 extension")


# -- the steady state of the driven rate equation ------------------------

def _spins():
    n = 5
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = 2.*sc.Sz[0] + 0.5*sc.Sx[0]
    for i in range(n - 1):
        h = h + (15. + 1.3*i)*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                               + sc.Sz[i]*sc.Sz[i+1])
    for i in range(n):
        h = h + (20. + 0.37*i)*sc.Sz[i]
    sc.set_hamiltonian(H*h)
    return sc


def _electrons():
    """Two orbitals with every charge sector populated at 1.2 K: the
    relaxation does not move charge, so each sector is a block"""
    fc = fermionchain.Spinful_Fermionic_Chain(2)
    h = fc.Cdagup[0]*fc.Cup[1] + fc.Cdagdn[0]*fc.Cdn[1]
    h = 20.*(h + h.get_dagger())
    for i in range(2):
        h = h + 60.*(fc.Nup[i] - 0.5)*(fc.Ndn[i] - 0.5)
        h = h + 7.*(fc.Nup[i] + fc.Ndn[i]) + (20. + i)*fc.Sz[i]
    fc.set_hamiltonian(H*(h + 2.*fc.Sz[0] + 0.5*fc.Sx[0]))
    return fc


def _null_vector(lines, w):
    """(p, y) of the dense (R + W(w)) p = 0, the weight of every block that
    of p0"""
    n = len(lines.p0)
    wp = lines.driven_rates(w)
    W = np.zeros((n, n))
    for q in range(lines.npairs):
        a = np.zeros(n)
        a[lines.u[q]], a[lines.l[q]] = 1., -1.
        W -= wp[q]*np.outer(a, a)
    B = np.array([lines.labels == b for b in np.unique(lines.labels)], float)
    p = np.linalg.lstsq(np.vstack([lines.R + W, B]),
                        np.concatenate([np.zeros(n), B @ lines.p0]),
                        rcond=None)[0]
    return p, p[lines.u] - p[lines.l]


@pytest.mark.parametrize("model", [_spins, _electrons])
def test_both_forms_of_the_rate_equation_are_the_dense_null_vector(model):
    chain = model()
    V = 0.6*chain.Sx[0] + 0.8*chain.Sz[0]
    spec = spectrum.ed_spectrum(chain, V, V, 1.) # every state
    f = np.array([10., 17., 20.3, 21.9, 30.])
    lines = lineshape.Lines(spec, f, H, KB*1.2, 100., 50., 1e-3, 1e-6, 20.)
    # the resonance of the strongest lines, where pairs saturate
    strong = np.argsort(-np.abs(lines.v2*lines.y0))[:3]
    f = np.append(f, lines.f_p[strong])
    if model is _electrons:
        assert np.sum(np.bincount(lines.labels) > 1) > 1
    ref, states, pairs = [], [], []
    for w in 2.*np.pi*f:
        p, y = _null_vector(lines, w)
        ref.append(np.sum((p - lines.p0)*lines.Ddiag))
        ys, wp = lines.solve_states(w)
        assert np.max(np.abs(ys - y)) < 1e-8
        states.append(np.sum(wp*ys*lines.d))
        yp, wp = lines.solve(w)
        pairs.append(np.sum(wp*yp*lines.d))
    peak = np.max(np.abs(ref))
    assert max(np.max(-lines.driven_rates(2.*np.pi*x)*lines.Kdiag)
               for x in f) > 100*lineshape.SAT_TOL
    assert np.max(np.abs(np.array(states) - ref)) < 1e-8*peak
    assert np.max(np.abs(np.array(pairs) - ref)) < 1e-8*peak
    # the form that Lines.steady takes, which signal() reads when no two
    # lines are coupled by the relaxation (esrtk/coupled.py)
    got = [np.sum(wp*y*lines.d) for y, wp in map(lines.steady, 2.*np.pi*f)]
    assert np.max(np.abs(np.array(got) - ref)) < 1e-8*peak


# -- the reference sector of a site sweep --------------------------------

def test_the_reference_sector_is_solved_once_and_follows_the_hamiltonian(
        monkeypatch):
    """S^{-+} at every site of a Heisenberg chain with no sector set. At
    zero field the ground state is a singlet, so the weights of a site sum
    to <S^-_i S^+_i> = 1/2. In a field above saturation it is polarized,
    and the poles are the n magnons, B + J(cos k - 1) with k = pi m/n."""
    n, B = 4, 5.
    solves = []
    read = sectordc._measure_charge
    monkeypatch.setattr(sectordc, "_measure_charge",
                        lambda *a: solves.append(1) or read(*a))
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version="python")
    sc.maxm, sc.nsweeps = 16, 12
    heis = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
               for i in range(n - 1))

    def sweep():
        out = []
        for i in range(n):
            pair = (sc.Sx[i] - 1j*sc.Sy[i], sc.Sx[i] + 1j*sc.Sy[i])
            out.append(sectordc.sector_poles(sc, name=pair, nex=n,
                                             quiet=True))
        return out

    sc.set_hamiltonian(heis)
    for e, w, info in sweep():
        assert info["reference_sector"] == {"Sz": 0}
        assert np.sum(w).real == pytest.approx(0.5, abs=1e-5)
    assert len(solves) == 1

    sc.set_hamiltonian(heis + B*sum(sc.Sz))
    k = np.pi*np.arange(n)/n
    for i, (e, w, info) in enumerate(sweep()):
        assert info["reference_sector"] == {"Sz": -n}
        o = np.argsort(e)[::-1]
        assert np.asarray(e)[o] == pytest.approx(B + np.cos(k) - 1., abs=1e-5)
        weight = np.where(k == 0., 1., 2.)/n*np.cos(k*(i + 0.5))**2
        assert np.asarray(w)[o].real == pytest.approx(weight, abs=1e-4)
    assert len(solves) == 2


# -- the correlation entropy per site ------------------------------------

def _hubbard(cls, n=4, **kwargs):
    fc = cls(n, **kwargs)
    h = 0
    for i in range(n - 1):
        h = h + (1 + 0.3*i)*(fc.Cdagup[i]*fc.Cup[i+1]
                             + fc.Cdagdn[i]*fc.Cdn[i+1])
    h = h + h.get_dagger()
    for i in range(n):
        h = h + (1. + i)*fc.Nup[i]*fc.Ndn[i]
        h = h - 0.5*(1 + i)*(fc.Nup[i] + fc.Ndn[i])
        h = h + 0.05*(i + 1)*(fc.Nup[i] - fc.Ndn[i])
    fc.set_hamiltonian(h)
    return fc


def _entropy_per_site(cm):
    nu, u = np.linalg.eigh(cm)
    nu = np.clip(nu, 1e-12, 1 - 1e-12)
    m = np.abs(u)**2 @ (-(nu*np.log(nu) + (1 - nu)*np.log(1 - nu)))
    return m[0::2] + m[1::2]


@pytest.mark.parametrize("cls", [fermionchain.Spinful_Fermionic_Chain,
                                 fermionchain.Spinful_Fermionic_Chain_Native])
@pytest.mark.parametrize("mode", ["ED", "DMRG"])
def test_the_entropy_density_of_electrons_has_one_entry_per_site(cls, mode):
    """Both spins of a site add up on both spinful chains, and so do the
    particle and the hole part of the Nambu basis; the sum over the sites
    is the correlation entropy"""
    fc = _hubbard(cls, itensor_version="python")
    fc.maxm, fc.nsweeps, fc.cutoff = 64, 12, 1e-14
    wf = fc.get_gs(mode=mode)
    ref = _entropy_per_site(np.array(fc.get_correlation_matrix(wf=wf)))
    for basis in ("electron", "Nambu"):
        s = entanglement.get_correlation_entropy_density(fc, wf=wf,
                                                         basis=basis)
        assert s == pytest.approx(ref, abs=1e-8)
        assert np.sum(s) == pytest.approx(
            fc.get_correlation_entropy(wf=wf, basis=basis), abs=1e-8)
    assert wf.get_correlation_entropy_density() == pytest.approx(
        ref, abs=1e-8) # the same reading from the state


# -- the four-point tensor on v3 -----------------------------------------

def _tensor(wf, ctmode=None):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return np.asarray(wf.get_four_correlation_tensor(ctmode=ctmode))


@needs_v3
def test_v3_four_point_tensor_of_free_fermions():
    """<c+_i c_j c+_k c_l> = C_ij C_kl + C_il (delta_jk - C_kj) with C the
    exact correlation matrix of a chain with complex hoppings"""
    n = 6
    fc = fermionchain.Fermionic_Chain(n, itensor_version=3)
    hop = np.diag(0.8*(-1.)**np.arange(n)).astype(complex)
    for i in range(n - 1):
        hop[i, i+1] = (1. + 0.1*i)*np.exp(0.4j)
        hop[i+1, i] = np.conj(hop[i, i+1])
    fc.maxm, fc.nsweeps, fc.cutoff = 16, 14, 1e-14
    fc.set_hamiltonian(sum(hop[i, j]*fc.Cdag[i]*fc.C[j]
                           for i in range(n) for j in range(n)
                           if hop[i, j] != 0.))
    e, u = np.linalg.eigh(hop)
    occ = u[:, e < 0.]
    C = np.conj(occ) @ occ.T
    ref = (np.einsum("ij,kl->ijkl", C, C)
           + np.einsum("il,jk->ijkl", C, np.eye(n))
           - np.einsum("il,kj->ijkl", C, C))
    assert np.max(np.abs(ref.imag)) > 1e-2
    wf = fc.get_gs()
    for ctmode in (None, "batched", "sweep"):
        assert np.max(np.abs(_tensor(wf, ctmode) - ref)) < 1e-5


@needs_v3
@pytest.mark.parametrize("sector", [None, dict(Nf=4)])
@pytest.mark.parametrize("native", [False, True])
def test_v3_four_point_tensor_is_that_of_the_cpp_routes(native, sector):
    """The default and the batched engine against the C++ sweep (spinless)
    and folds (native spinful), on an interacting state of norm 1.3 with
    complex hoppings"""
    if native:
        n = 4
        fc = fermionchain.Spinful_Fermionic_Chain_Native(n, itensor_version=3)
        h = sum((0.9 + 0.2j)*(fc.Cdagup[i]*fc.Cup[i+1]
                              + fc.Cdagdn[i]*fc.Cdn[i+1])
                for i in range(n - 1))
        h = h + h.get_dagger() + 0.3*(fc.Nup[0] - fc.Ndn[0])
        h = h + sum(1.3*(fc.Nup[i] - .5)*(fc.Ndn[i] - .5) for i in range(n))
    else:
        n = 8
        fc = fermionchain.Fermionic_Chain(n, itensor_version=3)
        h = sum(np.exp(0.4j)*fc.Cdag[i]*fc.C[i+1] for i in range(n - 1))
        h = h + h.get_dagger()
        h = h + sum((fc.N[i] - .5)*(fc.N[i+1] - .5) for i in range(n - 1))
        h = h + sum(0.2*(-1)**i*fc.N[i] for i in range(n))
    fc.maxm, fc.nsweeps = 20, 8
    fc.set_hamiltonian(h)
    if sector:
        fc.set_conserved_sector(**sector)
    wf = 1.3*fc.get_gs()
    # the values below agree on every route, so the default is named here
    assert correlationentropy._four_correlation_tensor_default_ctmode(
        wf) == "batched"
    ref = _tensor(wf, "fold" if native else "sweep")
    assert np.max(np.abs(ref.imag)) > 1e-6
    for ctmode in (None, "batched"):
        assert np.max(np.abs(_tensor(wf, ctmode) - ref)) < 1e-10
