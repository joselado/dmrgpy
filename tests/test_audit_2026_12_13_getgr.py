"""Fermionic_Chain.get_gr returns the retarded Green's function.

It returned a KPM density of "cdc" shifted by the total energy E0, with a
scipy.signal.hilbert analytic signal on top, and dropped the particle
channel: 1.05 relative error against the exact G^R of free fermions. It
now evaluates

    G^R_ij(w) = <c_i (w + i delta - (H - E0))^-1 c_j^dag>
              + <c_j^dag (w + i delta + (H - E0))^-1 c_i>

directly, by the exact Lehmann sum on ED and by the direct resolvent
solve of CVM_explicit on "python". The references here are built from
dense matrices of this file's own Jordan-Wigner operators, so they share
nothing with dmrgpy but the coefficients of H.
"""
import numpy as np
import pytest

from dmrgpy import fermionchain

DELTA = 0.15
ES = np.linspace(-3.0, 3.0, 17)


def _terms(n, t2=0.0, mu=0.3, v=0.0):
    """Bilinears (coef, a, b) of sum coef c_a^dag c_b and density pairs
    (v, a, b) of v n_a n_b: first-neighbor hopping 1, a complex
    second-neighbor hopping t2 (a flux through each triangle), mu on every
    site and 0.1 more on site 0, which lifts the degeneracies."""
    bil = []
    for k in range(n - 1):
        bil += [(1.0, k, k + 1), (1.0, k + 1, k)]
    for k in range(n - 2):
        bil += [(t2, k, k + 2), (np.conj(t2), k + 2, k)]
    for k in range(n):
        bil.append((mu + (0.1 if k == 0 else 0.0), k, k))
    dens = [(v, k, k + 1) for k in range(n - 1)] if v else []
    return bil, dens


def _chain(n, version, t2=0.0, mu=0.3, v=0.0):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    fc.maxm = 40
    fc.nsweeps = 12
    fc.cvm_weight_tol = 1e-6
    bil, dens = _terms(n, t2, mu, v)
    h = 0
    for c, a, b in bil:
        if c != 0:
            h = h + c * fc.Cdag[a] * fc.C[b]
    for c, a, b in dens:
        h = h + c * fc.N[a] * fc.N[b]
    fc.set_hamiltonian(h)
    return fc


def _dense_reference(n, i, j, t2=0.0, mu=0.3, v=0.0, es=ES, delta=DELTA):
    """G^R_ij from the dense many-body H of this file's own operators."""
    a = np.array([[0.0, 1.0], [0.0, 0.0]])  # annihilates |1>
    z = np.diag([1.0, -1.0])
    one = np.eye(2)
    cs = []
    for k in range(n):
        m = np.array([[1.0]])
        for l in range(n):
            m = np.kron(m, z if l < k else (a if l == k else one))
        cs.append(m.astype(complex))
    dim = 2 ** n
    H = np.zeros((dim, dim), dtype=complex)
    bil, dens = _terms(n, t2, mu, v)
    for c, p, q in bil:
        H += c * cs[p].conj().T @ cs[q]
    for c, p, q in dens:
        H += c * (cs[p].conj().T @ cs[p]) @ (cs[q].conj().T @ cs[q])
    ev, U = np.linalg.eigh(H)
    assert ev[1] - ev[0] > 0.05  # a unique ground state, else no reference
    gs, e0 = U[:, 0], ev[0]
    ci, cdj = cs[i], cs[j].conj().T
    out = []
    for w in es:
        x = np.linalg.solve((w + 1j * delta + e0) * np.eye(dim) - H, cdj @ gs)
        y = np.linalg.solve((w + 1j * delta - e0) * np.eye(dim) + H, ci @ gs)
        out.append(np.vdot(ci.conj().T @ gs, x) + np.vdot(cdj.conj().T @ gs, y))
    return np.array(out)


def _single_particle(n, i, j, t2=0.0, mu=0.3, es=ES, delta=DELTA):
    """[(w + i delta - T)^-1]_ij of the free-fermion matrix T."""
    bil, _ = _terms(n, t2, mu)
    T = np.zeros((n, n), dtype=complex)
    for c, p, q in bil:
        T[p, q] += c
    return np.array([np.linalg.inv((w + 1j * delta) * np.eye(n) - T)[i, j]
                     for w in es])


@pytest.mark.parametrize("i,j", [(2, 2), (1, 3)])
def test_free_reference_is_the_single_particle_resolvent(i, j):
    """The two references of this file agree, so the many-body one carries
    the sign and the order of the free-fermion G^R."""
    g = _dense_reference(5, i, j, t2=0.3j)
    ref = _single_particle(5, i, j, t2=0.3j)
    assert np.max(np.abs(g - ref)) < 1e-10 * np.max(np.abs(ref))


@pytest.mark.parametrize("i,j,t2,v", [
    (2, 2, 0.0, 0.0),   # poles on both sides of w=0
    (1, 3, 0.0, 0.0),   # the sign of the hole term
    (1, 3, 0.3j, 0.0),  # complex weights: the order of i and j
    (3, 1, 0.3j, 0.0),
    (1, 2, 0.3j, 0.7),  # interacting
])
def test_ed_matches_the_exact_green_function(i, j, t2, v):
    fc = _chain(5, "python", t2=t2, v=v)
    x, g = fc.get_gr(delta=DELTA, es=ES, i=i, j=j, mode="ED")
    ref = _dense_reference(5, i, j, t2=t2, v=v)
    assert np.allclose(x, ES)
    assert np.max(np.abs(g - ref)) < 1e-8 * np.max(np.abs(ref))


@pytest.mark.parametrize("n,i,j,t2,v", [
    (4, 1, 1, 0.0, 0.0),
    (4, 0, 2, 0.3j, 0.0),
    (5, 1, 2, 0.3j, 0.7),  # 5 sites: at 4 the interacting level is split by 0.02 only
])
def test_python_matches_the_exact_green_function(n, i, j, t2, v):
    fc = _chain(n, "python", t2=t2, v=v)
    import warnings
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        x, g = fc.get_gr(delta=DELTA, es=ES, i=i, j=j)
    ref = _dense_reference(n, i, j, t2=t2, v=v)
    err = np.max(np.abs(g - ref)) / np.max(np.abs(ref))
    if v == 0.0:
        assert err < 1e-3
    else:
        # next to a pole (w = -2.625) two solves miss their certificate,
        # 4.2e-3 off on "python" and v3 alike and not cured by more
        # sweeps (measured 2026-12-13): the result must come warned
        assert err < 1e-2
        assert any("certificate" in str(x.message) for x in w)


def test_spectral_function_is_minus_im_over_pi_and_positive():
    """-Im G^R_ii/pi is the local spectral function: non-negative, with
    the weight of both the particle and the hole side."""
    es = np.linspace(-6.0, 6.0, 1201)
    fc = _chain(5, "python")
    _, g = fc.get_gr(delta=0.05, es=es, i=2, j=2, mode="ED")
    a = -g.imag / np.pi
    assert np.min(a) > -1e-12
    dw = es[1] - es[0]
    # Lorentzian tails beyond |w|=6 hold about 2*delta/(pi*4) of the weight
    assert abs(np.sum(a) * dw - 1.0) < 0.02
    assert np.sum(a[es < 0]) * dw > 0.1 and np.sum(a[es > 0]) * dw > 0.1


@pytest.mark.parametrize("bad", [
    dict(delta=0.0), dict(delta=-0.1), dict(i=5), dict(i=-1), dict(j=1.0),
    dict(es=np.array([[0.0, 1.0]])), dict(es=np.array([0.0, np.nan])),
])
def test_bad_arguments_raise(bad):
    fc = _chain(5, "python")
    with pytest.raises(ValueError):
        fc.get_gr(**dict(dict(delta=0.1, es=ES), **bad))


def test_conserved_sector_and_non_hermitian_raise():
    fc = _chain(4, "python")
    fc.set_conserved_sector(Nf=2)
    for mode in ("DMRG", "ED"):
        with pytest.raises(NotImplementedError):
            fc.get_gr(delta=0.1, es=ES, mode=mode)
    fc = fermionchain.Fermionic_Chain(4, itensor_version="python")
    fc.set_hamiltonian(sum(fc.Cdag[k] * fc.C[k + 1] + 0.5 * fc.Cdag[k + 1]
                           * fc.C[k] for k in range(3)))
    with pytest.raises(NotImplementedError):
        fc.get_gr(delta=0.1, es=ES, mode="ED")
