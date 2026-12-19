"""Tests of Route B of docs/nrg_pairing_plan.md: the exact NRG with a BCS
gap that keeps only the fermion parity and the spin, with the labels
(Q mod 2, 2Sz), for the models that the rotated frame of Route A cannot
take (an asymmetric band, an Anderson level away from eps_d = -U/2,
potential scattering). Every reference is a dense diagonalization of the
physical H with the pairing written out in plain Jordan-Wigner matrices,
or the other route on the same chain."""

import warnings

import numpy as np
import pytest

from dmrgpy import nrgspectral, wilsonchain

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

# complex energies of the resolvent comparisons, on the scale of the chains
ZS = np.linspace(-2.5, 2.5, 301) + 0.02j


def modes(nm):
    """Jordan-Wigner annihilation operators of nm modes, dense."""
    Z, a = np.diag([1.0, -1.0]), np.array([[0.0, 1.0], [0.0, 0.0]])
    out = []
    for j in range(nm):
        m = np.ones((1, 1))
        for o in [Z]*j + [a] + [np.eye(2)]*(nm - j - 1):
            m = np.kron(m, o)
        out.append(m)
    return out


def anderson_model(eps_d, Ud, B, tD, Delta, eps, t, q=0.0):
    """H of an Anderson level (eps_d N_d + Ud n_up n_dn + B S^z_d) that
    hops tD onto the first site of the Wilson chain (eps, t), with the
    pairing Delta (f^dag_up f^dag_dn + h.c.) on every chain site; the
    modes are (level, spin), then (site, spin), up before dn. Returns H
    and the tip vertices X^dag_s = d^dag_s + q f^dag_{0 s}."""
    L = len(eps)
    c = modes(2 + 2*L)
    du, dd, fu, fd = c[0], c[1], c[2::2], c[3::2]
    nu, nd = du.T @ du, dd.T @ dd
    H = eps_d*(nu + nd) + Ud*(nu @ nd) + 0.5*B*(nu - nd)
    for d, f in ((du, fu[0]), (dd, fd[0])):
        h = d.T @ f
        H = H + tD*(h + h.T)
    for k in range(L):
        H = H + eps[k]*(fu[k].T @ fu[k] + fd[k].T @ fd[k])
        pair = fu[k].T @ fd[k].T # f^dag_up f^dag_dn
        H = H + Delta*(pair + pair.T)
    for k in range(L - 1):
        for f in (fu, fd):
            h = f[k].T @ f[k+1]
            H = H + t[k]*(h + h.T)
    return H, {"up": du.T + q*fu[0].T, "dn": dd.T + q*fd[0].T}


def level_shell(eps_d, Ud, B, parity=True):
    """fermion_impurity_shell of the level alone, its blocks (Q, 2Sz) of
    one parity merged with parity=True."""
    c = modes(2)
    nu, nd = c[0].T @ c[0], c[1].T @ c[1]
    H = eps_d*(nu + nd) + Ud*(nu @ nd) + 0.5*B*(nu - nd)
    E, F, ops = nrgspectral.dense_cluster_blocks(H, [c[0]], [c[1]], v=0)
    return nrgspectral.fermion_impurity_shell(E, F, ops, flip=(B == 0.0),
                                              parity=parity)


def site_logz(eps, Delta):
    """ln of the partition function of each site alone, eps N +
    Delta (pair + h.c.), from its four levels: 0 and 2 eps mixed by
    Delta, and eps twice."""
    def logz(T):
        out = []
        for e in eps:
            h = np.array([[0.0, Delta], [Delta, 2.0*e]])
            lev = np.concatenate([np.linalg.eigvalsh(h), [e, e]])
            m = np.min(lev)
            out.append(-m/T + np.log(np.sum(np.exp(-(lev - m)/T))))
        return np.array(out)
    return logz


def asymmetric_chain(n, z=0.3, Lambda=4.0):
    """The Wilson chain of a band with the density of states 1 + 0.6 e on
    (-1, 1), whose eps_n are not zero (eps_0 = 0.2, the mean energy of
    the band)."""
    eps, t = wilsonchain.wilson_chain(n, Lambda=Lambda, band=(-1.0, 1.0),
                                      dos=lambda e: 1.0 + 0.6*e, z=z)
    assert abs(eps[0]) > 0.1
    return eps, t


def resolvent(w, W, zs=ZS):
    return np.array([np.sum(W/(z - w)) for z in zs])


def thermal_weights(E, T, tol):
    """Boltzmann weights, or at T = 0 the equal mixture of the states
    within tol of the ground state, which must be far from the next one."""
    if T > 0:
        p = np.exp(-(E - E[0])/T)
    else:
        p = (E - E[0] <= tol).astype(float)
        assert E[int(np.sum(p))] - E[0] > 10*tol
    return p/np.sum(p)


def lehmann(E, V, p, O):
    """Poles of sum_ab (p_a + p_b)|<a|O|b>|^2 delta(w - E_a + E_b)."""
    M = V.T @ O @ V
    return ((E[:, None] - E[None, :]).ravel(),
            (M*M*(p[:, None] + p[None, :])).ravel())


@pytest.mark.parametrize("keep,T,B", [(None, 0.0, 0.0), (None, 0.04, 0.03),
                                      (60, 0.0, 0.0), (60, 0.02, 0.03)])
def test_parity_labels_alone_give_the_charge_route(keep, T, B):
    """With no pairing (delta zeros) the labels (Q mod 2, 2Sz) and the
    merged blocks of an asymmetric level on an asymmetric chain give the
    spectrum of the labels (Q, 2Sz), untruncated and truncated, at T = 0
    and T > 0, with and without a field (measured 2e-14 to 4e-14 of the
    resolvent, the spectra to 9e-15). This checks the modulus of the
    labels alone, before any pairing."""
    eps, t = asymmetric_chain(4 if keep is None else 9)
    kw = dict(n=len(eps), wilson=(eps, t), keep=keep, T=T, D=1.0,
              bins_per_decade=None, su2=False)
    ra = nrgspectral.impurity_poles(level_shell(-0.25, 0.8, B, False), 0.05,
                                    **kw)
    rb = nrgspectral.impurity_poles(level_shell(-0.25, 0.8, B, True), 0.05,
                                    delta=np.zeros(len(eps)), **kw)
    if keep is not None:
        assert np.any(rb.nkept[1:] < 4*rb.nkept[:-1]) # it does truncate
    assert np.max(np.abs(np.sort(ra.spectrum) - np.sort(rb.spectrum))) < 1e-12
    ga = resolvent(*ra.by_operator["d_up"])
    gb = resolvent(*rb.by_operator["d_up"])
    assert np.max(np.abs(ga - gb)) < 1e-12*np.max(np.abs(ga))
    assert rb.total == pytest.approx(rb.sum_rule, abs=1e-12)


@pytest.mark.parametrize("T,B", [(0.0, 0.0), (0.0, 0.04), (0.05, 0.04),
                                 (0.08, 0.0)])
def test_anderson_level_with_a_gap_against_physical_ed(T, B):
    """An Anderson level away from eps_d = -U/2 on an asymmetric chain of
    three sites with the gap on every site, no truncation: the spectrum,
    the poles of d^dag_up and the sum rule are those of a dense
    diagonalization of the physical H. The pairing of the chain enters
    in the step (iterate's delta) on every site, and the full density
    matrix at T > 0 counts each later site with its own partition
    function (env_logz). Measured 5e-14 of the resolvent, the spectrum
    to 3e-15 and the sum rule to 1.3e-15."""
    eps, t = asymmetric_chain(3)
    Delta, Ud, eps_d = 0.12, 0.8, -0.25
    r = nrgspectral.impurity_poles(
        level_shell(eps_d, Ud, B), 0.05, n=3, wilson=(eps, t), keep=None,
        T=T, D=1.0, bins_per_decade=None, delta=Delta*np.ones(3),
        env_logz=site_logz(eps, Delta))
    H, X = anderson_model(eps_d, Ud, B, r.tD, Delta, eps, t)
    E, V = np.linalg.eigh(H)
    assert np.max(np.abs(np.sort(r.E0[-1] + r.spectrum) - E)) < 1e-12
    p = thermal_weights(E, T, nrgspectral.DEG_TOL*r.omega_n[-1])
    w, W = lehmann(E, V, p, X["up"])
    ga, gb = resolvent(*r.by_operator["d_up"]), resolvent(w, W)
    assert np.max(np.abs(ga - gb)) < 1e-12*np.max(np.abs(gb))
    assert r.sum_rule == pytest.approx(1.0, abs=1e-12)
    assert r.total == pytest.approx(1.0, abs=1e-12)


@pytest.mark.parametrize("T,store", [(0.06, "lean"), (0.06, "full"),
                                     (0.0, "lean")])
def test_decoupled_tail_counts_its_partition_function(T, store):
    """Three coupled sites and three more with t = 0, each with its own
    onsite energy and the pairing. The tail does not change the spectrum
    of the level, and the truncation (keep 70, first on the shell of the
    whole head, 256 states) acts on exact eigenstates, so the truncated
    result is the untruncated one of three sites, at T > 0
    only when each tail site counts with ln z_k of eps_k N + Delta
    (pair + h.c.) (measured 6e-15). With the pairing alone, eps_k left
    out, the resolvent moves by 1.9e-3 at T = 0.06, and with the 4 states
    at zero energy of a normal chain by 2.9e-4, so the test sees the
    choice to count eps_k."""
    eps, t = asymmetric_chain(3)
    Delta, Ud, eps_d, B = 0.12, 0.8, -0.25, 0.04
    tail = np.array([0.07, -0.11, 0.05])
    kw = dict(T=T, D=1.0, bins_per_decade=None)
    a = nrgspectral.impurity_poles(
        level_shell(eps_d, Ud, B), 0.05, n=3, wilson=(eps, t), keep=None,
        delta=Delta*np.ones(3), env_logz=site_logz(eps, Delta), **kw)
    e6, t6 = np.concatenate([eps, tail]), np.concatenate([t, np.zeros(3)])
    runs = {}
    for name, ez in (("full", e6), ("pairing only", np.zeros(6))):
        runs[name] = nrgspectral.impurity_poles(
            level_shell(eps_d, Ud, B), 0.05, n=6, wilson=(e6, t6), keep=70,
            store=store, delta=Delta*np.ones(6),
            env_logz=site_logz(ez, Delta), **kw)
    b = runs["full"]
    assert np.any(b.nkept[1:] < 4*b.nkept[:-1]) # it does truncate
    ga = resolvent(*a.by_operator["d_up"])
    gb = resolvent(*b.by_operator["d_up"])
    assert np.max(np.abs(ga - gb)) < 1e-12*np.max(np.abs(ga))
    assert b.total == pytest.approx(b.sum_rule, abs=1e-12)
    gc = resolvent(*runs["pairing only"].by_operator["d_up"])
    if T > 0:
        assert np.max(np.abs(ga - gc)) > 1e-3*np.max(np.abs(ga))


def test_parity_shell_takes_the_abelian_route():
    """A shell with the labels of a pairing has no route on multiplets
    yet (phase 5): su2="auto" takes the abelian route, su2=True raises,
    and the pairing needs such a shell, and such a shell the pairing."""
    eps, t = asymmetric_chain(3)
    kw = dict(n=3, wilson=(eps, t), keep=None, D=1.0, bins_per_decade=None)
    st = level_shell(-0.25, 0.8, 0.0)
    r = nrgspectral.impurity_poles(st, 0.05, delta=0.1*np.ones(3), **kw)
    assert r.su2 is False
    with pytest.raises(ValueError):
        nrgspectral.impurity_poles(st, 0.05, delta=0.1*np.ones(3), su2=True,
                                   **kw)
    with pytest.raises(ValueError):
        nrgspectral.impurity_poles(st, 0.05, su2=False, **kw)
    with pytest.raises(ValueError):
        nrgspectral.impurity_poles(level_shell(-0.25, 0.8, 0.0, False), 0.05,
                                   delta=0.1*np.ones(3), su2=False, **kw)
