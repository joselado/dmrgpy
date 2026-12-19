"""Tests of nrgpairing: the exact NRG of a spin on the Wilson chain of a
BCS band in the rotated frame (Route A, phase 1 of
docs/nrg_pairing_plan.md)."""

import numpy as np
import pytest
import scipy.sparse as sps

from dmrgpy import nrgpairing, nrgspectral, wilsonchain, ysr

# complex energies of the resolvent comparisons, on the scale of the chains
ZS = np.linspace(-2.5, 2.5, 301) + 0.02j


def physical_model(ns, site, Js, JK, B, U, Delta, eps, t):
    """H of ns spins 1/2 on the Wilson chain (eps, t) with the pairing
    Delta (f^dag_up f^dag_dn + h.c.) on every site, written out in the f
    fermions (Jordan-Wigner modes (site, spin), up before dn, after the
    spins); the two tip vertices X^dag_up, X^dag_dn of site 0; and
    f^dag_{0 up}, f^dag_{0 dn}; all sparse, and the spin operators of the
    tip spin, S^z and S^+."""
    n, nm = len(eps), 2*len(eps)
    Zm = sps.diags([1.0, -1.0])
    a = sps.csr_matrix(np.array([[0.0, 1.0], [0.0, 0.0]]))
    c = []
    for j in range(nm):
        m = sps.identity(2**ns, format="csr")
        for o in [Zm]*j + [a] + [sps.identity(2)]*(nm - j - 1):
            m = sps.kron(m, o, format="csr")
        c.append(m)
    sz = sps.diags([0.5, -0.5])
    sp = sps.csr_matrix(np.array([[0.0, 1.0], [0.0, 0.0]]))

    def spin(o, i):
        m = sps.kron(sps.identity(2**i), o)
        m = sps.kron(m, sps.identity(2**(ns - i - 1)))
        return sps.kron(m, sps.identity(4**n), format="csr")

    Sz = [spin(sz, i) for i in range(ns)]
    Sp = [spin(sp, i) for i in range(ns)]
    up, dn = c[0], c[1]
    szl, spl = 0.5*(up.T @ up - dn.T @ dn), up.T @ dn
    H = JK*(Sz[site] @ szl + 0.5*(Sp[site] @ spl.T + Sp[site].T @ spl))
    for i in range(ns - 1):
        H = H + Js*(Sz[i] @ Sz[i+1] + 0.5*(Sp[i] @ Sp[i+1].T
                                            + Sp[i].T @ Sp[i+1]))
    for i in range(ns):
        H = H + B*Sz[i]
    for k in range(n):
        u, d = c[2*k], c[2*k+1]
        H = H + eps[k]*(u.T @ u + d.T @ d)
        pair = u.T @ d.T # f^dag_up f^dag_dn
        H = H + Delta*(pair + pair.T)
    for k in range(n - 1):
        for s in (0, 1):
            h = c[2*k+s].T @ c[2*k+2+s]
            H = H + t[k]*(h + h.T)
    one = sps.identity(H.shape[0], format="csr")
    X = {"up": 0.5*(up.T @ (U*one + Sz[site]) + dn.T @ Sp[site]),
         "dn": 0.5*(up.T @ Sp[site].T + dn.T @ (U*one - Sz[site]))}
    return H, X, {"up": up.T, "dn": dn.T}, (Sz[site], Sp[site], szl, spl)


def dense(*ops):
    return [o.toarray() for o in ops]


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


def merged(w1, W1, w2, W2, tol=1e-9):
    """The weight and the first moment of two sets of poles on every
    cluster of their joint energies (poles closer than tol), so that
    degenerate poles compare in any order."""
    w = np.concatenate([w1, w2])
    order = np.argsort(w)
    cid = np.empty(len(w), dtype=int)
    cid[order] = np.cumsum(np.concatenate([[0], np.diff(w[order]) > tol]))
    m = cid.max() + 1
    out = []
    for i, ww, WW in ((cid[:len(w1)], w1, W1), (cid[len(w1):], w2, W2)):
        out.append(np.concatenate([np.bincount(i, weights=WW, minlength=m),
                                   np.bincount(i, weights=WW*ww, minlength=m)]))
    return out


@pytest.mark.parametrize("ns,site,B,T,U,operators", [
    (1, 0, 0.0, 0.0, 0.3, "tip"), (2, 1, 0.0, 0.05, 0.2, "tip"),
    (1, 0, 0.03, 0.0, 0.3, "tip"), (1, 0, 0.03, 0.06, 0.3, "tip"),
    (2, 1, 0.02, 0.0, -0.2, "tip"), (2, 0, 0.02, 0.08, 0.25, "tip"),
    (1, 0, 0.03, 0.05, 0.0, "ldos"), (1, 0, 0.03, 0.0, 0.0, "ldos")])
def test_untruncated_route_a_equals_physical_ed(ns, site, B, T, U, operators):
    """keep=None on three Wilson sites with the gap: the spectrum of the
    physical H (the rotated one plus the constant, Delta on three sites),
    the poles of X^dag_up and of X^dag_dn, and the sum rule are those of a
    dense diagonalization of H with the pairing written out in the f
    fermions. B = 0 takes the flip average of the engine and a degenerate
    ground manifold. U and a field leave no symmetry that could hide a sign
    of the transformation or of the vertex: with the two spins of the mirror
    swapped, the mirror taken at +U, or site 0 staggered against the rest
    of the chain, the poles were 1e-2 to 1e-1 off (measured 4e-14 here).
    The sum rule is that of U^2/2 + 3/8 - S.s_0, which is even in U and the
    same in both frames, so it checks the completeness of the Lehmann sum
    only."""
    n, Delta, Js, JK = 3, 0.15, 0.3, 0.4
    eps, t = wilsonchain.wilson_chain(n, Lambda=4.0, band=(-1.0, 1.0), z=0.3)
    om, wt, info = nrgpairing.pairing_poles(
        ns=ns, n=n, site=site, Js=Js, JK=JK, Delta=Delta, B=B, U=U, z=0.3,
        Lambda=4.0, keep=None, T=T, operators=operators)
    r = info["result"]
    assert info["constant"] == pytest.approx(Delta, abs=1e-15)
    assert info["eps_dropped"] < 1e-13
    H, X, F, S = physical_model(ns, site, Js, JK, B, U, Delta, eps, t)
    ops = dict(zip(("up", "dn"), dense(*(X if operators == "tip" else F)
                                       .values())))
    E, V = np.linalg.eigh(H.toarray())
    assert np.max(np.abs(np.sort(info["E0"][-1] + r.spectrum) - E)) < 1e-12
    p = thermal_weights(E, T, nrgspectral.DEG_TOL*r.omega_n[-1])
    rho = (V*p) @ V.T
    rule = 0.0
    for s in ("up", "dn"):
        w, W = lehmann(E, V, p, ops[s])
        a, b = merged(*info["by_spin"][s], w, W)
        assert np.max(np.abs(a - b)) < 1e-12
        O = ops[s]
        rule += np.trace(rho @ (O @ O.T + O.T @ O))
    if operators == "tip": # sum_a {X_a, X^dag_a} = U^2/2 + 3/8 - S.s_0
        Sz, Sp, szl, spl = dense(*S)
        Ss = Sz @ szl + 0.5*(Sp @ spl.T + Sp.T @ spl)
        assert rule == pytest.approx(U**2/2 + 3/8 - np.trace(rho @ Ss),
                                     abs=1e-12)
    assert info["sum_rule"] == pytest.approx(rule, abs=1e-12)
    assert info["total"] == pytest.approx(rule, abs=1e-12)
    assert np.sum(wt) == pytest.approx(rule, abs=1e-12)


@pytest.mark.parametrize("T,B", [(0.0, 0.0), (1e-3, 0.0), (0.0, 0.01)])
def test_zero_gap_is_the_normal_route(T, B):
    """At Delta = 0 the rotated chain is the normal chain with its eps
    dropped, so the shells and the poles of A at U are those of
    nrgspectral.chain_poles on that chain, bit for bit. The half sum of A
    at U and the mirrored A at -U is its curve by particle-hole symmetry,
    also under truncation (measured 3e-14 of the peak at T = 0 and at
    T = 1e-3, and 1e-14 at T = 0 on 20 sites at keep 200, with and without
    a field). With a field the two spins of the mirror differ, so a swap
    shows there."""
    n, keep, U, JK = 12, 80, 0.3, 0.3
    eps, t = wilsonchain.wilson_chain(n, Lambda=4.0, band=(-1.0, 1.0), z=0.2)
    kw = dict(ns=1, n=n, JK=JK, U=U, B=B, Lambda=4.0, keep=keep, T=T)
    om, wt, info = nrgpairing.pairing_poles(Delta=0.0, z=0.2, **kw)
    r = info["result"]
    ref = nrgspectral.chain_poles(wilson=(np.zeros(n), t),
                                  bins_per_decade=None, **kw)
    assert np.any(r.nkept[1:] < 4*r.nkept[:-1]) # it does truncate
    for x in ("E0", "spectrum", "nkept", "omega_n"):
        assert np.array_equal(getattr(r, x), getattr(ref, x))
    for s in ("up", "dn"):
        for x, y in zip(r.by_operator[s], ref.by_operator[s]):
            assert np.array_equal(x, y)
    zs = np.concatenate([-np.logspace(-5, 0, 30), np.logspace(-5, 0, 30)])
    zs = zs + 0.3j*np.abs(zs)
    for s in ("up", "dn"):
        w1, W1 = info["by_spin"][s]
        w2, W2 = ref.by_operator[s]
        A1 = np.array([-np.imag(np.sum(W1/(z - w1))) for z in zs])/np.pi
        A2 = np.array([-np.imag(np.sum(W2/(z - w2))) for z in zs])/np.pi
        assert np.max(np.abs(A1 - A2)) < 1e-10*np.max(A2)
    assert info["total"] == pytest.approx(info["sum_rule"], abs=1e-12)


def test_a_band_that_is_not_symmetric_is_refused():
    """An onsite energy of the band becomes a pairing in the rotated frame,
    so Route A raises above rounding instead of dropping it."""
    eps, t = wilsonchain.wilson_chain(4, Lambda=4.0, band=(-1.0, 1.0))
    eps = eps + np.array([0.0, 1e-6, 0.0, 0.0])
    with pytest.raises(ValueError):
        nrgpairing.pairing_poles(n=4, wilson=(eps, t), Delta=0.1, keep=None)


@pytest.mark.parametrize("T,store", [(0.0, "lean"), (0.15, "lean"),
                                     (0.15, "full")])
def test_decoupled_tail_at_finite_gap(T, store):
    """Three coupled Wilson sites and three with t = 0. The exact spectrum
    does not depend on the tail, and the truncation by keep acts on exact
    eigenstates of the head, so the truncated complete-basis result must
    be the untruncated one of the three sites. A tail site keeps its
    staggered energy +-Delta at every scale, which the full density
    matrix has to count at T > 0 (env_eps of nrgspectral.spectral_poles):
    with 4 states at zero energy per site it was 0.15 of the scale off at
    T = 0.15 (measured 8e-16 here). The lean and the full storage read
    the factor from the same place."""
    eps, t = wilsonchain.wilson_chain(3, Lambda=4.0, band=(-1.0, 1.0), z=0.2)
    kw = dict(ns=1, site=0, JK=0.4, B=0.02, U=0.2, T=T, Delta=0.15,
              Lambda=4.0)
    _, _, a = nrgpairing.pairing_poles(n=3, wilson=(eps, t), keep=None, **kw)
    _, _, b = nrgpairing.pairing_poles(
        n=6, wilson=(np.zeros(6), np.concatenate([t, np.zeros(3)])),
        keep=33, store=store, **kw)
    r = b["result"]
    assert np.any(r.nkept[1:] < 4*r.nkept[:-1]) # it does truncate
    if T > 0:
        assert np.sum(r.discarded_weight[:-1]) > 0.1
    for s in ("up", "dn"):
        ga = resolvent(*a["by_spin"][s])
        gb = resolvent(*b["by_spin"][s])
        assert np.max(np.abs(ga - gb)) < 1e-12*np.max(np.abs(ga))
    assert b["total"] == pytest.approx(b["sum_rule"], abs=1e-12)


def test_physical_ground_energy_of_every_shell():
    """The engine energy of shell k plus Delta sum_{m<=k} (-1)^m is the
    ground energy of the physical subchain of sites 0..k, for one to five
    sites, which tests the constant at both parities of the length
    (measured 7e-15)."""
    n, Delta, JK, B = 5, 0.15, 0.4, 0.02
    eps, t = wilsonchain.wilson_chain(n, Lambda=4.0, band=(-1.0, 1.0), z=0.3)
    _, _, info = nrgpairing.pairing_poles(
        n=n, JK=JK, B=B, Delta=Delta, z=0.3, Lambda=4.0, keep=None,
        operators="ldos")
    for k in range(n):
        H = physical_model(1, 0, 0.0, JK, B, 0.0, Delta, eps[:k+1], t[:k])[0]
        e0 = np.linalg.eigvalsh(H.toarray())[0]
        assert info["E0"][k] == pytest.approx(e0, abs=1e-12)


def test_kondo_chain_with_a_gap_against_its_ed_stm_spectrum():
    """The conventions of ysr: the curve of ysr.get_stm_spectrum(mode="ED")
    on ysr.kondo_chain(3, Delta), which writes the pairing on the native
    sites, is the Lorentzian of the poles of Route A (measured 2.1e-14 of
    the peak)."""
    J, B, U, z, Delta, delta = 0.4, 0.03, 0.3, 0.3, 0.15, 0.03
    es = np.linspace(-1.5, 1.5, 301)
    fc = ysr.kondo_chain(3, J=J, Delta=Delta, Lambda=4.0, B=B, z=z,
                         itensor_version="python")
    _, A = ysr.get_stm_spectrum(fc, es, delta=delta, U=U, mode="ED",
                                submode="ED")
    om, wt, info = nrgpairing.pairing_poles(n=3, JK=J, Delta=Delta, B=B, U=U,
                                            z=z, Lambda=4.0, keep=None)
    L = np.sum(wt[None, :]*delta/np.pi
               /((es[:, None] - om[None, :])**2 + delta**2), axis=1)
    assert np.max(np.abs(np.real(A) - L)) < 1e-10*np.max(np.real(A))


def test_a_complex_hopping_is_refused():
    """With pairing the phase of a hopping is not a gauge, so the rotated
    frame of a real chain does not hold."""
    eps, t = wilsonchain.wilson_chain(4, Lambda=4.0, band=(-1.0, 1.0))
    with pytest.raises(ValueError):
        nrgpairing.pairing_poles(n=4, wilson=(eps, t*np.exp(0.3j)),
                                 Delta=0.1, keep=None)
