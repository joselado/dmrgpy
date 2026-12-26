"""The half-sweep implicit evolution behind the imaginary-time route of a
non-Hermitian gs_energy() (pyitensor/implicitevol.py, mpscpp3's
Chain::implicit_evolve_with) and what nhlevels.py builds on it: the shift at
the complex energy, the cap of the step, the lower Ritz values that are
followed (_resolve_low) and the left state by inverse iteration. Against ED."""

import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, nhlevels, spinchain
from dmrgpy import mps

from test_nh_levels import _ed, no_fallback  # noqa: F401 (a fixture)

VERSIONS = [
    pytest.param(3, id="v3", marks=pytest.mark.skipif(
        not cppext.available(3),
        reason="requires the compiled mpscpp3 (ITensor v3) extension")),
    pytest.param("python", id="python"),
]


def _random_chain(n, version, seed, s):
    """Random first-neighbor couplings and fields with imaginary parts s
    times the real ones"""
    r = np.random.default_rng(seed)
    c = spinchain.Spin_Chain(["S=1/2"] * n, itensor_version=version)
    ops, h = [c.Sx, c.Sy, c.Sz], 0
    for i in range(n - 1):
        for a in ops:
            for b in ops:
                h = h + (r.normal() + 1j * s * r.normal()) * a[i] * b[i + 1]
    for i in range(n):
        for a in ops:
            h = h + 0.5 * (r.normal() + 1j * s * r.normal()) * a[i]
    c.set_hamiltonian(h)
    c.maxm = 16
    return c


def _lossy_chain(n, version, g):
    """Fermions with a loss that grows along the chain: the levels spread
    far in Im"""
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h + c.Cdag[i] * c.C[i + 1] + c.Cdag[i + 1] * c.C[i]
        h = h + c.N[i] * c.N[i + 1]
    for i in range(n):
        h = h - 1j * g * (1 + 0.1 * i) * c.N[i]
    c.set_hamiltonian(h)
    c.maxm = 16
    return c


def _hopping(n, version, tr, tl):
    c = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h + tr * c.Cdag[i] * c.C[i + 1] + tl * c.Cdag[i + 1] * c.C[i]
        h = h + (c.N[i] - 0.5) * (c.N[i + 1] - 0.5)
    c.set_hamiltonian(h)
    return c


@pytest.mark.parametrize("version", VERSIONS)
def test_steps_are_the_cayley_factors_and_the_resolvents(version):
    """At full bond dimension one half-sweep solves the last bond with the
    whole space of the others: a short step equals the dense operator to the
    order of the split, and the resolvent of an eigenvector returns it."""
    np.random.seed(1)
    c = _random_chain(4, version, 3, 0.5)
    c.cutoff = 1e-14
    s = nhlevels._prepare(c)
    H = c.hamiltonian
    Hop = s.build_operator(H.to_terms())
    M = np.array(c.get_ED_obj().get_hamiltonian().todense())
    ev = np.linalg.eigvals(M)
    e0 = ev[np.argmin(ev.real)]
    wf = mps.random_mps(c)
    betas = [0.5, 1., 2., 4., 8., 8., 8., 8., 8., 8.]
    out = s.implicit_evolve_with(Hop, wf.cpp_handle, betas, 1,
                                 shift=e0 + 1e-3)
    x = mps.MPS(c, cpp_handle=out[0])
    assert abs(x.dot(x) - 1) < 1e-10
    r = H * x - e0 * x
    assert abs(r.dot(r))**0.5 < 1e-4
    y = mps.MPS(c, cpp_handle=s.implicit_evolve_with(
        Hop, x.cpp_handle, [1., 3.], 1)[0])
    assert abs(abs(y.dot(x)) - 1) < 1e-7


@pytest.mark.parametrize("version", VERSIONS)
def test_level_of_a_chain_with_strong_loss(version, no_fallback):
    """The levels of a lossy chain spread over many units in Im. With the
    shift at the real part of <H> alone the state stopped between them."""
    c = _lossy_chain(7, version, 0.9)
    ev = _ed(c)
    np.random.seed(5)
    e = c.gs_energy()
    assert abs(e - ev[np.argmin(ev.real)]) < 1e-5
    assert c._nh_last_residual[0] < 1e-4


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("seed", [18, 20])
def test_lowest_level_far_in_im_of_the_next_one(version, seed, no_fallback):
    """Imaginary couplings twice the real ones: the two lowest levels are
    0.03 to 0.08 apart in Re and several units in Im. Long steps without
    DT_MAX ended on the upper one, certified and with no warning."""
    c = _random_chain(6, version, seed, 2.0)
    ev = _ed(c)
    np.random.seed(seed + 7)
    e = c.gs_energy()
    assert e.real == pytest.approx(ev.real.min(), abs=1e-4)
    assert np.min(np.abs(ev - e)) < 1e-4


def test_a_lower_ritz_value_is_followed():
    """_resolve_low alone: from a state with a small part of the lowest
    level, whose Ritz value has not converged, it returns that level."""
    c = _random_chain(6, "python", 30, 2.0)
    H = c.hamiltonian
    s = nhlevels._prepare(c)
    M = np.array(c.get_ED_obj().get_hamiltonian().todense())
    ev = np.linalg.eigvals(M)
    ev = ev[np.argsort(ev.real)]
    Hop = s.build_operator(H.to_terms())
    np.random.seed(2)
    wf = mps.random_mps(c)
    near = [mps.MPS(c, cpp_handle=s.implicit_evolve_with(
        Hop, wf.cpp_handle, [1.] * k, 1, shift=e)[0])
        for e, k in ((ev[0], 8), (ev[1], 12))]
    states = [near[1], near[1] + 1e-3 * near[0]]
    ritz = nhlevels._rayleigh_ritz(states, H)
    pick = min(ritz, key=lambda p: p[1])
    assert abs(pick[0] - ev[1]) < 1e-3
    _, p, low = nhlevels._resolve_low(c, H, states, ritz, states, pick, None,
                                      1e-4)
    assert abs(p[0] - ev[0]) < 1e-4
    assert low is None


@pytest.mark.parametrize("version", VERSIONS)
def test_left_state_by_inverse_iteration(version, monkeypatch):
    """A non-reciprocal chain, H^T != H: the left state comes from the
    resolvents at the level found, without an evolution under H^dagger, and
    pairs with the right one."""
    c = _hopping(8, version, 1.4, 0.6)
    H = c.hamiltonian
    runs = []
    real = nhlevels._evolve
    monkeypatch.setattr(nhlevels, "_evolve",
                        lambda *a, **k: runs.append(1) or real(*a, **k))
    np.random.seed(3)
    e = c.gs_energy()
    assert runs == [1]  # the right state only
    ev = _ed(c)
    assert abs(e - ev[np.argmin(ev.real)]) < 1e-6
    r, l = c.wf0, c.nh_left_wf
    d = H.get_dagger() * l - np.conj(e) * l
    assert abs(d.dot(d))**0.5 / abs(l.dot(l))**0.5 < 1e-4
    assert abs(l.dot(r)) > 0.01 * abs(l.dot(l))**0.5


def test_real_and_complex_arithmetic_agree():
    """A real H from a real start runs in float64, with the same states."""
    from dmrgpy.pyitensor import implicitevol as iev
    c = _hopping(6, "python", 1.1, 0.9)
    s = nhlevels._prepare(c)
    Hop = s.build_operator(c.hamiltonian.to_terms())
    np.random.seed(4)
    wf = s.random_mps(real=True)
    a, b = iev.Evolver(wf, Hop), iev.Evolver(wf * 1j, Hop)
    assert a.one.dtype == float and b.one.dtype == complex
    for beta in (0.1, 0.5, 2.0):
        a.step(beta, None, 1e-12, 16)
        b.step(beta, None, 1e-12, 16)
    assert a.one.dtype == float
    assert abs(abs(s.overlap(a.mps(), b.mps())) - 1) < 1e-9
    a.step(1.0 + 0.2j, None, 1e-12, 16)
    assert a.one.dtype == complex


@pytest.mark.parametrize("make", [
    lambda: _random_chain(5, "python", 2, 1.0),
    lambda: _lossy_chain(5, "python", 0.4)])
def test_steps_are_bounded_by_the_spread_in_im(make):
    """The bound of the distance in Im holds against ED, and the steps
    follow it."""
    c = make()
    H = c.hamiltonian
    u, spread = nhlevels._unit(H), nhlevels._im_spread(c, H)
    ev = _ed(c)
    assert ev.imag.max() - ev.imag.min() <= spread * (1 + 1e-9)
    g = nhlevels._grid(c, H, None, nhlevels.NSTEPS)
    assert g.sum() == pytest.approx(nhlevels.TAU / u)
    assert g.max() <= max(nhlevels.DT_MAX / u,
                          nhlevels.DT_SPREAD / spread) * (1 + 1e-9)


@pytest.mark.parametrize("version", VERSIONS)
def test_steps_in_a_sector_keep_it(version):
    """Fermions with random complex terms at Nf = 3, whose lowest levels lie
    in other sectors: the levels of the sector, each with its vector."""
    r = np.random.default_rng(5)
    c = fermionchain.Fermionic_Chain(7, itensor_version=version)
    z = lambda: r.normal() + 1j * r.normal()
    h = sum(z() * c.Cdag[i] * c.C[i + 1] + z() * c.Cdag[i + 1] * c.C[i]
            + z() * c.N[i] * c.N[i + 1] for i in range(6))
    h = h + sum(z() * c.N[i] for i in range(7))
    c.set_hamiltonian(h)
    c.maxm = 20
    everything = _ed(c)
    c.set_conserved_sector(Nf=3)
    ev = np.array(c.get_excited(mode="ED", n=6))
    assert everything.real.min() < ev.real.min() - 0.1
    np.random.seed(1)
    es, rs, wfs = c.get_nh_levels(vectors=True)
    assert abs(es[0] - ev[0]) < 1e-5
    x, nf = wfs[0], sum(c.N)
    assert abs(x.dot(nf * x) / x.dot(x) - 3) < 1e-9
    d = h * x - es[0] * x
    assert abs(d.dot(d) / x.dot(x))**0.5 < 1e-3


def test_the_labels_of_a_state_in_a_sector():
    """Steps in both directions leave the bond labels right: the entries
    outside the charge blocks are zero, and the norm is one."""
    from dmrgpy.pyitensor import implicitevol as iev
    c = _hopping(7, "python", 1.2, 0.8)
    c.set_conserved_sector(Nf=2)
    s = nhlevels._prepare(c)
    Hop = s.build_operator(c.hamiltonian.to_terms())
    np.random.seed(4)
    g = s._grading()
    e = iev.Evolver(s.random_mps(), Hop, grading=g)
    for k in range(3):
        e.step(0.4 * (k + 1), None, 1e-12, 12)
        out = e.mps()
        assert g.is_graded(out)
        assert g.sector_of(out) == [("Nf", 2)]
        assert abs(s.overlap(out, out) - 1) < 1e-12


@pytest.mark.parametrize("version", VERSIONS)
def test_real_chain_with_hoppings_of_opposite_sign(version):
    """A real H whose hoppings to the left and to the right have opposite
    signs: the lowest levels are 0.02 apart in Re and 4.7 in Im. The Ritz
    value of the lowest had a residual of a hundredth of H, which was not
    small against the unit c = 1 of the certificate, and the upper level came
    back certified."""
    r = np.random.default_rng(4)
    n, c = 7, fermionchain.Fermionic_Chain(7, itensor_version=version)
    h = 0
    for i in range(n - 1):
        t, d = 0.3 * r.normal(), 3 * r.uniform(0.5, 1.5)
        h = h + (t + d) * c.Cdag[i] * c.C[i + 1]
        h = h + (t - d) * c.Cdag[i + 1] * c.C[i]
        h = h + 0.5 * r.normal() * c.N[i] * c.N[i + 1]
    c.set_hamiltonian(h + sum(0.5 * r.normal() * c.N[i] for i in range(n)))
    c.maxm = 16
    ev = _ed(c)
    np.random.seed(4)
    assert c.gs_energy().real == pytest.approx(ev.real.min(), abs=1e-4)


@pytest.mark.parametrize("version", VERSIONS)
def test_level_of_nh_dmrg_above_the_imaginary_time_one(version):
    """NH-DMRG ended on an excited level with a residual of zero, above the
    value of an imaginary-time pair that had missed the tolerance, and that
    level came back without a warning."""
    from dmrgpy import nhdmrg
    from dmrgpy.multioperatortk.staticoperator import symbolic
    c = _random_chain(6, version, 30, 2.0)
    ev = _ed(c)
    ev = ev[np.argsort(ev.real)]
    H = symbolic(c.hamiltonian)
    Hc, Hcd, up, rscale, e_id = nhdmrg.certificate_scales(H)

    def certificate(*x):
        return nhdmrg._certificate(Hc, Hcd, up, rscale, e_id, *x)
    excited = (complex(ev[-1]), None, None)
    E, psil, psir = nhlevels._lower_pair(self=c, H=H, tol=1e-4, E=ev[0],
                                         pair=excited, certificate=certificate)
    assert E.real == pytest.approx(ev[0].real, abs=1e-4)
    assert certificate(E, psil, psir) < 1e-4
    lowest = (complex(ev[0]), None, None)
    assert nhlevels._lower_pair(c, H, 1e-4, ev[0], lowest, certificate) \
        is lowest


def test_get_nh_levels_follows_a_lower_ritz_value(monkeypatch):
    """get_nh_levels() from states that hold little of the lowest level: its
    Ritz value has not converged, and the level is followed as in
    gs_energy(). It was left out of the list."""
    c = _random_chain(6, "python", 30, 2.0)
    s = nhlevels._prepare(c)
    M = np.array(c.get_ED_obj().get_hamiltonian().todense())
    ev = np.linalg.eigvals(M)
    ev = ev[np.argsort(ev.real)]
    Hop = s.build_operator(c.hamiltonian.to_terms())
    np.random.seed(2)
    wf = mps.random_mps(c)
    near = [mps.MPS(c, cpp_handle=s.implicit_evolve_with(
        Hop, wf.cpp_handle, [1.] * k, 1, shift=e)[0])
        for e, k in ((ev[0], 6), (ev[1], 12))]
    monkeypatch.setattr(nhlevels, "_right_states",
                        lambda *a: [near[1], near[1] + 0.1 * near[0]])
    es, rs, wfs = c.get_nh_levels(vectors=True)
    assert abs(es[0] - ev[0]) < 1e-3
    d = c.hamiltonian * wfs[0] - es[0] * wfs[0]
    assert abs(d.dot(d) / wfs[0].dot(wfs[0]))**0.5 < 1e-2
