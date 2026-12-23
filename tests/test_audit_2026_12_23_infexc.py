"""Excitations of a fermionic infinite chain against free fermions, the
effective Hamiltonian of the ansatz against its term-by-term reference,
and the window of kpm_finite that no DMRG solves (infinitechain.py,
pyitensor/idmrg_excitations.py).

The MPS is in the Jordan-Wigner language. A level that changes the fermion
parity carries the string of the fermion, so its momentum is the one of
sum_n e^{ikn} c^dag_n |GS>, and in the topological phase of a Kitaev chain
it is a domain wall of the symmetry-broken MPS. References: the bands of
the SSH chain, of a filled and of an empty band, and the Bogoliubov
spectrum and coherence factors of the Kitaev chain."""
import numpy as np
import pytest

from dmrgpy import cppext, infinitechain
from dmrgpy.pyitensor import idmrg
from dmrgpy.pyitensor import idmrg_excitations as ie

# a product state at maxm=1 never passes the VUMPS gauge test
pytestmark = pytest.mark.filterwarnings("ignore::RuntimeWarning")

VERSIONS = ["python", pytest.param(3, marks=pytest.mark.skipif(
    not cppext.available(3), reason="the v3 extension is not compiled"))]
T1, T2 = 1.0, 0.3
_CHAINS = {}


def _cached(key, make):
    if key not in _CHAINS:
        ic = make()
        ic.gs_energy()
        _CHAINS[key] = ic
    return _CHAINS[key]


def ssh(version):
    """One fermion per cell: bands +-|t1 + t2 e^{ik}|, the lower one full."""
    def make():
        ic = infinitechain.Infinite_Many_Body_Chain(
            [0, 0], itensor_version=version)
        g = ic.get_operator
        ic.set_hamiltonian(
            -T1*(g("Cdag", 0)*g("C", 1) + g("Cdag", 1)*g("C", 0))
            - T2*(g("Cdag", 1)*g("C", 0, "R") + g("Cdag", 0, "R")*g("C", 1)))
        ic.maxm, ic.maxiter = 4, 500
        return ic
    return _cached(("ssh", version), make)


def band(version, mu, maxm=1, phi=0.0):
    """-(e^{i phi} c^dag_i c_{i+1} + h.c.) - mu n: full for mu=3, empty for
    mu=-3."""
    def make():
        ic = infinitechain.Infinite_Many_Body_Chain(
            [0], itensor_version=version)
        g = ic.get_operator
        ic.set_hamiltonian(
            -(complex(np.exp(1j*phi))*g("Cdag", 0)*g("C", 0, "R")
              + complex(np.exp(-1j*phi))*g("Cdag", 0, "R")*g("C", 0))
            - mu*g("N", 0))
        ic.maxm, ic.maxiter, ic.vumps_nrestarts = maxm, 200, 2
        return ic
    return _cached(("band", version, mu, maxm, phi), make)


def kitaev(version, mu, maxm, phi=0.0):
    """t = Delta = 1: topological for |mu| < 2, a product state at mu=0.
    `phi` is the phase of the hopping, e^{i phi} c^dag_i c_{i+1}."""
    def make():
        ic = infinitechain.Infinite_Many_Body_Chain(
            [0], itensor_version=version)
        g = ic.get_operator
        c0, d0 = g("C", 0), g("Cdag", 0)
        c1, d1 = g("C", 0, "R"), g("Cdag", 0, "R")
        h = (-(complex(np.exp(1j*phi))*d0*c1 + complex(np.exp(-1j*phi))*d1*c0)
             + (c0*c1 + d1*d0))
        if mu != 0.0:
            h = h - mu*g("N", 0)
        ic.set_hamiltonian(h)
        ic.maxm, ic.maxiter = maxm, 500
        return ic
    return _cached(("kitaev", version, mu, maxm, phi), make)


def ssh_band(k):
    return abs(T1 + T2*np.exp(1j*k))


def bogoliubov(k, mu):
    """(E_k, <c_k c^dag_k>) of the Kitaev chain."""
    xi = -2.0*np.cos(k) - mu
    E = np.sqrt(xi**2 + 4.0*np.sin(k)**2)
    return E, 0.5*(1.0 + xi/E)


# ------------------------------------------------- the band at its momentum

@pytest.mark.parametrize("version", VERSIONS)
def test_ssh_levels_are_the_band_at_their_own_momentum(version):
    """An added electron and a hole, both at |t1 + t2 e^{ik}|, below the
    continuum of pairs at 2(t1 - t2). With one fermion per cell the ansatz
    without the string had this band shifted by pi."""
    ic = ssh(version)
    for k in (0.0, 0.5*np.pi, np.pi):
        e = np.real(ic.excitation_energies(k, n=2))
        assert e == pytest.approx([ssh_band(k)]*2, abs=1e-4), (k, e)


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("mu", [3.0, -3.0])
def test_filled_and_empty_band(version, mu):
    """A hole of a full band costs mu + 2 cos k and an electron of an empty
    one -mu - 2 cos k, each the only level of its chain."""
    ic = band(version, mu)
    for k in (0.0, np.pi/3, np.pi):
        e = np.real(ic.excitation_energies(k, n=1))
        assert e == pytest.approx([abs(mu) + np.sign(mu)*2.0*np.cos(k)],
                                  abs=1e-8), (mu, k, e)


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("mu", [3.0, -3.0])
def test_sign_of_the_momentum(version, mu):
    """With a hopping e^{i phi} the band is not even in k: an electron
    costs -mu - 2 cos(k + phi) and the hole of sum_n e^{ikn} c_n costs
    mu + 2 cos(k - phi)."""
    phi, k = 0.5, 1.0
    ic = band(version, mu, phi=phi)
    want = abs(mu) + np.sign(mu)*2.0*np.cos(k - np.sign(mu)*phi)
    op = "C" if mu > 0 else "Cdag"
    e, w = ic.spectral_weights(op, k, n=1)
    assert np.real(e) == pytest.approx([want], abs=1e-8)
    assert w[0] == pytest.approx(1.0, abs=1e-8)
    assert np.real(ic.excitation_energies(k, n=1)) == \
        pytest.approx([want], abs=1e-8)


@pytest.mark.parametrize("version", VERSIONS)
def test_bond_dimension_above_what_the_state_needs(version):
    """A full band is a product state. At maxm=3 two bond directions have
    no weight and arbitrary tensors, where no parity is defined: the hole
    must come out as at maxm=1."""
    ic = band(version, 3.0, maxm=3)
    for k in (0.0, np.pi/3, np.pi):
        e = float(np.real(ic.excitation_energies(k, n=1)[0]))
        assert e == pytest.approx(3.0 + 2.0*np.cos(k), abs=1e-6), (k, e)


def test_spare_direction_of_a_solve_that_did_not_converge(monkeypatch):
    """The same band from a start whose solve ends with a spare direction at
    1.3 times its gauge error. That direction is not resolved either: the
    hole came out at 4.928 and not at 5, and at 3.07 from another start."""
    make = np.random.default_rng
    base = make(1250)
    monkeypatch.setattr(np.random, "default_rng", lambda seed=None: make(
        base.integers(2**32) if seed is None else seed))
    key = ("band", "python", 3.0, 3, 0.0)
    _CHAINS.pop(key, None)
    ic = band("python", 3.0, maxm=3)
    _CHAINS.pop(key, None)
    e = float(np.real(ic.excitation_energies(0.0, n=1)[0]))
    assert e == pytest.approx(5.0, abs=1e-6)


# --------------------------------------------------------- the Kitaev chain

@pytest.mark.parametrize("version", VERSIONS)
def test_kitaev_product_state_has_the_wall_and_the_pair(version):
    """mu=0: the MPS is an ordered product state, one quasiparticle is a
    domain wall at 2 and the lowest state without a wall a pair at 4, both
    flat."""
    ic = kitaev(version, 0.0, 1)
    for k in (0.0, 1.0, np.pi):
        e = np.real(ic.excitation_energies(k, n=2))
        assert e == pytest.approx([2.0, 4.0], abs=1e-8), (k, e)
    assert ic.excitation_gap(ks=np.linspace(-np.pi, np.pi, 5)) == \
        pytest.approx(2.0, abs=1e-8)


@pytest.mark.parametrize("version", VERSIONS)
def test_kitaev_topological_band_is_the_quasiparticle(version):
    """mu=0.5: the lowest level at k is E_k, below the pairs at 3 and
    more, and the gap is 2 - mu."""
    mu = 0.5
    ic = kitaev(version, mu, 4)
    for k in (0.0, 1.0, np.pi):
        e = float(np.real(ic.excitation_energies(k, n=1)[0]))
        assert e == pytest.approx(bogoliubov(k, mu)[0], abs=2e-3), (k, e)
    gap = ic.excitation_gap(ks=np.linspace(-np.pi, np.pi, 9))
    assert gap == pytest.approx(2.0 - mu, abs=2e-3)


@pytest.mark.parametrize("version", VERSIONS)
def test_kitaev_trivial_phase(version):
    """mu=3: the state has a parity, odd per site. The gap is mu - 2 at
    k=pi, and the fermionic branch follows E_k up to 5 at k=0, above the
    pairs, with the coherence factors as weights."""
    mu = 3.0
    ic = kitaev(version, mu, 4)
    assert float(np.real(ic.excitation_energies(np.pi, n=1)[0])) == \
        pytest.approx(1.0, abs=2e-3)
    assert ic.excitation_gap(ks=np.linspace(-np.pi, np.pi, 9)) == \
        pytest.approx(1.0, abs=2e-3)
    for k in (0.0, 1.0):
        E, u2 = bogoliubov(k, mu)
        e, w, total = ic.spectral_weights("Cdag", k, n=1, return_total=True)
        assert float(np.real(e[0])) == pytest.approx(E, abs=2e-3), (k, e)
        assert total == pytest.approx(u2, abs=1e-3), (k, total)
        assert w[0] == pytest.approx(total, abs=1e-3), (k, w, total)
        # {c_k, c^dag_k} = 1
        _, _, hole = ic.spectral_weights("C", -k, n=1, return_total=True)
        assert total + hole == pytest.approx(1.0, abs=1e-6), (k, total, hole)


@pytest.mark.parametrize("version", VERSIONS)
def test_kitaev_chain_with_a_complex_hopping(version):
    """The phase of the hopping leaves the ground state and the weights as
    they are and tilts the band by 2 sin k sin phi, so k and -k differ in
    an entangled state."""
    mu, phi = 3.0, 0.5
    ic = kitaev(version, mu, 4, phi=phi)
    for k in (1.0, -1.0):
        xi = -2.0*np.cos(k)*np.cos(phi) - mu
        root = np.sqrt(xi**2 + 4.0*np.sin(k)**2)
        e, w, total = ic.spectral_weights("Cdag", k, n=1, return_total=True)
        assert float(np.real(e[0])) == pytest.approx(
            root + 2.0*np.sin(k)*np.sin(phi), abs=2e-3), (k, e)
        assert total == pytest.approx(0.5*(1.0 + xi/root), abs=1e-3)
        assert w[0] == pytest.approx(total, abs=1e-3), (k, w, total)


# ---------------------------------------------------------- spectral weights

@pytest.mark.parametrize("version", VERSIONS)
def test_ssh_spectral_weights_by_parity(version):
    """c^dag and c on one sublattice reach the level at the band energy
    with weight 1/2, all there is. The density reaches only states of the
    same parity, which start at the pair continuum."""
    ic = ssh(version)
    for k in (0.0, 1.0, np.pi):
        for op in ("Cdag", "C"):
            e, w, total = ic.spectral_weights(op, k, p=0, n=2,
                                              return_total=True)
            assert np.real(e) == pytest.approx([ssh_band(k)]*2, abs=1e-4)
            assert total == pytest.approx(0.5, abs=1e-4), (op, k, total)
            assert np.sum(w) == pytest.approx(total, abs=1e-4), (op, k, w)
        # the second site of the cell has the F of the first in its string
        _, w, total = ic.spectral_weights("Cdag", k, p=1, n=2,
                                          return_total=True)
        assert total == pytest.approx(0.5, abs=1e-4), (k, total)
        assert np.sum(w) == pytest.approx(total, abs=1e-4), (k, w)
        e, _ = ic.spectral_weights("N", k, p=0, n=1)
        assert float(np.real(e[0])) > 2.0*(T1 - T2) - 1e-3, (k, e)


@pytest.mark.parametrize("version", VERSIONS)
def test_filled_band_weights(version):
    """Every momentum of a full band is occupied: c has weight 1 on the
    hole, c^dag none, and the density has no excitation at all."""
    ic = band(version, 3.0)
    k = 0.7
    e, w, total = ic.spectral_weights("C", k, n=1, return_total=True)
    assert np.real(e) == pytest.approx([3.0 + 2.0*np.cos(k)], abs=1e-8)
    assert (w[0], total) == pytest.approx((1.0, 1.0), abs=1e-8)
    assert ic.spectral_weights("Cdag", k, n=1, return_total=True)[2] == \
        pytest.approx(0.0, abs=1e-10)
    assert len(ic.spectral_weights("N", k, n=1)[0]) == 0


# ------------------------------------- the fast action against the reference

def _random_x(env, seed=1):
    rng = np.random.default_rng(seed)
    shape = (env.D*(env.d_g - 1), env.D)
    return rng.normal(size=shape) + 1j*rng.normal(size=shape)


def _dimerized():
    def make():
        ic = infinitechain.Infinite_Spin_Chain(["1/2", "1/2"])
        h = 0
        for a, b in ((ic.SxC, ic.SxR), (ic.SyC, ic.SyR), (ic.SzC, ic.SzR)):
            h = h + a[0]*a[1] + 0.6*a[1]*b[0]
        ic.set_hamiltonian(h)
        ic.maxm, ic.etol, ic.vumps_nrestarts, ic.maxiter = 6, 1e-9, 1, 400
        return ic
    return _cached(("dimerized",), make)


def _spaces():
    """(name, tangent space): a spin chain, and the plain and the string
    space of the SSH chain (a state with a parity) and of the topological
    Kitaev chain (a state that breaks it)."""
    out = [("dimerized", _dimerized()._get_excitation_environment())]
    for name, ic in (("ssh", ssh("python")),
                     ("kitaev", kitaev("python", 0.5, 4))):
        env = ic._get_excitation_environment()
        assert env.odd is not None
        out += [(name + " plain", env), (name + " string", env.odd)]
    return out


def test_fast_action_is_the_reference_action():
    """H_eff(k) by site contractions equals the term-by-term reference
    with the channel environments, at a generic momentum and at the two
    where a resolvent is regularized."""
    for name, env in _spaces():
        X = _random_x(env)
        for k in (0.0, 0.7, np.pi):
            ref = ie._h_eff_action_reference(k, X, env)
            got = ie._h_eff_action(k, X, env)
            assert np.abs(got - ref).max() < 1e-9*np.abs(ref).max(), (name, k)


def test_effective_hamiltonian_is_hermitian_in_every_sector():
    """H_eff(k) is Hermitian in each space, and where the state has a
    parity it commutes with it: the two parities of a space do not mix."""
    for name, env in _spaces():
        k = 0.7
        full = np.array([
            ie._h_eff_action(k, x.reshape(-1, env.D), env).reshape(-1)
            for x in np.eye(env.D*env.D*(env.d_g - 1))]).T
        scale = np.abs(full).max()
        assert np.abs(full - full.conj().T).max() < 1e-7*scale, name
    env = ssh("python")._get_excitation_environment()
    assert env.gauge is not None and env.gauge.eta == -1.0
    for sec, other in ((env.even, env.odd), (env.odd, env.even)):
        # a vector of the other parity of the same space
        plain = env if sec is env.even else env.odd
        x = np.zeros(other.dim, dtype=complex)
        x[0] = 1.0
        wrong = sec.Uq @ _scatter(other, x) @ sec.Uw.conj().T
        leak = sec.pack(ie._h_eff_action(0.7, wrong, plain))
        assert np.abs(leak).max() < 1e-6, np.abs(leak).max()


def _scatter(sec, x):
    Xt = np.zeros(sec.mask.shape, dtype=complex)
    Xt[sec.mask] = x
    return Xt


def test_resolvent_filled_directly_solves_its_map():
    """The resolvent matrix written from the transfer tensor inverts
    I - e^{-ik} T (from the left) and I - e^{ik} T (from the right)."""
    env = _dimerized()._get_excitation_environment()
    k = 0.7
    solve_L, solve_R = ie._resolvents_for(env, k)
    src = _random_x(env, seed=2)[:env.D, :]
    phase = np.exp(1j*k)
    G = solve_L(src)
    back = G - idmrg._apply_transfer_from_left(env.E_RL, G)/phase
    assert np.abs(back - src).max() < 1e-10
    G = solve_R(src)
    back = G - idmrg._apply_transfer(env.E_LR, G)*phase
    assert np.abs(back - src).max() < 1e-10


# ------------------------------------------------- the window of kpm_finite

@pytest.mark.parametrize("version,n_window", [("python", 1), pytest.param(
    3, 2, marks=pytest.mark.skipif(not cppext.available(3),
                                    reason="the v3 extension is not compiled"))])
def test_kpm_finite_refuses_a_window_that_dmrg_cannot_solve(version, n_window):
    """mode.py sends such a window to ED, and the KPM of the window runs on
    the DMRG session."""
    ic = infinitechain.Infinite_Spin_Chain(["1/2"], itensor_version=version)
    ic.set_hamiltonian(ic.SxC[0]*ic.SxR[0] + ic.SyC[0]*ic.SyR[0]
                       + ic.SzC[0]*ic.SzR[0])
    with pytest.raises(ValueError):
        ic.kpm_finite("Sz", 0, "Sz", 0, n_window=n_window,
                      es=np.linspace(-1.0, 3.0, 20), delta=0.2)
