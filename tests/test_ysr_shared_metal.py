"""Two spins on one metal (ysr.spin_chain_on_metal with shared=): the
metal splits into an even and an odd channel, and the orbital under each
spin is a fixed combination of the first sites of both chains. The
references are the same model written on the lattice itself, the limit
F = 0 of two independent metals, the limit F = 1 of one point, and a
second backend."""
import numpy as np
import pytest

from dmrgpy import fermionchain, ysr

_ES, _DELTA = np.linspace(-1.2, 1.2, 13), 0.06
_ED = dict(mode="ED", submode="CVM", delta=_DELTA)
_SECTORS = [(6, 0), (6, 2), (5, 1), (7, 1)] # (Nf, 2Sz), two spins + 4 sites


def _dot(fc, a, b):
    return fc.Sx[a]*fc.Sx[b] + fc.Sy[a]*fc.Sy[b] + fc.Sz[a]*fc.Sz[b]


def _hop(fc, a, b):
    return (fc.Cdagup[a]*fc.Cup[b] + fc.Cdagdn[a]*fc.Cdn[b]
            + fc.Cdagup[b]*fc.Cup[a] + fc.Cdagdn[b]*fc.Cdn[a])


def _sector_energies(fc):
    out = []
    for nf, sz in _SECTORS:
        fc.set_conserved_sector(Nf=nf, Sz=sz)
        out.append(fc.gs_energy(mode="ED"))
    fc.set_conserved_sector()
    return np.array(out)


def _channel_chains(hmat, r1, r2):
    """The even and odd chains of the orbitals at r1 and r2 of a lattice
    with a mirror that swaps them: an exact Lanczos of each combination
    until its Krylov space closes."""
    out = []
    for sign in (1.0, -1.0):
        v = np.zeros(len(hmat))
        v[r1], v[r2] = 1.0, sign
        out.append(_channel_chains_of(hmat, v))
    return out


def test_the_channels_are_the_lattice():
    """Two spins on the sites 1 and 2 of an open lattice of 4 sites, with
    a mirror that swaps them, written on the lattice by hand and through
    the even and odd channels of the builder (their chains are the exact
    Lanczos chains of the lattice; two lattice orbitals do not overlap,
    so the band average of F is 0 and N_pm = 1, while F(w) itself is
    not 0). Unequal couplings, a Heisenberg bond and a field: the lowest
    energy of every sector agrees to rounding. The orbital at r1 holds
    both channels, so a missing cross term, a wrong sign of s^y or a
    wrong normalization moves these energies."""
    eps, t, r1, r2 = np.array([0.1, -0.2, -0.2, 0.1]), -1.0, 1, 2
    J, Js, B, Upen = [0.7, 0.4], 0.3, 0.05, 10.0
    hmat = np.diag(eps) + t*(np.eye(4, k=1) + np.eye(4, k=-1))
    lat = fermionchain.Spinful_Fermionic_Chain_Native(6)
    h = Js*_dot(lat, 0, 1) + J[0]*_dot(lat, 0, 2 + r1) + \
        J[1]*_dot(lat, 1, 2 + r2)
    for j in range(4):
        h = h + eps[j]*(lat.Nup[2 + j] + lat.Ndn[2 + j])
        if j < 3:
            h = h + t*_hop(lat, 2 + j, 3 + j)
    for p in (0, 1):
        q = lat.Nup[p] + lat.Ndn[p] - 1
        h = h + B*lat.Sz[p] + Upen*q*q
    lat.set_hamiltonian(h)
    chains = _channel_chains(hmat, r1, r2)
    assert [len(e) for e, x in chains] == [2, 2]
    fc = ysr.spin_chain_on_metal(2, 2, site=[0, 1], Js=Js, JK=J, B=B,
                                 Upen=Upen, shared=0.0, wilson=chains)
    assert np.max(np.abs(_sector_energies(fc) - _sector_energies(lat))) < 1e-10


def test_two_independent_metals_at_zero_ratio():
    """F = 0: the even and odd channels are two copies of one chain, a
    rotation of two independent metals, so the energy and the dI/dV under
    each spin are those of site=[0, 1] with a Wilson chain each."""
    kw = dict(site=[0, 1], Js=0.4, JK=[0.8, 0.5])
    one = ysr.spin_chain_on_metal(2, 2, shared=0.0, **kw)
    two = ysr.spin_chain_on_metal(2, 2, **kw)
    assert one.gs_energy(mode="ED") == pytest.approx(two.gs_energy(mode="ED"),
                                                     abs=1e-10)
    for p, q in zip(one.impurities, two.impurities):
        a = ysr.get_stm_spectrum(one, _ES, imp=p, **_ED)[1]
        b = ysr.get_stm_spectrum(two, _ES, imp=q, **_ED)[1]
        assert np.max(np.abs(a - b)) < 1e-9*np.max(b)


def test_one_point_couples_both_spins_to_one_orbital():
    """F = 1: the two spins sit at one point, the odd channel has no
    weight and is left out, and both spins couple to the first site of
    one chain, as written by hand."""
    n, J, Js = 3, [0.6, 0.9], 0.2
    fc = ysr.spin_chain_on_metal(2, n, site=[0, 1], Js=Js, JK=J,
                                 shared=1.0)
    assert fc.shared_metal["channels"] == ("even",)
    eps, t = fc.wilson_chain
    ref = fermionchain.Spinful_Fermionic_Chain_Native(2 + n)
    h = Js*_dot(ref, 0, 1) + J[0]*_dot(ref, 0, 2) + J[1]*_dot(ref, 1, 2)
    for m in range(n):
        h = h + eps[m]*(ref.Nup[2 + m] + ref.Ndn[2 + m])
        if m < n - 1:
            h = h + t[m]*_hop(ref, 2 + m, 3 + m)
    for p in (0, 1):
        q = ref.Nup[p] + ref.Ndn[p] - 1
        h = h + fc.Upen*q*q
    ref.set_hamiltonian(h)
    assert fc.gs_energy(mode="ED") == pytest.approx(ref.gs_energy(mode="ED"),
                                                    abs=1e-10)


def _star_metal():
    """A metal of two energies e_j, each with a pair of standing waves
    (a_j, b_j): psi(r1) = sum_j a_j/sqrt2, psi(r2) = sum_j (cos th_j a_j
    + sin th_j b_j)/sqrt2. Both points have the same density of states
    and real cross terms, so the even and odd channels split exactly,
    and the overlap of the two orbitals is Fbar = mean(cos th_j) = 0.16,
    so N_pm = 1.16 and 0.84."""
    e, th = np.array([-0.5, 0.7]), np.array([0.6, 2.1])
    hmat = np.diag([e[0], e[0], e[1], e[1]])
    u = [np.array([1.0, 0.0, 1.0, 0.0])/np.sqrt(2.0),
         np.array([np.cos(th[0]), np.sin(th[0]), np.cos(th[1]),
                   np.sin(th[1])])/np.sqrt(2.0)]
    return hmat, u


def _orbital(ops, x):
    return sum(x[i]*ops[2 + i] for i in range(4) if x[i] != 0.0)


def test_unequal_channel_weights_on_a_star_metal():
    """The builder with shared = Fbar and the exact Lanczos chains of
    psi(r1) +- psi(r2) against the same model written with the two
    orbitals by hand (the spin density from the Pauli matrices): the
    lowest energy of four sectors and the dI/dV under each spin, with a
    potential term U in the vertex, agree to rounding. With the weights
    swapped the energies move by 2.5e-2, so the check sees N_pm, which
    the lattice above (N_pm = 1) cannot."""
    hmat, u = _star_metal()
    Fbar = float(u[0] @ u[1])
    chains = [_channel_chains_of(hmat, u[0] + u[1]),
              _channel_chains_of(hmat, u[0] - u[1])]
    J, Js, B, Upen, U = [0.7, 0.4], 0.3, 0.05, 10.0, 0.3
    pauli = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]),
             np.array([[1, 0], [0, -1]])]
    ref = fermionchain.Spinful_Fermionic_Chain_Native(6)
    cd, cc = [ref.Cdagup, ref.Cdagdn], [ref.Cup, ref.Cdn]
    h = Js*_dot(ref, 0, 1)
    for k in (0, 1):
        pd = [_orbital(cd[g], u[k]) for g in (0, 1)]
        pa = [_orbital(cc[g], u[k]) for g in (0, 1)]
        s = [sum(0.5*pauli[a][g, m]*pd[g]*pa[m] for g in (0, 1)
                 for m in (0, 1) if pauli[a][g, m] != 0) for a in range(3)]
        h = h + J[k]*(ref.Sx[k]*s[0] + ref.Sy[k]*s[1] + ref.Sz[k]*s[2])
    for j in range(4):
        h = h + hmat[j, j]*(ref.Nup[2 + j] + ref.Ndn[2 + j])
    for p in (0, 1):
        q = ref.Nup[p] + ref.Ndn[p] - 1
        h = h + B*ref.Sz[p] + Upen*q*q
    ref.set_hamiltonian(h)
    fc = ysr.spin_chain_on_metal(2, 2, site=[0, 1], Js=Js, JK=J, B=B,
                                 Upen=Upen, shared=Fbar, wilson=chains)
    assert np.max(np.abs(_sector_energies(fc) - _sector_energies(ref))) < 1e-10
    for k in (0, 1):
        S = (ref.Sx[k], ref.Sy[k], ref.Sz[k])
        Sp, Sm = S[0] + 1j*S[1], S[0] - 1j*S[1]
        cu, cdn = _orbital(cd[0], u[k]), _orbital(cd[1], u[k])
        Xref = [0.5*(cu*(U + S[2]) + cdn*Sp), 0.5*(cu*Sm + cdn*(U - S[2]))]
        Xfc = ysr.tunneling_operators(fc, imp=fc.impurities[k], U=U)
        a, b = (_vertex_spectrum(c, X) for c, X in ((ref, Xref), (fc, Xfc)))
        assert np.max(np.abs(a - b)) < 1e-7*np.max(np.abs(a))


def _channel_chains_of(hmat, v):
    """The Lanczos chain of hmat from v, until its Krylov space closes."""
    V, a, b = [v/np.linalg.norm(v)], [], []
    while True:
        w = hmat @ V[-1]
        a.append(V[-1] @ w)
        for _ in range(2):
            w = w - sum((x @ w)*x for x in V)
        if np.linalg.norm(w) < 1e-10:
            break
        b.append(np.linalg.norm(w))
        V.append(w/b[-1])
    return np.array(a), np.array(b)


def _vertex_spectrum(fc, Xs):
    """The ED spectrum of the vertices Xs, electron and hole parts."""
    out = np.zeros(len(_ES))
    for X in Xs:
        Xd = X.get_dagger()
        for name, x in (((Xd, X), _ES), ((X, Xd), -_ES[::-1])):
            r = np.real(fc.get_dynamical_correlator(name=name, es=x, **_ED)[1])
            out = out + (r if x is _ES else r[::-1])
    return out


def test_a_constant_function_is_the_constant_ratio():
    """shared=lambda w: 0.3 takes the chains of the densities 1 +- F and
    the weights by quadrature; for a constant it is shared=0.3, the flat
    chain and N_pm = 1.3, 0.7."""
    kw = dict(site=[0, 1], Js=0.3, JK=[0.8, 0.5], mesh="zp", Lambda=3.0)
    a = ysr.spin_chain_on_metal(2, 2, shared=0.3, **kw)
    b = ysr.spin_chain_on_metal(2, 2, shared=lambda w: 0.3 + 0.0*np.asarray(w),
                                **kw)
    assert np.allclose(a.shared_metal["weights"], b.shared_metal["weights"],
                       rtol=1e-12, atol=0.0)
    assert np.max(np.abs(_sector_energies(a) - _sector_energies(b))) < 1e-10


@pytest.mark.parametrize("version", [3, "python"])
def test_dmrg_and_task_against_ed(version):
    """Two spins on one metal with N_pm = 1.3, 0.7 (F = 0.3), 2 Wilson
    sites per channel, which maxm 64 saturates: the ground energy of three
    random starts equals ED (5e-15 measured on both backends), and TASK
    with expand_bonds, the route of the guide, gives the dI/dV of ED under
    both tips (1.4e-13 of the peak measured on "python")."""
    kw = dict(site=[0, 1], Js=0.3, JK=[0.8, 0.5], shared=0.3)
    ref = ysr.spin_chain_on_metal(2, 2, **kw)
    e_ed = ref.gs_energy(mode="ED")
    for seed in range(3):
        np.random.seed(seed)
        fc = ysr.spin_chain_on_metal(2, 2, itensor_version=version, **kw)
        fc.maxm, fc.nsweeps = 64, 20
        assert fc.gs_energy() == pytest.approx(e_ed, abs=1e-9)
    for p in fc.impurities:
        a = ysr.get_stm_spectrum(ref, _ES, imp=p, **_ED)[1]
        b = ysr.get_stm_spectrum(fc, _ES, imp=p, delta=_DELTA,
                                 expand_bonds=8, expand_rounds=3)[1]
        assert np.max(np.abs(a - b)) < 1e-8*np.max(np.abs(a))


def test_v3_and_python_agree_on_a_longer_metal():
    """Two spins on one metal with a ratio that depends on w (a 1D metal,
    kF R = 2), on the zp mesh, 8 Wilson sites per channel, 18 sites in
    all: two random starts on each backend at maxm 64 give one ground
    energy."""
    from dmrgpy import sharedbath
    F = sharedbath.nonlocal_ratio(2.0, 1, "linear", 1.0)
    out = []
    for version in (3, "python"):
        for seed in range(2):
            np.random.seed(seed)
            fc = ysr.spin_chain_on_metal(2, 8, site=[0, 1], Js=0.3, JK=0.8,
                                         Lambda=3.0, mesh="zp", shared=F,
                                         itensor_version=version)
            fc.maxm, fc.nsweeps = 64, 16
            out.append(fc.gs_energy())
    assert np.max(out) - np.min(out) < 1e-5


def test_routes_that_cannot_take_one_metal_refuse():
    """Plain TASK (not measured here), the DMRG head of the NRG route (one
    Wilson chain) and the surrogate route (bath i under spin i, which would put
    the tip electron on one channel head) refuse two spins on one metal
    before any solve."""
    from dmrgpy.ysrtk import surrogate
    fc = ysr.spin_chain_on_metal(2, 3, site=[0, 1], JK=0.8, shared=0.3,
                                 itensor_version="python")
    with pytest.raises(ValueError):
        ysr.get_stm_spectrum(fc, _ES, delta=_DELTA)
    with pytest.raises(ValueError):
        ysr.get_stm_spectrum(fc, _ES, submode="NRG", head="dmrg")
    with pytest.raises(ValueError):
        surrogate.get_stm_spectrum(fc, _ES, spin=0, mode="ED",
                                   submode="CVM", delta=_DELTA)
