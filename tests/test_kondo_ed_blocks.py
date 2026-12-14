"""The ED Kondo spectrum on a Hamiltonian that splits into blocks (Sz, Nf,
a parity): the block diagonalization and the sums restricted to the levels
the spin operators connect give the dense route to roundoff, at T=0 and
T>0, also where a level is degenerate across two blocks."""
import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain
from dmrgpy.edtk import eigenblocks
from dmrgpy.kondospectrumtk.edkondo import KondoSpectrum

# off every transition energy of the models below, so that no bias sits on
# a T=0 step, where levels equal to roundoff can flip Theta0
EV = np.linspace(-2.5, 2.5, 23) + 1.234567e-3
KW = dict(site=0, Jrho_s=-0.1, U=0.3, kB=1., omega0=4., Gamma0=1e-2)


def heisenberg(n, b):
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
    for i in range(n): h = h + b*sc.Sz[i]
    sc.set_hamiltonian(h)
    return sc


def dm_chain():
    """A Dzyaloshinskii-Moriya term along z in a field along z: H is complex
    and still conserves Sz_tot"""
    sc = heisenberg(5, 0.13)
    h = sc.hamiltonian
    for i in range(4):
        h = h + 0.3*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
    sc.set_hamiltonian(h)
    return sc


def anisotropic_impurity():
    """S=1 with E(Sx^2-Sy^2) and D Sz^2, coupled to two spins 1/2: E moves
    Sz_tot by 2, so only its parity is conserved, two blocks"""
    sc = spinchain.Spin_Chain(["S=1", "S=1/2", "S=1/2"])
    h = (0.4*(sc.Sx[0]*sc.Sx[0] - sc.Sy[0]*sc.Sy[0]) - 1.0*sc.Sz[0]*sc.Sz[0]
         + 0.1*sc.Sz[0])
    for i in range(2):
        h = h + 0.7*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1])
    sc.set_hamiltonian(h)
    return sc


def single_spin_one():
    """S=1 with D Sz^2 and a field: three blocks of one state each, and the
    ground state |0> is not connected to itself (<0|S|0> = 0)"""
    sc = spinchain.Spin_Chain(["S=1"])
    sc.set_hamiltonian(1.0*sc.Sz[0]*sc.Sz[0] + 0.2*sc.Sz[0])
    return sc


def hubbard(b):
    """A Hubbard trimer with no sector set: H conserves Nf and Sz"""
    fc = fermionchain.Spinful_Fermionic_Chain(3)
    h = 0
    for i in range(2):
        h = h - (fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagdn[i]*fc.Cdn[i+1])
    h = h + h.get_dagger()
    for i in range(3):
        h = h + 4.*(fc.Nup[i]-0.5)*(fc.Ndn[i]-0.5) + b*fc.Sz[i]
    fc.set_hamiltonian(h)
    return fc


def _both_routes(chain, T, monkeypatch):
    """dI/dV at order 3, U included, on the dense route and on the block
    route"""
    out = []
    for blocks in (False, True):
        monkeypatch.setattr(eigenblocks, "use_blocks", blocks)
        chain.has_ED_obj = False # a new ED object, diagonalized again
        ks = KondoSpectrum(chain, 0, T, kB=1.)
        assert (ks.level_block is not None) == blocks
        out.append(chain.get_kondo_spectrum(EV, T=T, **KW)[1])
    return out


@pytest.mark.parametrize("T", [0., 0.7])
@pytest.mark.parametrize("model", [
    pytest.param(lambda: heisenberg(6, 0.13), id="heisenberg-field"),
    pytest.param(lambda: heisenberg(5, 0.), id="heisenberg-B0"),
    pytest.param(dm_chain, id="DM-complex"),
    pytest.param(anisotropic_impurity, id="S1-E-parity"),
    pytest.param(single_spin_one, id="S1-D"),
    pytest.param(lambda: hubbard(0.), id="hubbard-B0"),
    pytest.param(lambda: hubbard(0.2), id="hubbard-field"),
])
def test_block_route_gives_the_dense_route(model, T, monkeypatch):
    dense, block = _both_routes(model(), T, monkeypatch)
    assert np.max(np.abs(block - dense)) < 1e-10*np.max(np.abs(dense))


@pytest.mark.parametrize("T", [0., 0.7])
def test_sums_do_not_see_the_basis_inside_a_level(T, monkeypatch):
    """The odd chain at B=0 holds levels shared by two Sz blocks, where the
    block route returns pure block states. Turning every such pair by 45
    degrees is still an eigenbasis, and the three sums are traces over each
    level, so they do not move."""
    from dmrgpy.kondospectrumtk import conductance as cd
    monkeypatch.setattr(eigenblocks, "use_blocks", True)
    sc = heisenberg(5, 0.)
    ks = KondoSpectrum(sc, 0, T, kB=1.)
    terms = lambda k: (cd.second_order_dIdV(k, EV, U=0.3),
                       cd.third_order_kondo_dIdV(k, EV, -0.1, omega0=4., Gamma0=1e-2),
                       cd.third_order_potential_dIdV(k, EV, -0.1, 0.3, omega0=4.,
                                                     Gamma0=1e-2))
    ref = terms(ks)
    W = np.ptp(ks.e)
    pairs = [(a, a + 1) for a in range(ks.dim - 1)
             if ks.e[a + 1] - ks.e[a] < 1e-12*W
             and ks.level_block[a] != ks.level_block[a + 1]]
    assert pairs
    v = ks.vs
    for a, b in pairs:
        va, vb = v[:, a].copy(), v[:, b].copy()
        v[:, a], v[:, b] = (va + vb)/np.sqrt(2.), (va - vb)/np.sqrt(2.)
    ks.Sx, ks.Sy, ks.Sz = (ks._eigenbasis_spin_operator(x) for x in ("Sx", "Sy", "Sz"))
    for a, b in zip(terms(ks), ref):
        assert np.max(np.abs(a - b)) < 1e-10*np.max(np.abs(b))



def test_leading_log_on_blocks_gives_the_dense_flow(monkeypatch):
    """The leading-log flow is not a sum over levels, so at B=0, where the
    block eigenvectors are pure Sz states and the dense ones mix them, the
    two agree to the rtol of the flow (3.3e-11 of the peak measured)"""
    from dmrgpy.kondospectrumtk import leadinglog
    out = []
    for use in (True, False):
        monkeypatch.setattr(eigenblocks, "use_blocks", use)
        ks = KondoSpectrum(heisenberg(5, 0.), 0, 0.)
        assert (ks.level_block is not None) == use
        out.append(leadinglog.leading_log_dIdV(ks, EV[::3], -0.05, U=0.2,
                                               omega0=4., Gamma0=1e-2))
    assert np.max(np.abs(out[0]-out[1])) < 1e-9*np.max(np.abs(out[1]))


def test_substrate_rates_between_levels_do_not_see_the_basis(monkeypatch):
    """The relaxation rates summed over the states of each pair of levels
    are the same whether eigh mixes Sz inside a level (dense) or not
    (blocks): 5 spins at B=0, every level degenerate across blocks"""
    from dmrgpy.ysrtk import bcsperturbative as bp
    out = []
    for use in (True, False):
        monkeypatch.setattr(eigenblocks, "use_blocks", use)
        ks = KondoSpectrum(heisenberg(5, 0.), 0, 0.3, kB=1.)
        R = bp.substrate_relaxation_rates(ks, 0.1)
        lab = np.cumsum(np.r_[0, np.diff(ks.e) > 1e-8]) # level of each state
        P = np.zeros((lab[-1]+1, len(lab))); P[lab, np.arange(len(lab))] = 1.
        out.append(P @ R @ P.T)
    assert np.max(np.abs(out[0]-out[1])) < 1e-12*np.max(np.abs(out[1]))
