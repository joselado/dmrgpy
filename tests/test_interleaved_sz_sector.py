"""Sectors of Sz, alone or with Nf, on chains whose spinful orbitals are
pairs of spinless modes: Spinful_Fermionic_Chain (up on mode 2i, down on
2i+1) and Mixed_Spin_Fermion_Chain. Sz is in units of 1/2.

The reference is ED restricted to the sector, and the chain with native
four-state sites at a larger size. The targets have Sz != 0, where a sector
that fixed only Nf would give another number."""
import numpy as np
import pytest

from dmrgpy import fermionchain, mixedchain

BACKENDS = ("python", 3)
Interleaved = fermionchain.Spinful_Fermionic_Chain
Native = fermionchain.Spinful_Fermionic_Chain_Native


def _chain(cls, n, v, exchange=False, maxm=60):
    """Hubbard chain in a field that changes along the chain, with a complex
    second hopping and an exchange term on request."""
    fc = cls(n, itensor_version=v)
    fc.maxm, fc.nsweeps = maxm, 12
    h = 0
    for i in range(n - 1):
        h = h - fc.Cdagup[i]*fc.Cup[i+1] - fc.Cdagdn[i]*fc.Cdn[i+1]
    if exchange:
        for i in range(n - 2):
            h = h - (0.4 + 0.2j)*(fc.Cdagup[i]*fc.Cup[i+2]
                                  + fc.Cdagdn[i]*fc.Cdn[i+2])
    h = h + h.get_dagger()
    for i in range(n - 1 if exchange else 0):
        h = h + 0.8*(fc.Sx[i]*fc.Sx[i+1] + fc.Sy[i]*fc.Sy[i+1]
                     + fc.Sz[i]*fc.Sz[i+1])
    for i in range(n):
        h = h + 4.*fc.Nup[i]*fc.Ndn[i] - 0.9*fc.Ntot[i]
        h = h + 0.3*(1 + 0.1*i)*fc.Sz[i]
    fc.set_hamiltonian(h)
    return fc


@pytest.mark.parametrize("v", BACKENDS)
@pytest.mark.parametrize("exchange,sector", [
    (False, dict(Nf=3, Sz=-1)), (False, dict(Nf=4, Sz=4)),
    (True, dict(Nf=4, Sz=2)), (True, dict(Sz=1))])
def test_sector_energy_is_the_ed_one(v, exchange, sector):
    """Several random starts end at the ED energy of the sector."""
    ed = _chain(Interleaved, 4, v, exchange)
    ed.mode = "ED"
    ed.set_conserved_sector(**sector)
    e0 = ed.gs_energy()
    for seed in range(2):
        np.random.seed(seed)
        fc = _chain(Interleaved, 4, v, exchange)
        fc.set_conserved_sector(**sector)
        assert fc.gs_energy() == pytest.approx(e0, abs=1e-8)
        sz = fc.vev(sum(fc.Nup) - sum(fc.Ndn)).real
        assert sz == pytest.approx(sector["Sz"], abs=1e-8)


@pytest.mark.parametrize("v", BACKENDS)
def test_twelve_orbitals_agree_with_the_native_chain(v):
    """At a size out of reach of ED, in a polarized sector. Every hopping
    skips a site here, and block-sparse sweeps that do not open the charges
    of such a term end about 1 above. maxm=40 sets the tolerance."""
    es = []
    for cls in (Interleaved, Native):
        fc = _chain(cls, 12, v, maxm=40)
        fc.set_conserved_sector(Nf=10, Sz=-6)
        es.append(fc.gs_energy())
    assert es[0] == pytest.approx(es[1], abs=1e-4)


@pytest.mark.parametrize("v", BACKENDS)
def test_excited_states_and_charge_gap(v):
    fc, ed = [_chain(Interleaved, 3, v, True) for _ in range(2)]
    ed.mode = "ED"
    for c in (fc, ed):
        c.set_conserved_sector(Nf=3, Sz=-1)
    assert np.allclose(fc.get_excited(n=3), ed.get_excited(n=3), atol=1e-6)
    assert fc.get_charge_gap() == pytest.approx(ed.get_charge_gap(), abs=1e-6)


@pytest.mark.parametrize("v,cls", [("python", Interleaved), (3, Interleaved),
                                   ("python", Native), ("ED", Interleaved)])
def test_correlation_matrix_in_the_sector(v, cls):
    """<Cdag_i C_j> and the four-point tensor. The entries that change the
    spin are zero in a state of definite Sz, so both equal those of the same
    state on dense sites, where every entry is computed."""
    fc = _chain(cls, 3, "python" if v == "ED" else v, True)
    if v == "ED":
        fc.mode = "ED"
    fc.set_conserved_sector(Nf=3, Sz=-1)
    cm = fc.get_correlation_matrix()
    four = fc.get_gs().get_four_correlation_tensor(ctmode="explicit")
    ref = _chain(Interleaved, 3, "python", True)
    ref.set_conserved_sector(Nf=3, Sz=-1)
    ref.gs_energy()
    ref.promote_to_dense()
    assert np.allclose(cm, ref.get_correlation_matrix(), atol=1e-6)
    assert np.allclose(four, ref.get_gs().get_four_correlation_tensor(
        ctmode="explicit"), atol=1e-6)


def test_correlation_matrix_of_an_ed_state_outside_the_sector():
    """A state with no definite Sz keeps its entries that change the spin,
    also when the chain that reads it is in a sector."""
    fc, sc = [_chain(Interleaved, 3, "python") for _ in range(2)]
    fc.mode = sc.mode = "ED"
    fc.set_hamiltonian(fc.hamiltonian + 0.7*fc.Sx[0])
    cm = fc.get_correlation_matrix()
    assert abs(cm[0, 1]) > 0.1
    sc.set_conserved_sector(Nf=3, Sz=-1)
    assert np.allclose(sc.get_correlation_matrix(wf=fc.get_gs()), cm,
                       atol=1e-8)


def _lehmann(sector, pair, es, delta):
    """Sum over all states of the 3-orbital chain, from dense matrices."""
    fc = _chain(Interleaved, 3, "python", True)
    fc.mode = "ED"
    ed = fc.get_ED_obj()
    mat = lambda o: np.asarray(ed.get_operator(o).todense())
    h, A, B = mat(fc.hamiltonian), *[mat(o) for o in pair(fc)]
    nf = np.diag(mat(sum(fc.Ntot))).real
    sz = np.diag(mat(sum(fc.Nup) - sum(fc.Ndn))).real
    sel = np.where((abs(nf - sector["Nf"]) < 1e-9)
                   & (abs(sz - sector["Sz"]) < 1e-9))[0]
    e0, u0 = np.linalg.eigh(h[np.ix_(sel, sel)])
    gs = np.zeros(len(h), dtype=complex)
    gs[sel] = u0[:, 0]
    e, u = np.linalg.eigh(h)
    m = (gs.conj()@A@u)*(u.conj().T@(B@gs))
    return np.array([np.sum(m*delta/np.pi/((w - e + e0[0])**2 + delta**2))
                     for w in es])


@pytest.mark.parametrize("v", BACKENDS)
@pytest.mark.parametrize("pair", [
    lambda c: (c.Cup[1], c.Cdagup[1]),
    lambda c: (c.Sx[0] - 1j*c.Sy[0], c.Sx[0] + 1j*c.Sy[0])],
    ids=["electron", "spin flip"])
def test_correlator_between_sectors(v, pair):
    """The electron and the spin-flip spectrum of the sector's ground state,
    each through the sector of (Nf, Sz) that the operator reaches."""
    sector, es = dict(Nf=3, Sz=-1), np.linspace(-3., 9., 60)
    fc = _chain(Interleaved, 3, v, True)
    fc.set_conserved_sector(**sector)
    y = fc.get_dynamical_correlator(name=pair(fc), es=es, delta=0.3,
                                    submode="SECTOR", nex=9)[1]
    y0 = _lehmann(sector, pair, es, 0.3)
    assert np.max(np.abs(y0)) > 0.1
    assert np.allclose(y, y0, atol=1e-5)


@pytest.mark.parametrize("v", BACKENDS)
@pytest.mark.parametrize("sector", [dict(Sz=1), dict(Nf=3, Sz=2)])
def test_mixed_chain_sector(v, sector):
    """Two orbitals and a spin 1/2 between them, coupled by exchange."""
    es = []
    for mode in ("DMRG", "ED"):
        mc = mixedchain.Mixed_Spin_Fermion_Chain(["F", "1/2", "F"],
                                                 itensor_version=v)
        mc.maxm, mc.nsweeps = 60, 12
        h = -mc.Cdagup[0]*mc.Cup[2] - mc.Cdagdn[0]*mc.Cdn[2]
        h = h + h.get_dagger()
        for i in (0, 2):
            h = h + 0.7*(mc.Sx[i]*mc.Sx[1] + mc.Sy[i]*mc.Sy[1]
                         + mc.Sz[i]*mc.Sz[1])
            h = h + 2.*mc.Nup[i]*mc.Ndn[i] - (0.6 + 0.1*i)*mc.Ntot[i]
        h = h + 0.2*mc.Sz[1]
        mc.set_hamiltonian(h)
        if mode == "ED":
            mc.mode = "ED"
        mc.set_conserved_sector(**sector)
        es.append(mc.gs_energy())
    assert es[0] == pytest.approx(es[1], abs=1e-8)


@pytest.mark.parametrize("v", BACKENDS)
@pytest.mark.parametrize("sector", [dict(Nf=3, Sz=0), dict(Nf=2, Sz=4)])
def test_a_sector_without_states_is_refused(v, sector):
    """Sz has the parity of Nf, and |Sz| is at most Nf."""
    for cls in (Interleaved, Native):
        with pytest.raises(ValueError):
            _chain(cls, 3, v).set_conserved_sector(**sector)
