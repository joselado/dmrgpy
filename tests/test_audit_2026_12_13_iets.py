"""The IETS entry points of dmrgpy.atom (atomtk/iets.py), 2026-12-13 hunt,
lens iets.

1. get_spinflip and get_orbital_cotunneling shifted each operator by the
   vev of one ground state, while the exact Lehmann sum (mode="ED",
   submode="ED") starts from every state of the ground manifold below dex.
   On the d5 sextet the zero-energy line then kept |<S>_member|^2, and the
   spectrum was 3.9% of the peak off the exact connected T -> 0+ one, with
   a tail that depended on the member eigh returned. The shift is now the
   average over the same initial states, so the result is the connected
   correlator C(w) - |<A>|^2 delta(w) exactly.
2. The entry points defaulted to submode="ED", which the DMRG dispatcher
   refuses, and a grid with no positive energy gave an empty curve. Both
   now raise a ValueError naming the keyword.

Everything is ED on a five-orbital atom (4^5 = 1024 states).
"""
import warnings

import numpy as np
import pytest

from dmrgpy import atom

ORBS = ["dz2", "dxz", "dyz", "dx2y2", "dxy"]
TIJ = np.diag([0.3, 0.0, 0.0, 0.3, 0.3])
ES = np.linspace(0.0, 0.1, 101)
DELTA, DEX = 1e-3, 1e-3


def _d5(B):
    """High-spin d5 atom, a sixfold S=5/2 ground multiplet."""
    return atom.generate_atom(orbs=ORBS, tij=TIJ, Ne=5, soc=0.0, U=4.0,
                              J=0.5, B=B)


def _levels(fc):
    ed = fc.get_ED_obj()
    h = ed.get_hamiltonian()
    h = h.toarray() if hasattr(h, "toarray") else np.asarray(h)
    return np.linalg.eigh(h)


def _manifold_average(fc, A, dex=DEX):
    """<A> averaged with equal weight over the states below dex, from an
    independent dense diagonalization."""
    from dmrgpy.edtk.edchain import EDOperator
    ed = fc.get_ED_obj()
    e, v = _levels(fc)
    v = v[:, e - e[0] < dex]
    a = EDOperator(A, ed).SO
    a = a.toarray() if hasattr(a, "toarray") else np.asarray(a)
    return np.trace(np.conjugate(v.T) @ a @ v) / v.shape[1]


def _lorentzian(w):
    return (DELTA / np.pi) / (w**2 + DELTA**2)


def _connected(fc, A, B, c, es, dex=DEX):
    """C_AB(w) - c c^* delta_broadened(w), the exact connected density of
    the pair (A, B=A^dag) on the dex manifold."""
    x, y = fc.get_dynamical_correlator(name=(A, B), es=es, mode="ED",
                                       submode="ED", delta=DELTA, dex=dex)
    return x, np.asarray(y) - abs(c)**2 * _lorentzian(np.asarray(x))


@pytest.fixture(scope="module")
def atoms():
    return {"B=0": _d5([0., 0., 0.]), "Bz=1e-7": _d5([0., 0., 1e-7])}


@pytest.mark.parametrize("label", ["B=0", "Bz=1e-7"])
def test_spinflip_is_the_exact_connected_spectrum(atoms, label):
    fc = atoms[label]
    es = ES[ES > 0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        x, y = atom.get_spinflip(fc, es=ES, iorb=0, delta=DELTA, dex=DEX)
        yref = 0.
        for S in (fc.Sx[0], fc.Sy[0], fc.Sz[0]):
            c = _manifold_average(fc, S)
            # a full multiplet has Tr_M S_a = 0, so the reference is the
            # raw correlator, the one of the lead's measurement
            assert abs(c) < 1e-6
            xr, yr = _connected(fc, S, S, c, es)
            yref = yref + yr
        # the vev of one member is not zero, which is what made the bug;
        # at B=0 the member is the solver's choice, so read it at Bz only
        member = sum(abs(fc.vev(S, mode="ED"))**2
                     for S in (fc.Sx[0], fc.Sy[0], fc.Sz[0]))
    if label == "Bz=1e-7":
        assert member > 0.1
    y = np.real(np.asarray(y)[-len(es):])
    yref = np.real(yref)
    assert np.allclose(np.asarray(x)[-len(es):], xr)
    assert np.max(np.abs(y - yref)) < 1e-8 * np.max(np.abs(yref))


def test_spinflip_on_a_partial_manifold_subtracts_its_average():
    """A field splits the sextet and dex takes its two lowest members
    (M=-5/2 and -3/2), so the manifold average of S_z of orbital 0 is
    about -0.4 while the vev of the lowest member is about -0.5. The
    result must be the connected spectrum of that two-state manifold."""
    fc = _d5([0., 0., 1e-4])
    e, _ = _levels(fc)
    e = e - e[0]
    assert e[2] - e[1] > 1e-6 and e[1] > 1e-6  # the field splits the sextet
    assert e[6] > 10 * e[5]  # the next multiplet is far above
    dex = 0.5 * (e[1] + e[2])  # two states below dex
    es = ES[ES > 0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        x, y = atom.get_spinflip(fc, es=ES, iorb=0, delta=DELTA, dex=dex)
        yref = 0.
        cs = []
        for S in (fc.Sx[0], fc.Sy[0], fc.Sz[0]):
            c = _manifold_average(fc, S, dex=dex)
            cs.append(c)
            _, yr = _connected(fc, S, S, c, es, dex=dex)
            yref = yref + yr
        vz = fc.vev(fc.Sz[0], mode="ED")
    cz = cs[2]
    assert abs(cz) > 0.1
    assert abs(cz - vz) > 0.05  # the member vev is not the average
    y = np.real(np.asarray(y)[-len(es):])
    yref = np.real(yref)
    assert np.max(np.abs(y - yref)) < 1e-8 * np.max(np.abs(yref))


def test_spinflip_does_not_depend_on_the_member(atoms):
    """B=0 and Bz=1e-7 have the same dex manifold, so the same spectrum;
    with the vev of one member they differed by 1.6% of the peak."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        y0 = atom.get_spinflip(atoms["B=0"], es=ES, delta=DELTA, dex=DEX)[1]
        yz = atom.get_spinflip(atoms["Bz=1e-7"], es=ES, delta=DELTA,
                               dex=DEX)[1]
    assert np.max(np.abs(y0 - yz)) < 1e-6 * np.max(np.abs(yz))


def test_spinflip_at_small_T_equals_the_dex_manifold(atoms):
    """At T>0 the shift is the Boltzmann average of the finite-T Lehmann
    sum, so T -> 0+ gives the connected spectrum of the dex manifold."""
    fc = atoms["B=0"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        y_dex = atom.get_spinflip(fc, es=ES, delta=DELTA, dex=DEX)[1]
        y_T = atom.get_spinflip(fc, es=ES, delta=DELTA, T=1e-6)[1]
    assert np.max(np.abs(y_T - y_dex)) < 1e-8 * np.max(np.abs(y_dex))


def test_orbital_cotunneling_is_the_exact_connected_spectrum(atoms):
    fc = atoms["B=0"]
    es = ES[ES > 0]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        x, y = atom.get_orbital_cotunneling(fc, es=ES, iorb=0, delta=DELTA,
                                            dex=DEX)
        ypos = 0.
        for j in range(1, len(ORBS)):
            for Op1 in (fc.Cdagup[0], fc.Cdagdn[0]):
                for Op2 in (fc.Cup[j], fc.Cdn[j]):
                    A = Op1 * Op2
                    c = _manifold_average(fc, A)
                    _, yr = _connected(fc, A, A.get_dagger(), c, es)
                    ypos = ypos + yr
    y = np.real(np.asarray(y)[-len(es):])
    ypos = np.real(ypos)
    assert np.max(np.abs(ypos)) > 0.
    assert np.max(np.abs(y - ypos)) < 1e-8 * np.max(np.abs(ypos)) + 1e-12


def _small_python_chain():
    from dmrgpy import fermionchain
    fc = fermionchain.Spinful_Fermionic_Chain(2)
    h = 0
    for i in range(2):
        h = h + fc.Cdagup[i] * fc.Cup[1 - i] + fc.Cdagdn[i] * fc.Cdn[1 - i]
        h = h + 2.0 * fc.Nup[i] * fc.Ndn[i]
    fc.set_hamiltonian(h)
    fc.setup_python()
    return fc


@pytest.mark.parametrize("entry", [atom.get_spinflip,
                                   atom.get_orbital_cotunneling])
def test_dmrg_without_submode_raises_naming_it(entry):
    fc = _small_python_chain()
    with pytest.raises(ValueError, match="submode"):
        entry(fc, es=np.linspace(0.1, 1.0, 5), mode="DMRG")


@pytest.mark.parametrize("entry", [atom.get_spinflip,
                                   atom.get_orbital_cotunneling])
def test_a_grid_with_no_positive_energy_raises(atoms, entry):
    with pytest.raises(ValueError, match="es"):
        entry(atoms["B=0"])
