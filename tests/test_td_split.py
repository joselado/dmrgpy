"""The split real-time evolution of submode="TD", split=True
(timedependent.split_series).

C(t) = <GS|A e^{-i(H-E0)t} B|GS> is the overlap of two states evolved to
half of t each, e^{+i(H-E0)t/2} A^dagger|GS> and e^{-i(H-E0)t/2} B|GS>
(Kennes and Karrasch, arXiv:1404.3704). For a real H and starts real up to
a phase the backward states are the conjugates of the forward ones, so a
non-adjoint pair takes two states and an adjoint pair one. Every check is
against mode="ED" of the same call, or between two routes of the split.
"""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain, timedependent


def _backend(version):
    marks = ()
    if version == 3:
        marks = pytest.mark.skipif(not cppext.available(3),
            reason="needs the compiled itensor_version=3 extension")
    return pytest.param(version, id="v3" if version == 3 else str(version),
                        marks=marks)


BACKENDS = [_backend("python"), _backend(3)]
ES = np.linspace(-1.0, 4.0, 26)
DELTA = 0.5     # nt = 6/(DELTA dt) = 120 steps at the default dt


def spins(version, n=8, j2=0.3, jz=1.0, hx=0.0, hz=0.0, dm=0.0, maxm=64):
    """J1-J2 XXZ chain in a field, with a Dzyaloshinskii-Moriya term dm
    along z, which makes H complex"""
    sc = spinchain.Spin_Chain([2]*n, itensor_version=version)
    h = 0
    for d, J in ((1, 1.0), (2, j2)):
        for i in range(n - d):
            h = h + J*(sc.Sx[i]*sc.Sx[i+d] + sc.Sy[i]*sc.Sy[i+d]
                       + jz*sc.Sz[i]*sc.Sz[i+d])
    for i in range(n - 1):
        h = h + dm*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
    for i in range(n):
        h = h + hx*sc.Sx[i] + hz*sc.Sz[i]
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = maxm, 20
    return sc


def hubbard(version, n=4, maxm=64):
    """Hubbard chain t=1, U=2 at half filling; every hopping skips a site"""
    fc = fermionchain.Spinful_Fermionic_Chain(n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h - (fc.Cdagup[i]*fc.Cup[i+1] + fc.Cdagup[i+1]*fc.Cup[i])
        h = h - (fc.Cdagdn[i]*fc.Cdn[i+1] + fc.Cdagdn[i+1]*fc.Cdn[i])
    for i in range(n):
        h = h + 2.0*(fc.Nup[i] - 0.5)*(fc.Ndn[i] - 0.5)
    fc.set_hamiltonian(h)
    fc.maxm, fc.nsweeps = maxm, 20
    return fc


def spectrum(chain, pair, mode="DMRG"):
    _, y = chain.get_dynamical_correlator(submode="TD", mode=mode,
            name=pair, es=ES, delta=DELTA, split=True)
    return np.asarray(y)


def off_ed(build, pairf, version):
    """largest deviation from mode="ED" relative to the peak"""
    ed = build("python")
    ref = spectrum(ed, pairf(ed), mode="ED")
    c = build(version)
    y = spectrum(c, pairf(c))
    return np.max(np.abs(y - ref))/np.max(np.abs(ref))


MODELS = {
    # Sz_c Sz_c on the J1-J2 chain: an adjoint pair of a real H, one state
    "j1j2": (spins, lambda c: (c.Sz[3], c.Sz[3])),
    # the end orbital of the Hubbard chain, whose start takes the expansion
    "hubbard": (hubbard, lambda c: (c.C[0], c.Cdag[0])),
}


@pytest.mark.parametrize("model", sorted(MODELS))
@pytest.mark.parametrize("version", BACKENDS)
def test_split_matches_ed_on_beyond_nearest_neighbour_models(version, model):
    build, pairf = MODELS[model]
    assert off_ed(build, pairf, version) < 1e-6


@pytest.mark.parametrize("version", BACKENDS)
def test_split_non_adjoint_pair_matches_ed(version):
    """Sx_2 Sy_5 in a tilted field: the two starts carry opposite phases
    under conjugation, the density is imaginary, and the adjoint pair comes
    from the conjugates of the two evolved states"""
    def build(v):
        return spins(v, jz=0.7, hx=0.2, hz=0.3)
    assert off_ed(build, lambda c: (c.Sx[2], c.Sy[5]), version) < 1e-6


@pytest.mark.parametrize("version", BACKENDS)
def test_split_with_a_complex_hamiltonian_matches_ed(version):
    """a Dzyaloshinskii-Moriya term makes H complex, so the backward states
    are evolved explicitly, four of them for a non-adjoint pair"""
    def build(v):
        return spins(v, dm=0.3)
    pairf = lambda c: (c.Sx[2] + 1j*c.Sy[2], c.Sx[5] - 1j*c.Sy[5])
    assert off_ed(build, pairf, version) < 1e-6


@pytest.mark.parametrize("version", BACKENDS)
def test_conjugation_route_is_the_general_route(version, monkeypatch):
    """At a truncated bond dimension, the states obtained by conjugation
    give the spectrum of the backward states evolved explicitly, on one
    ground state"""
    c = spins(version, maxm=6)
    pairs = ((c.Sz[2], c.Sz[2]), (c.Sz[2], c.Sz[5]))
    ys = {}
    for route in ("conjugation", "general"):
        if route == "general":
            # no start is taken as real, so every backward state is evolved
            monkeypatch.setattr(timedependent, "CONJUGATION_DEFECT", -1.0)
        for k, pair in enumerate(pairs):
            ys[route, k] = spectrum(c, pair)
    for k in range(len(pairs)):
        a, b = ys["conjugation", k], ys["general", k]
        assert np.max(np.abs(a - b))/np.max(np.abs(a)) < 1e-6



def test_python_matches_v3_at_a_larger_size():
    """the split on the two session backends, 16 sites of the J1-J2 chain at
    maxm=32, below the full bond dimension"""
    if not cppext.available(3):
        pytest.skip("needs the compiled itensor_version=3 extension")
    ys = []
    for version in ("python", 3):
        c = spins(version, n=16, maxm=32)
        ys.append(spectrum(c, (c.Sz[8], c.Sz[8])))
    assert np.max(np.abs(ys[0] - ys[1]))/np.max(np.abs(ys[1])) < 1e-3


@pytest.mark.parametrize("version", BACKENDS)
def test_split_in_a_conserved_sector_matches_ed(version):
    """J1-J2 at Sz=0, where the starts are sector states below the full
    bond dimension and take the expansion, against ED in the sector"""
    def build(v):
        sc = spins(v)
        sc.set_conserved_sector(Sz=0)
        return sc
    assert off_ed(build, lambda c: (c.Sz[3], c.Sz[4]), version) < 1e-6
