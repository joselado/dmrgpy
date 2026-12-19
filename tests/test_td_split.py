"""The split real-time evolution of submode="TD", the default where it
applies (timedependent.split_series).

The overlap the one-run route takes at time t, of B|GS> with
e^{-i(H-E0)t} A^dagger|GS>, is the overlap of e^{+i(H-E0)t/2} B|GS> with
e^{-i(H-E0)t/2} A^dagger|GS>, two states evolved to half of t each
(Kennes and Karrasch, arXiv:1404.3704). For a real H and starts real up to
a phase the backward states are the conjugates of the forward ones times
that phase, so a non-adjoint pair takes two states and an adjoint pair
one. Every check is against mode="ED" of the same call, or between two
routes of the split.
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
            if J: h = h + J*(sc.Sx[i]*sc.Sx[i+d] + sc.Sy[i]*sc.Sy[i+d]
                             + jz*sc.Sz[i]*sc.Sz[i+d])
    for i in range(n - 1):
        if dm: h = h + dm*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
    for i in range(n):
        if hx or hz: h = h + hx*sc.Sx[i] + hz*sc.Sz[i]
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


def spectrum(chain, pair, mode="DMRG", delta=DELTA):
    _, y = chain.get_dynamical_correlator(submode="TD", mode=mode,
            name=pair, es=ES, delta=delta, split=True)
    return np.asarray(y)


def off_ed(build, pairf, version):
    """largest deviation from mode="ED" relative to the peak"""
    ed = build("python")
    ref = spectrum(ed, pairf(ed), mode="ED")
    c = build(version)
    y = spectrum(c, pairf(c))
    return np.max(np.abs(y - ref))/np.max(np.abs(ref))


# A pair carries the phase e^{0.3i} on an operator, so that the starts are
# real up to a phase other than +-1 and every phase of the conjugation
# route enters (a real start would pass a phase error unseen).
PHASE = np.exp(0.3j)

MODELS = {
    # Sz_c Sz_c on the J1-J2 chain: an adjoint pair of a real H, one state
    "j1j2": (spins, lambda c: (PHASE*c.Sz[3], np.conj(PHASE)*c.Sz[3])),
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
    """Sx_2 and e^{0.3i} Sy_5 in a tilted field: the two starts carry
    different phases under conjugation, the density is complex, and the
    adjoint pair comes from the conjugates of the two evolved states"""
    def build(v):
        return spins(v, jz=0.7, hx=0.2, hz=0.3)
    # 5e-8 (v3) and 1.6e-7 ("python") off measured
    assert off_ed(build, lambda c: (c.Sx[2], PHASE*c.Sy[5]), version) < 2e-6


@pytest.mark.parametrize("version", BACKENDS)
def test_split_with_a_complex_hamiltonian_matches_ed(version):
    """a Dzyaloshinskii-Moriya term makes H complex, so the backward states
    are evolved explicitly, four of them for a non-adjoint pair"""
    def build(v):
        return spins(v, dm=0.3)
    pairf = lambda c: (c.Sx[2] + 1j*c.Sy[2], c.Sx[5] - 1j*c.Sy[5])
    assert off_ed(build, pairf, version) < 1e-6


@pytest.mark.parametrize("method", ["TDVP_CBE", "TDVP_GSE", "AUTO"])
@pytest.mark.parametrize("version", BACKENDS)
def test_split_with_each_integrator_matches_ed(version, method):
    """the per-step forms of the other integrators, forward and backward,
    on a non-adjoint pair of the J1-J2 chain, and AUTO on the
    nearest-neighbour chain, where the one-run route takes TEBD"""
    j2 = 0.0 if method == "AUTO" else 0.3
    def build(v):
        c = spins(v, j2=j2)
        c.tevol_method = method
        return c
    assert off_ed(build, lambda c: (c.Sz[2], PHASE*c.Sz[5]), version) < 1e-6


@pytest.mark.parametrize("version", BACKENDS)
def test_conjugation_route_is_the_general_route(version, monkeypatch):
    """At a truncated bond dimension, the states obtained by conjugation
    give the spectrum of the backward states evolved explicitly, on one
    ground state"""
    c = spins(version, maxm=6)
    pairs = ((PHASE*c.Sz[2], np.conj(PHASE)*c.Sz[2]),
             (c.Sz[2], PHASE*c.Sz[5]))
    phases = []
    real_phase = timedependent._conjugation_phase
    def spy(session, psi):
        out = real_phase(session, psi)
        phases.append(out)
        return out
    monkeypatch.setattr(timedependent, "_conjugation_phase", spy)
    ys = {}
    for route in ("conjugation", "general"):
        if route == "general":
            # the conjugation route ran on every start
            assert phases and all(p is not None for p in phases)
            # no start is taken as real, so every backward state is evolved
            monkeypatch.setattr(timedependent, "CONJUGATION_DEFECT", -1.0)
        for k, pair in enumerate(pairs):
            ys[route, k] = spectrum(c, pair, delta=1.0) # 60 steps
    for k in range(len(pairs)):
        a, b = ys["conjugation", k], ys["general", k]
        assert np.max(np.abs(a - b))/np.max(np.abs(a)) < 1e-6


def test_a_fallback_runs_the_one_run_route():
    """TEBD has no per-step form: the default takes the one-run route
    silently, and split=True warns and gives the same numbers"""
    import warnings
    c = spins("python", j2=0.0)
    c.tevol_method = "TEBD"
    pair = (c.Sz[2], c.Sz[2])
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        _, y0 = c.get_dynamical_correlator(submode="TD", name=pair, es=ES,
                                           delta=DELTA)
    with pytest.warns(UserWarning):
        y = spectrum(c, pair)
    assert np.max(np.abs(y - np.asarray(y0))) == 0.0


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
