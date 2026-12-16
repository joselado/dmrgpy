"""The KPM recursion of itensor_version="julia_live" on a GPU
(mpsjulialive/device.py), for spins and for fermions, on one site and
between two sites. Skipped unless Julia, CUDA.jl and a working GPU are all
there.

On dense sites the scaled MPO and the vectors are copied to the card and
the recursion runs there: at 8 sites with kpmmaxm=40 no bond is cut by
kpmmaxm, so its moments are those of the CPU recursion to the cutoff, which
the card applies once per step and the CPU twice, on the
accelerated route (an autocorrelator) and on the full one (two vectors,
for a pair on two sites, where a fermion pair carries its Jordan-Wigner
string between them). A recursion of a conserved sector, on block-sparse
QN tensors, stays on the CPU, where it is faster, warns, and gives the
curve of ED.

The switch turns on Julia's signal handlers, which can only happen before
Julia starts, so in a session where an earlier test started it these
tests skip; run them alone, or the whole suite with
PYTHON_JULIACALL_HANDLE_SIGNALS=yes, on a node with a GPU."""
import importlib.util
import shutil
import warnings

import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain

ES = np.linspace(-4.0, 6.0, 401)
DELTA = 0.15
# a dense curve against ED: the DMRG window comes from a short band-edge
# solve and sets the number of moments, so on the CPU these curves are
# 5e-4 to 9e-4 of the peak off ED, spins and fermions, onsite and nonlocal
BOUND_DENSE = 2e-3


@pytest.fixture
def cuda_device():
    if importlib.util.find_spec("juliacall") is None:
        pytest.skip("requires juliacall")
    # before the switch, which sets Julia's signal option when Julia has
    # not started yet: on a machine with no NVIDIA driver nothing is set
    if shutil.which("nvidia-smi") is None:
        pytest.skip("no NVIDIA driver on this machine")
    from dmrgpy.mpsjulialive import device
    try:
        device.set_backend("cuda")
    except (ImportError, device.DeviceUnavailableError) as ex:
        # a broken copy to a working card is a RuntimeError, and fails
        pytest.skip("no usable GPU for julia_live: %s" % ex)
    yield device
    device.set_backend("cpu")
    device.set_eigh("auto")


def _xxz_chain(field=0.0, n=8):
    """XXZ chain in a uniform field, which conserves Sz only. At zero field
    the ground state is a singlet well separated from the rest; at 0.3 the
    Sz=-1 level lies 1.3e-3 above it, so the field is used in a sector
    only."""
    sc = spinchain.Spin_Chain([2]*n)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
            + 0.6*sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
    h = h + sum(field*sc.Sz[i] for i in range(n))
    sc.set_hamiltonian(h)
    return sc


def _tv_chain(n=8):
    """Spinless t-V chain with a weak onsite energy at one edge, which
    breaks the reflection symmetry"""
    fc = fermionchain.Fermionic_Chain(n)
    h = sum(-(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i])
            for i in range(n-1))
    h = h + sum(0.7*fc.N[i]*fc.N[i+1] for i in range(n-1)) + 0.13*fc.N[0]
    fc.set_hamiltonian(h)
    return fc


def _julia(chain):
    chain.setup_julia()
    chain.maxm, chain.nsweeps = 40, 10
    return chain


# (id, chain builder, pair (A, B) of S_AB(w)), on dense sites
DENSE = [
    ("spin-onsite", _xxz_chain, lambda c: (c.Sz[2], c.Sz[2])),
    ("spin-nonlocal", _xxz_chain, lambda c: (c.Sz[2], c.Sz[5])),
    ("fermion-onsite", _tv_chain, lambda c: (c.C[3], c.Cdag[3])),
    ("fermion-nonlocal", _tv_chain, lambda c: (c.C[2], c.Cdag[5])),
]


@pytest.mark.parametrize("make,pair,accelerate", [
    pytest.param(make, pair, True, id=name) for name, make, pair in DENSE]
    + [pytest.param(_xxz_chain, DENSE[0][2], False, id="spin-onsite-full")])
def test_dense_moments_on_the_card_are_the_cpu_ones(cuda_device, make, pair,
                                                    accelerate):
    """The Chebyshev moments <A^dag GS|T_k(X)|B GS> with X = H/10, from the
    same operator and the same two vectors on both devices. An onsite pair
    takes the accelerated route, a pair on two sites (two vectors) the full
    one. The bound is the cutoff of the truncation (1e-12 of the weight per
    bond), not rounding. The operands the recursion receives are checked to
    be on the card, and a fallback to the CPU fails the test. Both places of
    the eigh: which one "auto" takes depends on the card."""
    from dmrgpy.mpsjulialive import dynamics as jd
    from dmrgpy.mpsjulialive.device import DeviceFallbackWarning
    from dmrgpy.mpsjulialive.juliasession import Main
    from dmrgpy.mpsjulialive.mpo import MPO
    c = _julia(make())
    c.kpmmaxm = 40
    A, B = pair(c)
    gs = c.get_gs()
    b = c.applyoperator(B, gs)
    ad = c.applyoperator(A.get_dagger(), gs)
    X = c.hamiltonian*0.1
    on_card = Main.seval("x -> all(t -> ITensors.NDTensors.data("
                         "ITensors.storage(t)) isa CUDA.CuArray, x)")
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeviceFallbackWarning)
        operands = cuda_device.kpm_operands(MPO(X, MBO=c).jlmpo, b.jlmps,
                                            ad.jlmps)
        assert all(bool(on_card(x)) for x in operands)
        mg = []
        for place in ("host", "device"):
            cuda_device.set_eigh(place)
            mg.append(jd.general_kpm_moments(c, X, b, ad, 60, accelerate))
    cuda_device.set_backend("cpu")
    mc = jd.general_kpm_moments(c, X, b, ad, 60, accelerate)
    # ||B GS|| ||A^dag GS||, the bound of every moment
    scale = np.sqrt(abs(complex(Main.overlap(b.jlmps, b.jlmps)))
                    * abs(complex(Main.overlap(ad.jlmps, ad.jlmps))))
    for m in mg:
        assert np.max(np.abs(m - mc)) < 1e-8*scale


@pytest.mark.parametrize("make,pair", [
    pytest.param(make, pair, id=name) for name, make, pair in DENSE])
def test_dense_curve_on_the_card_matches_ed(cuda_device, make, pair):
    """S_AB(w) on the card against ED, to the window of the short
    band-edge solve of DMRG, which sets the number of moments (see
    BOUND_DENSE)."""
    from dmrgpy.mpsjulialive.device import DeviceFallbackWarning
    c = _julia(make())
    with warnings.catch_warnings():
        warnings.simplefilter("error", DeviceFallbackWarning)
        _, y = c.get_dynamical_correlator(name=pair(c), es=ES, delta=DELTA)
    ref = make()
    _, ye = ref.get_dynamical_correlator(name=pair(ref), es=ES, delta=DELTA,
                                         mode="ED")
    y, ye = np.asarray(y), np.asarray(ye)
    assert np.max(np.abs(y - ye)) < BOUND_DENSE*np.max(np.abs(ye))


# (id, chain builder, pair, sector), pairs that change the charge
SECTOR = [
    ("spin-nonlocal-Sz", lambda: _xxz_chain(0.3), lambda c: (c.Sx[2], c.Sx[5]),
     dict(Sz=0)),
    ("fermion-onsite-Nf", _tv_chain, lambda c: (c.C[3], c.Cdag[3]),
     dict(Nf=4)),
    ("fermion-nonlocal-Nf", _tv_chain, lambda c: (c.C[2], c.Cdag[5]),
     dict(Nf=4)),
]


@pytest.mark.parametrize("make,pair,sector", [
    pytest.param(make, pair, sector, id=name)
    for name, make, pair, sector in SECTOR])
def test_sector_recursion_stays_on_the_cpu(cuda_device, make, pair, sector):
    """A pair that changes the charge in a sector: its channels run on QN
    tensors, stay on the CPU with a warning, and the curve is the one of
    ED, whose windows are exact here."""
    from dmrgpy.mpsjulialive.device import DeviceFallbackWarning
    ref = make()
    ref.set_conserved_sector(**sector)
    _, ye = ref.get_dynamical_correlator(name=pair(ref), es=ES, delta=DELTA,
                                         mode="ED")
    c = _julia(make())
    c.set_conserved_sector(**sector)
    with pytest.warns(DeviceFallbackWarning):
        _, y = c.get_dynamical_correlator(name=pair(c), es=ES, delta=DELTA)
    y, ye = np.asarray(y), np.asarray(ye)
    assert np.max(np.abs(y - ye)) < 1e-6*np.max(np.abs(ye))
