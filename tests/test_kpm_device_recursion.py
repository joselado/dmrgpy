"""The KPM recursion written for a device (pyitensor/kpmdevice.py under JAX,
mpsjulialive/kpm_device.jl on arrays): one density-matrix pass per
Chebyshev step instead of an apply and a sum. julia_live takes it on the
CPU too, for dense tensors.

The kernels do not name a card, so they are tested here on the CPU, where
JAX and plain Julia arrays run the same code. The references are the host
recursion where no bond is cut, the recursion at a bond dimension that is
exact for the chain where bonds are cut, and ED for the curves."""
import importlib.util

import numpy as np
import pytest

from dmrgpy import fermionchain, kpmdmrg, spinchain
from dmrgpy.pyitensor import backend as bk

BACKENDS = [
    pytest.param("python", marks=pytest.mark.skipif(
        importlib.util.find_spec("jax") is None, reason="requires jax")),
    pytest.param("julia_live", marks=pytest.mark.skipif(
        importlib.util.find_spec("juliacall") is None,
        reason="requires juliacall"))]


def _spins(n=8, chiral=0.0):
    """XXZ chain; a Dzyaloshinskii-Moriya term and a three-spin term make
    H and its ground state complex"""
    sc = spinchain.Spin_Chain(["S=1/2"]*n)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
            + 0.6*sc.Sz[i]*sc.Sz[i+1] for i in range(n-1))
    if chiral:
        h = h + chiral*sum(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1]
                           for i in range(n-1))
        h = h + 0.1*sum(sc.Sx[i]*sc.Sz[i+1]*sc.Sy[i+2] for i in range(n-2))
    sc.set_hamiltonian(h)
    return sc


def _fermions(n=8):
    fc = fermionchain.Fermionic_Chain(n)
    h = sum(-(fc.Cdag[i]*fc.C[i+1] + fc.Cdag[i+1]*fc.C[i])
            for i in range(n-1))
    h = h + sum(0.7*fc.N[i]*fc.N[i+1] for i in range(n-1)) + 0.13*fc.N[0]
    fc.set_hamiltonian(h)
    return fc


CASES = {
    "real-onsite": (_spins, lambda c: (c.Sz[2], c.Sz[2])),
    "complex-pair": (lambda: _spins(chiral=0.2), lambda c: (c.Sz[2], c.Sz[4])),
    "fermion-pair": (_fermions, lambda c: (c.C[2], c.Cdag[5]))}


@pytest.fixture
def switches():
    yield bk
    bk.set_kpm_backend(None)
    bk.set_kpm_precision("double")
    bk.set_kpm_eigh("auto")


def _setup(chain, backend, pair, m=40):
    if backend == "julia_live":
        chain.setup_julia()
    else:
        chain.setup_python()
    chain.maxm, chain.nsweeps, chain.kpmmaxm = 40, 10, m
    A, B = pair(chain)
    gs = chain.get_gs()
    return chain.applyoperator(B, gs), chain.applyoperator(A.get_dagger(), gs)


def _device_moments(chain, b, a, n, precision="double", place="auto"):
    """Moments of X = H/10 through the one-truncation recursion"""
    X = chain.hamiltonian*0.1
    if chain.itensor_version == "julia_live":
        from dmrgpy.mpsjulialive.juliasession import Main
        from dmrgpy.mpsjulialive.mpo import MPO
        out = Main.kpm_moments_device(
            MPO(X, MBO=chain).jlmpo, b.jlmps, None if a is None else a.jlmps,
            n, chain.kpmmaxm, chain.kpmcutoff, precision == "single", place)[0]
        return np.array([complex(z) for z in out])
    bk.set_kpm_backend("jax")
    bk.set_kpm_precision(precision)
    bk.set_kpm_eigh(place)
    try:
        return np.array(kpmdmrg.general_kpm_moments_cpp_ext(
            chain, X, b, b if a is None else a, n, a is None))
    finally:
        bk.set_kpm_backend(None)


def _host_moments(chain, b, a, n):
    """The recursion with an apply and a sum per step: NumPy, or kpm.jl,
    which julia_live takes by itself only in a conserved sector"""
    if chain.itensor_version == "julia_live":
        from dmrgpy.mpsjulialive.juliasession import Main
        from dmrgpy.mpsjulialive.mpo import MPO
        H = MPO(chain.hamiltonian*0.1, MBO=chain).jlmpo
        m, cut = chain.kpmmaxm, chain.kpmcutoff
        out = (Main.kpm_moments_accelerated(H, b.jlmps, n, m, cut)[0]
               if a is None else
               Main.kpm_moments_full(H, b.jlmps, a.jlmps, n, m, cut))
        return np.array([complex(z) for z in out])
    return np.array(kpmdmrg.general_kpm_moments_cpp_ext(
        chain, chain.hamiltonian*0.1, b, b if a is None else a, n, a is None))


@pytest.mark.parametrize("case", list(CASES))
@pytest.mark.parametrize("backend", BACKENDS)
def test_moments_are_those_of_the_host_recursion(switches, backend, case):
    """<A^dag GS|T_k(X)|B GS> where kpmmaxm cuts no bond. The bound is the
    cutoff of the truncation, 1e-12 of the weight per bond, which the two
    recursions apply to different sums, and not rounding. Both places of
    the eigh, and products in single precision, where a weight below 1e-7
    of the vector is not resolved."""
    make, pair = CASES[case]
    c = make()
    b, a = _setup(c, backend, pair)
    a = None if case.endswith("onsite") else a
    ref = _host_moments(c, b, a, 60)
    scale = np.max(np.abs(ref))
    for place in ("host", "device"):
        out = _device_moments(c, b, a, 60, place=place)
        assert len(out) == len(ref)
        assert np.max(np.abs(out - ref)) < 1e-8*scale
    out = _device_moments(c, b, a, 60, precision="single", place="host")
    assert np.max(np.abs(out - ref)) < 1e-4*scale


@pytest.mark.parametrize("backend", BACKENDS)
def test_truncated_moments_are_as_good_as_the_host_ones(switches, backend):
    """At kpmmaxm=12 on ten sites (32 is exact) both recursions are cut.
    One truncation per step must not be worse than the two of the host."""
    c = _spins(n=10)
    b, _ = _setup(c, backend, CASES["real-onsite"][1])
    exact = _host_moments(c, b, None, 80)
    c.kpmmaxm = 12
    host = np.max(np.abs(_host_moments(c, b, None, 80) - exact))
    out = np.max(np.abs(_device_moments(c, b, None, 80) - exact))
    assert host > 1e-6*abs(exact[0])   # the case does cut
    assert out < 2.0*host


@pytest.mark.skipif(importlib.util.find_spec("jax") is None,
                    reason="requires jax")
@pytest.mark.parametrize("sector", [None, {"Nf": 4}])
def test_fermion_curve_matches_ed(switches, sector):
    """S_AB(w) of a density pair with the recursion under JAX and the chain
    under NumPy against ED, also in a conserved sector, where every
    Chebyshev vector is projected on it."""
    es = np.linspace(-1.0, 6.0, 201)
    c = _fermions()
    c.setup_python()
    c.maxm, c.nsweeps = 40, 10
    if sector:
        c.set_conserved_sector(**sector)
    pair = (c.N[2], c.N[2])
    _, ref = c.get_dynamical_correlator(name=pair, es=es, delta=0.15,
                                        mode="ED", submode="KPM")
    switches.set_kpm_backend("jax")
    _, y = c.get_dynamical_correlator(name=pair, es=es, delta=0.15,
                                      submode="KPM")
    assert np.max(np.abs(y - ref)) < 2e-3*np.max(np.abs(ref))


@pytest.mark.skipif(importlib.util.find_spec("jax") is None,
                    reason="requires jax")
@pytest.mark.parametrize("precision,tol", [("double", 1e-6), ("single", 1e-3)])
def test_nonhermitian_curve_matches_ed(switches, precision, tol):
    """The biorthogonal recursion of the non-Hermitian KPM under JAX, for a
    pair of hoppings across an asymmetric-hopping chain, against ED."""
    from test_julia_live_nhkpm import KW, chain, ed_reference, pairs
    from dmrgpy.nonhermitian import kpm as nhkpm
    ref = ed_reference(1)
    c = chain("python")
    switches.set_kpm_backend("jax")
    switches.set_kpm_precision(precision)
    _, y = nhkpm.dynamical_correlator_nhkpm(c, name=pairs(c)[1], **KW)
    assert np.max(np.abs(np.asarray(y) - ref)) < tol*np.max(np.abs(ref))
