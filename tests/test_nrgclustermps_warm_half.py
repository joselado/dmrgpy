"""The half head of basis_change, warm from the full head (_half_state,
the author's pick of 2026-12-17): the state of the full head in its
sector, cut to maxm//2 by an SVD sweep and swept at maxm//2 in the same
sector. The cold route solved the sector again from a random start, so
basis_change carried the noise of the start.

The truncated head is the dimer of test_nrgclustermps.py on 5 Wilson
sites at Nf = 7, solved at maxm 24 where the exact state needs 64, so
the half head at maxm 12 is truncated. The exact head is exact_head of
test_nrgclustermps.py, whose half at maxm 32 holds the state exactly."""

import copy
import warnings

import numpy as np
import pytest

from dmrgpy import mps, nrgclustermps
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, VERSIONS, exact_head, hcluster, wilson

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")

NF = 7


def truncated_head(version):
    eps, t = wilson(5)
    fc = nrgclustermps.cluster_head_chain(hcluster(CLUSTERS["dimer"]),
                                          [1.0, 0.0], TD, eps, t, mu=0.3,
                                          itensor_version=version, maxm=24,
                                          nsweeps=10)
    with warnings.catch_warnings():
        warnings.filterwarnings(
            "ignore", message="the DMRG ground state did not converge")
        return nrgclustermps.sector_state(fc, NF)


def cut_energy(c, m):
    """<H> of the start of the warm half: the state of c in its sector,
    on a new session of its source, cut to m states per bond."""
    sec = c.head_sector
    x = copy.deepcopy(nrgclustermps._source_of(c))
    x.maxm = m
    x.set_conserved_sector(Nf=sec["Nf"], Sz=sec["Sz"])
    h = x._session.rebase_sector_mps(c.head_sector_wf.cpp_handle, m)
    wf = mps.MPS(x, cpp_handle=h)
    return float(np.real(x.vev(x.hamiltonian, wf=wf)))


def sector_moments(h, nf):
    """<(N - Nf)^2> and 2<S^z> of the promoted state of h."""
    N = sum(h.Nup[i] + h.Ndn[i] for i in range(h.ns))
    S = sum(h.Sz[i] for i in range(h.ns))
    return (float(np.real(h.vev((N - nf)*(N - nf)))),
            float(np.real(2*h.vev(S))))


@pytest.mark.parametrize("version", VERSIONS)
def test_warm_half_lies_between_the_full_state_and_its_cut(version):
    """The warm half is in the sector of the full state, and its energy
    lies between that of the full state and that of its start, the full
    state cut to maxm 12: the sweeps at maxm 12 only lower the energy of
    the cut. It is at or below every cold half solved from a random
    start, and a second warm half from the same full state is the same
    state.

    Measured on d22 (2026-12-17), seeds 0 to 5, three cold halves each:
    the warm half 4.8e-3 (v3) and 4.7e-3 ("python") above the full
    state, the cut 9.7e-4 and 1.1e-3 above the warm half, the warm half
    within 4e-15 of the best cold half on v3 and 4e-13 to 4.5e-8 below
    it on "python" (cold spread up to 3e-14 and 5.9e-6),
    |<(N - Nf)^2>| at most 5e-14, two warm halves equal to the bit.
    The bound on the cold halves, 1e-9, is a margin over rounding only.
    It does not hold on every head: on the trimer of the same tests
    (maxm 24, 4 Wilson sites) on v3 two of ten cold halves find a state
    of the same sector 1.04e-4 below the warm half, 7% of its distance
    to the full state, and slightly closer to it (1 - F = 1.520e-3
    against 1.529e-3), with basis_change 0.0230 against 0.0235; "python"
    finds the lower state warm. A likely cause, not tested, is that the
    Schmidt values of the full state at the cut are 2 to 3% apart on
    the middle bonds."""
    np.random.seed(0)
    c, e0 = truncated_head(version)
    h = nrgclustermps._half_state(c)
    assert h.maxm == 12 and h.head_sector == c.head_sector
    n2, sz2 = sector_moments(h, NF)
    assert abs(n2) < 1e-10 and sz2 == pytest.approx(1.0, abs=1e-10)
    e_cut = cut_energy(c, 12)
    assert e0 - 1e-10 <= h.head_energy <= e_cut + 1e-10
    assert h.head_energy - e0 > 1e-4 # the half is truncated
    cold = [nrgclustermps.sector_state(nrgclustermps._source_of(c), NF,
                                       maxm=12, nsweeps=c.nsweeps)[1]
            for _ in range(2)]
    assert h.head_energy <= min(cold) + 1e-9
    c.head_half = {}
    again = nrgclustermps._half_state(c)
    assert again.head_energy == pytest.approx(h.head_energy, abs=1e-12)


@pytest.mark.parametrize("version", VERSIONS)
def test_basis_change_of_an_exact_head_is_at_rounding(version):
    """On the exact head the cut to maxm 32 drops nothing, so the warm
    half is the full state and basis_change is the change of the tail
    between two calls on one state, at rounding.

    Measured on d22 (2026-12-17): the half energy equal to the full one
    to 1.3e-15, basis_change 6.1e-15 ("python") and 1.6e-11 (v3)."""
    np.random.seed(0)
    c = exact_head(version)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        r, info = nrgclustermps.head_tail_poles(c, 0, {"o0": 0}, info=True,
                                                keep=None, Lambda=2.0,
                                                task=False)
    (ch,) = c.head_half.values()
    assert ch.head_energy == pytest.approx(c.head_energy, abs=1e-10)
    assert info["basis_change"]["max"] < 1e-8


@pytest.mark.parametrize("version", ["python"])
def test_basis_change_of_a_truncated_head_is_reproducible(version):
    """Two calls of head_tail_poles(info=True) on one truncated head,
    with the half head solved again in between, give the same
    basis_change: the half head carries no start of its own.

    Measured on d22 (2026-12-17): basis_change 0.763 in four calls, the
    same to the bit; with the half head solved cold, as before, the
    four calls spread by 5.9e-5 ("python"; 8e-12 on v3, where the cold
    halves of this head land on one state)."""
    np.random.seed(0)
    c, _ = truncated_head(version)
    kw = dict(keep=None, Lambda=2.0, nkry=30)
    out = []
    for _ in range(2):
        c.head_half = {}
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            r, info = nrgclustermps.head_tail_poles(c, 1, {"o0": 0},
                                                    info=True, **kw)
        out.append(info["basis_change"]["max"])
    assert out[0] > nrgclustermps.BASIS_CHANGE_TOL
    assert out[1] == pytest.approx(out[0], abs=1e-8)


@pytest.mark.parametrize("version", ["python"])
def test_the_warm_start_on_jax_is_the_numpy_one(version):
    """The start of the warm half on "python" (rebase_sector_mps, the cut
    of Grading.cut) on the JAX backend gives the state it gives on NumPy:
    the same bonds and a fidelity of 1 to rounding.

    Measured on d22 (2026-12-17), JAX on the CPU: 1 - F = 1.1e-16."""
    jax = pytest.importorskip("jax", reason="the JAX backend needs jax")
    from dmrgpy.pyitensor import backend
    from dmrgpy.pyitensor.chain import _mps_arrays_lpr
    try:
        (jax.numpy.zeros(16).reshape(4, 4) + 1.0).block_until_ready()
    except Exception as err: # a device held by another process
        pytest.skip("JAX could not use its device: %s" % str(err)[:200])
    np.random.seed(0)
    c, _ = truncated_head(version)
    sec = c.head_sector
    x = copy.deepcopy(nrgclustermps._source_of(c))
    x.set_conserved_sector(Nf=sec["Nf"], Sz=sec["Sz"])
    out = {}
    try:
        for name in ("numpy", "jax"):
            backend.set_backend(name)
            wf = x._session.rebase_sector_mps(c.head_sector_wf.cpp_handle, 12)
            out[name] = [np.asarray(backend.to_host(M))
                         for M in _mps_arrays_lpr(wf)]
    finally:
        backend.set_backend("numpy")
    A, B = out["numpy"], out["jax"]
    assert [M.shape for M in A] == [M.shape for M in B]

    def ovl(X, Y):
        E = np.ones((1, 1), dtype=complex)
        for a, b in zip(X, Y):
            E = np.einsum("xy,xpz->ypz", E, np.conj(a))
            E = np.einsum("ypz,ypw->zw", E, b)
        return E[0, 0]
    f = abs(ovl(A, B))**2/(ovl(A, A).real*ovl(B, B).real)
    assert abs(1.0 - f) < 1e-12
