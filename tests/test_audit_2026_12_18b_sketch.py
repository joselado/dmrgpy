"""Regressions of the 2026-12-18b hole hunt (docs/audit_2026_12_18b_hole_hunt.md),
the cluster of the random sketch.

- Every sketched apply drew its random product states from a generator of
  seed 0, so the 8*nst factors of the Taylor anneal of Thermal_Spin_Chain
  reused one draw at every step. Where maxm cuts, the error of the sketch is
  then correlated from step to step: on 10 spins (J1-J2-J3 Heisenberg,
  maxm=24, T=0.05) the thermal energy ended 1.6 ("python") and 1.45 (v3)
  times further from ED than with the density matrices, silently. A public
  call that runs a recursion of sketched operations now carries one
  generator over them (sketchstream.py, Chain.begin_sketch_stream).
- The generator of a call is seeded again at its start, so the same call
  twice gives the same number to the bit.
"""
import contextlib
import io
import warnings

import numpy as np
import pytest

from dmrgpy import cppext, spinchain, thermal

VERSIONS = ["python",
            pytest.param(3, marks=pytest.mark.skipif(
                not cppext.available(3),
                reason="the itensor_version=3 extension is not compiled"))]

_J = (1.0, 0.5, 0.25)  # first, second and third neighbours


def _heisenberg(S, n):
    """The J1-J2-J3 Heisenberg chain on the spin operators S = (Sx, Sy, Sz)"""
    return sum(Jr*(S[0][i]*S[0][i+r] + S[1][i]*S[1][i+r] + S[2][i]*S[2][i+r])
               for r, Jr in enumerate(_J, start=1) for i in range(n - r))


def _thermal_energy_ed(n, T):
    """The thermal energy of the chain from the dense 2^n matrix, with
    Sx Sx + Sy Sy = (S+ S- + S- S+)/2"""
    import scipy.sparse as sp
    sp_, sz = sp.csr_matrix([[0., 1.], [0., 0.]]), sp.csr_matrix(np.diag([0.5, -0.5]))

    def op(o, i):
        return sp.kron(sp.kron(sp.identity(2**i), o), sp.identity(2**(n - i - 1)),
                       format="csr")
    P = [op(sp_, i) for i in range(n)]
    Z = [op(sz, i) for i in range(n)]
    H = sp.csr_matrix((2**n, 2**n))
    for r, Jr in enumerate(_J, start=1):
        for i in range(n - r):
            j = i + r
            H = H + Jr*(0.5*(P[i] @ P[j].T + P[i].T @ P[j]) + Z[i] @ Z[j])
    w = np.linalg.eigvalsh(H.toarray())
    p = np.exp(-(w - w.min())/T)
    return float(np.sum(p*w)/np.sum(p))


def _thermal_energy(version, method, n, maxm, T):
    """The energy of the purified state of the Taylor anneal"""
    np.random.seed(1)
    tc = thermal.Thermal_Spin_Chain(["S=1/2"]*n, itensor_version=version)
    tc.MBChain.maxm, tc.MBChain.nsweeps = maxm, 10
    tc.MBChain.compress_method = method
    tc.anneal_method = "taylor"
    h = _heisenberg((tc.Sx, tc.Sy, tc.Sz), n)
    tc.set_hamiltonian(h)
    tc.T = T
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wf = tc.get_gs()
    return float(np.real(tc.MBChain.aMb(wf, h, wf))/np.real(wf.dot(wf)))


@pytest.mark.parametrize("version", VERSIONS)
@pytest.mark.parametrize("maxm", [20, 24])  # 24 in the full suite
def test_the_sketched_anneal_is_as_close_to_ed_as_the_density_matrices(maxm, version):
    """10 spins at T=0.05, where maxm cuts: with one draw at every factor
    the sketched anneal was 2.30 and 1.60 times ("python", maxm 20 and 24)
    and 1.45 times (v3, both) further from ED than the density matrices;
    with one generator over the anneal it is 1.09 and 1.06 ("python") and
    0.85 and 0.98 (v3)"""
    n, T = 10, 0.05
    e_ed = _thermal_energy_ed(n, T)
    det = _thermal_energy(version, "deterministic", n, maxm, T) - e_ed
    auto = _thermal_energy(version, "auto", n, maxm, T) - e_ed
    assert det > 0      # the truncation is felt
    assert auto < 1.2*det


@pytest.mark.parametrize("version", VERSIONS)
def test_a_sketched_evolution_repeats_bit_for_bit(version):
    """exp(-i t H)|psi> by MPO steps at a maxm that cuts, twice from one
    state on one chain: the generator of the call starts again at seed 0,
    so the two answers are the same to the bit. nt0=30 is enough steps for
    the coefficients of h, so no band is solved from a random start"""
    n = 8
    np.random.seed(2)
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    h = _heisenberg((sc.Sx, sc.Sy, sc.Sz), n)
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 6, 6
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        wf = (sc.Sx[0] + sc.Sz[3])*sc.get_gs()
        a = sc.exponential(-0.5j*h, wf, nt0=30)
        b = sc.exponential(-0.5j*h, wf, nt0=30)
    assert a.dot(wf) == b.dot(wf)
    assert a.dot(a) == b.dot(b)
