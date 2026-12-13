"""Regressions of the 2026-12-13 hole hunt, cluster distribution.

- An explicit ED state of another conserved sector was read by
  get_distribution in the basis of the chain's sector (wf.v taken as it
  was), so a state of 2Sz=+2 read after set_conserved_sector(Sz=-2) gave
  a first moment of -0.046 for the true 0.356, while vev refused it.
- get_distribution on DMRG read none of its **kwargs, so wf0=state (a
  misspelled wf=) and any typo answered for the ground state, while ED
  raised; submode="maxent" ignored delta=, n= and kernel=.
- submode="maxent" ran for a non-Hermitian H, whose moments left the
  convention at k=2 and whose curve carried weights of 1e300.

Self-contained (no _helpers import), so a copy runs on an older tree.
"""
import warnings

import numpy as np
import pytest

from dmrgpy import spinchain

warnings.simplefilter("ignore")


def _heisenberg(n, backend):
    sc = spinchain.Spin_Chain([2]*n, itensor_version="python")
    if backend == "ED": sc.mode = "ED"
    sc.maxm = 30
    sc.nsweeps = 10
    h = sum(sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]+sc.Sz[i]*sc.Sz[i+1]
            for i in range(n-1))
    sc.set_hamiltonian(h)
    return sc


def _moments(x, y):
    y = np.real(np.asarray(y))
    return np.trapezoid(y, x), np.trapezoid(x*y, x)


# ------------------------------------- the state of another sector, on ED

def test_ed_distribution_refuses_a_state_of_another_sector():
    n = 6
    sc = spinchain.Spin_Chain([2]*n, itensor_version="python")
    sc.mode = "ED"
    h = sum(sc.Sx[i]*sc.Sx[i+1]+sc.Sy[i]*sc.Sy[i+1]+sc.Sz[i]*sc.Sz[i+1]
            for i in range(n-1))
    h = h+0.4*sum(sc.Sz)+0.3*sc.Sz[0]*sc.Sz[2]
    sc.set_hamiltonian(h)
    sc.set_conserved_sector(Sz=2)
    wf = sc.get_gs(mode="ED")
    sz0 = sc.vev(sc.Sz[0], wf=wf, mode="ED").real
    kw = dict(mode="ED", X=sc.Sz[0], delta=0.02, scale=2.0)
    w, m = _moments(*sc.get_distribution(wf=wf, **kw))
    assert w == pytest.approx(1.0, abs=1e-3)
    assert m == pytest.approx(sz0, abs=1e-3)
    # the norm is kept, as on DMRG: the density integrates to <wf|wf>
    w2, _ = _moments(*sc.get_distribution(wf=wf*2.0, **kw))
    assert w2 == pytest.approx(4.0, abs=4e-3)
    # Sz=-2 has the same dimension, 15 on 6 spins
    sc.set_conserved_sector(Sz=-2)
    with pytest.raises(ValueError, match="conserved sector"):
        sc.get_distribution(wf=wf, **kw)


# ------------------------------------------------- the keyword sinks

@pytest.mark.parametrize("backend", ["python", "ED"])
def test_get_distribution_refuses_wf0_and_typos(backend):
    sc = _heisenberg(6, backend)
    X = sc.Sz[0]*sc.Sz[1]
    with pytest.raises(TypeError, match=r"get_distribution: unknown "
                       r"keyword\(s\) wf0; the state to measure is passed "
                       r"as wf="):
        sc.get_distribution(X=X, wf0=object(), delta=0.05, scale=1.0)
    with pytest.raises(TypeError, match=r"get_distribution: unknown "
                       r"keyword\(s\) typo_keyword"):
        sc.get_distribution(X=X, typo_keyword=3, delta=0.05, scale=1.0)
    if backend == "python":
        # refused before any solve
        assert not sc.computed_gs
        with pytest.raises(TypeError, match=r"unknown keyword\(s\) kernel"):
            sc.get_distribution_moments(X=X, kernel="jackson", delta=0.05)


def test_get_distribution_without_x_still_names_x():
    """The check of X= comes first, so a call with neither X= nor a
    known keyword names X=."""
    sc = _heisenberg(4, "python")
    with pytest.raises(TypeError, match="X="):
        sc.get_distribution(es=np.linspace(-1, 1, 5))


def test_ed_distribution_refuses_an_unknown_method():
    sc = _heisenberg(4, "ED")
    with pytest.raises(ValueError, match="unknown method"):
        sc.get_distribution(mode="ED", X=sc.Sz[0], method="kpm")


def test_maxent_refuses_delta_and_kernel_and_reads_n():
    sc = _heisenberg(4, "python")
    A = sc.Sz[0]
    es = np.linspace(-0.1, 5.0, 400) # the window of the reconstruction
    for bad in (dict(delta=0.05), dict(kernel="lorentz")):
        with pytest.raises(TypeError, match=r"submode=\"maxent\"\): unknown "
                           r"keyword\(s\) %s" % list(bad)[0]):
            sc.get_dynamical_correlator(submode="maxent", name=(A, A),
                                        es=es, **bad)
    x6, y6 = sc.get_dynamical_correlator(submode="maxent", name=(A, A), es=es)
    x4, y4 = sc.get_dynamical_correlator(submode="maxent", name=(A, A), es=es,
                                         n=4)
    y6, y4 = np.real(np.asarray(y6)), np.real(np.asarray(y4))
    # both carry the weight <Sz Sz> = 1/4, and n= changes the curve
    assert np.trapezoid(y6, x6) == pytest.approx(0.25, rel=5e-2)
    assert np.trapezoid(y4, x4) == pytest.approx(0.25, rel=5e-2)
    assert np.max(np.abs(y6-y4)) > 1e-3*np.max(np.abs(y6))


# ------------------------------------ maxent for a non-Hermitian H

def test_maxent_is_refused_for_a_non_hermitian_hamiltonian():
    n, g = 6, 0.4
    sc = spinchain.Spin_Chain([2]*n, itensor_version="python")
    sc.maxm = 30
    sc.nsweeps = 10
    Sp = [sc.Sx[i]+1j*sc.Sy[i] for i in range(n)]
    Sm = [sc.Sx[i]-1j*sc.Sy[i] for i in range(n)]
    h = 0
    for i in range(n-1): # Hatano-Nelson XX chain, open boundaries
        h = h+0.5*(np.exp(g)*Sp[i]*Sm[i+1]+np.exp(-g)*Sm[i]*Sp[i+1])
    sc.set_hamiltonian(h)
    with pytest.raises(NotImplementedError,
                       match="submode='maxent' assumes a Hermitian"):
        sc.get_dynamical_correlator(submode="maxent", name=(Sp[0], Sm[0]),
                                    es=np.linspace(-0.1, 5.0, 100))
    assert not sc.computed_gs # refused before the NH-DMRG solve
