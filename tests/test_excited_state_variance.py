"""The energy variance get_excited_states reads for each state, to warn on a
state that is not an eigenstate, is the variance of that state.

Chain::excited_states (v2, v3, "python") applied H to the state truncated
to maxm, which keeps E|psi> and cuts the residual (H-E)|psi>, the quantity
measured: on 12 to 30 sites, Heisenberg and t-V, it read 2e-3 to 4e-2 of
the variance (2026-12-06). The anchor here is <H^2>-<H>^2 with H^2 as an
exact MPO, which is accurate far above its roundoff floor, as for these
states solved at maxm=6 in two sweeps.
"""

import numpy as np
import pytest

from dmrgpy import cppext, excited, spinchain


def _backend(version):
    marks = ()
    if version in (2, 3):
        marks = pytest.mark.skipif(not cppext.available(version),
            reason="needs the compiled itensor_version=%d extension" % version)
    ident = "v%d" % version if version in (2, 3) else str(version)
    return pytest.param(version, id=ident, marks=marks)


N = 12


def _chain(version):
    sc = spinchain.Spin_Chain(["S=1/2"]*N, itensor_version=version)
    h = sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + sc.Sz[i]*sc.Sz[i+1]
            for i in range(N-1))
    sc.set_hamiltonian(h)
    sc.maxm, sc.nsweeps = 6, 2
    return sc, h


def _anchor(sc, h, wf):
    e = sc.vev(h, wf=wf).real
    return abs(sc.vev(h*h, wf=wf).real - e*e)


def _captured(monkeypatch):
    seen = []
    real = excited._warn_unconverged_excited_states
    def spy(energies, fluctuations, **kwargs):
        seen.append(list(fluctuations))
        return real(energies, fluctuations, **kwargs)
    monkeypatch.setattr(excited, "_warn_unconverged_excited_states", spy)
    return seen


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("version", [_backend("python"), _backend(3),
                                     _backend(2)])
def test_excited_state_variance_is_the_variance_of_the_state(version,
                                                             monkeypatch):
    sc, h = _chain(version)
    seen = _captured(monkeypatch)
    es, wfs = sc.get_excited_states(n=2, purify=False)
    assert len(seen) == 1 and len(seen[0]) == len(wfs) == 2
    for f, wf in zip(seen[0], wfs):
        true = _anchor(sc, h, wf)
        assert true > 1e-5   # far above the roundoff floor of the anchor
        assert f == pytest.approx(true, rel=1e-6)


@pytest.mark.filterwarnings("ignore")
def test_state_averaged_variance_is_the_variance_of_the_state(monkeypatch):
    sc, h = _chain("python")
    seen = _captured(monkeypatch)
    es, wfs = sc.get_excited_states(n=2, method="state_averaged")
    assert len(seen) == 1 and len(seen[0]) == 2
    for f, wf in zip(seen[0], wfs):
        true = _anchor(sc, h, wf)
        assert true > 1e-5
        assert f == pytest.approx(true, rel=1e-6)


@pytest.mark.filterwarnings("ignore")
@pytest.mark.skipif(not cppext.available(3),
                    reason="needs the compiled itensor_version=3 extension")
def test_variance_with_a_hamiltonian_set_as_an_mpo(monkeypatch):
    # vev.energy_variance takes no StaticOperator, so this has its own route
    sc, h = _chain(3)
    sc.set_hamiltonian(sc.toMPO(h))
    sc.maxm, sc.nsweeps = 6, 2
    seen = _captured(monkeypatch)
    es, wfs = sc.get_excited_states(n=2, purify=False)
    assert len(seen) == 1 and len(seen[0]) == 2
    for f, wf in zip(seen[0], wfs):
        true = _anchor(sc, h, wf)
        assert true > 1e-5
        assert f == pytest.approx(true, rel=1e-6)


@pytest.mark.filterwarnings("ignore")
@pytest.mark.parametrize("version", [_backend("python"), _backend(3)])
def test_variance_in_a_conserved_sector(version, monkeypatch):
    sc, h = _chain(version)
    sc.set_conserved_sector(Sz=0)
    seen = _captured(monkeypatch)
    es, wfs = sc.get_excited_states(n=2, purify=False)
    assert len(seen) == 1 and len(seen[0]) == 2
    for f, wf in zip(seen[0], wfs):
        true = _anchor(sc, h, wf)
        assert true > 1e-5
        assert f == pytest.approx(true, rel=1e-6)


def _flagged(energies, variances, scale):
    import warnings
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        excited._warn_unconverged_excited_states(energies, variances,
                                                 scale=scale)
    return sorted(int(str(w.message).split()[2]) for w in caught)


# var/S^2 of the states of two solves on v3 (2026-12-06): XXZ in a field on
# 12 sites at maxm=48 and 10 sweeps, five states, where states 2 and 3 mixed
# two levels and the ground state is exact to roundoff, and Heisenberg on 40
# sites at maxm=64 and 12 sweeps, three states, every one converged. The
# same Heisenberg solve at maxm=48 and 10 sweeps reaches 1.3e-10 S^2, above
# the bound of excited.EXCITED_VARIANCE_BOUND, and warns.
MIXED = (31.1, [4.7e-14, 2.3e-14, 1.6e-9, 2.9e-10, 5.9e-14])
CONVERGED = (117.0, [4.7e-13, 7.8e-13, 1.1e-12])


@pytest.mark.parametrize("s", [1e-3, 1.0, 1e3])
def test_the_excited_state_check_does_not_depend_on_the_scale_of_h(s):
    for (S, v), expected in ((MIXED, [2, 3]), (CONVERGED, [])):
        energies = [-0.15*S*s]*len(v)
        variances = [x*(S*s)**2 for x in v]
        assert _flagged(energies, variances, S*s) == expected
