"""The excited-state check also warns on a state whose energy variance is
above EXCITED_VARIANCE_BOUND*S^2, S = groundstate.energy_scale, the ground
state included, naming maxm and nsweeps.

The ratio to the ground state of the same solve does not see a solve whose
bond dimension or sweeps are too few for every state alike: at maxm=10 in 4
sweeps the ratio is 0.3 to 45 and nothing warned (2026-12-06). The rows
below are var/S^2 of the three states of one get_excited_states(n=3,
purify=False) solve, measured on d22 on 2026-12-06 for the Heisenberg chain,
the t-V chain (hopping 1, V=1) and the XXZ chain (Jz=0.5) in a field 0.3,
v3 and "python", at 12 to 100 sites. Converged states (maxm=64 in 12
sweeps to 60 sites, maxm=128 in 10 sweeps) sit at 3e-11 S^2 and below, and
the short schedules at 9e-10 S^2 and above from 24 sites on.
"""

import warnings

import pytest

from dmrgpy import cppext, excited, spinchain


def _flagged(variances, scale):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        excited._warn_unconverged_excited_states(
            [-0.15*scale]*len(variances), variances, scale=scale,
            maxm=10, nsweeps=4)
    return [str(w.message) for w in caught]


# (label, S, var/S^2 of states 0, 1, 2): converged solves, every one silent
CONVERGED = [
    ("v3 heis 12 64:12", 33.0, [1.91e-14, 2.06e-14, 6.26e-14]),
    ("python tV 24 64:12", 92.0, [9.79e-14, 1.52e-13, 1.52e-13]),
    ("v3 heis 40 64:12", 117.0, [4.68e-13, 7.80e-13, 1.11e-12]),
    ("python xxz 40 64:12", 109.5, [3.15e-13, 2.69e-13, 5.03e-12]),
    ("python heis 60 64:12", 177.0, [3.25e-12, 2.72e-12, 2.21e-11]),
    ("python xxz 60 64:12", 165.5, [2.53e-12, 2.37e-12, 3.05e-11]),
    ("v3 tV 60 128:10", 236.0, [3.71e-14, 5.91e-14, 5.88e-14]),
    ("v3 heis 100 128:10", 297.0, [9.72e-14, 6.19e-13, 7.73e-14]),
]

# short schedules, where every state warns
SHORT = [
    ("v3 heis 12 4:2", 33.0, [2.01e-05, 1.20e-05, 1.52e-05]),
    ("python heis 12 10:4", 33.0, [6.18e-08, 3.17e-08, 1.79e-08]),
    ("python heis 24 20:6", 69.0, [9.35e-10, 8.65e-10, 1.19e-09]),
    ("v3 tV 40 10:4", 156.0, [5.96e-07, 3.55e-07, 3.68e-07]),
    ("python xxz 60 20:6", 165.5, [1.14e-08, 1.09e-08, 4.45e-08]),
    ("v3 heis 100 10:4", 297.0, [2.09e-07, 1.67e-07, 1.73e-07]),
    ("v3 xxz 100 20:6", 277.5, [1.51e-08, 1.52e-08, 3.75e-08]),
]

# bond dimensions too small for the size, where the states above the bound
# warn: maxm=64 at 100 sites, and the default maxm=30 in 15 sweeps
LIMITED = [
    ("python xxz 100 64:12", 277.5, [1.49e-11, 1.55e-11, 1.33e-10], [2]),
    ("python tV 24 30:15", 92.0, [5.17e-11, 3.72e-10, 3.72e-10], [1, 2]),
    ("v3 heis 100 30:15", 297.0, [2.50e-09, 1.81e-09, 1.08e-08], [0, 1, 2]),
]

# the rows each parametrized test runs; the bound test below reads them all
CONVERGED_KEPT = ["python xxz 60 64:12", "v3 heis 100 128:10"]
SHORT_KEPT = ["python heis 24 20:6"]


@pytest.mark.parametrize("label,S,r",
                         [c for c in CONVERGED if c[0] in CONVERGED_KEPT],
                         ids=CONVERGED_KEPT)
def test_converged_rows_do_not_warn(label, S, r):
    for s in (1e-3, 1.0, 1e3):
        assert _flagged([x*(S*s)**2 for x in r], S*s) == []


@pytest.mark.parametrize("label,S,r", [c for c in SHORT if c[0] in SHORT_KEPT],
                         ids=SHORT_KEPT)
def test_short_schedule_rows_warn_naming_maxm_and_nsweeps(label, S, r):
    for s in (1e-3, 1.0, 1e3):
        msgs = _flagged([x*(S*s)**2 for x in r], S*s)
        assert [int(m.split()[2]) for m in msgs] == [0, 1, 2]
        assert all("maxm (now 10)" in m and "nsweeps (now 4)" in m
                   for m in msgs)
        assert "ground state is not converged" in msgs[0]


@pytest.mark.parametrize("label,S,r,expected", LIMITED,
                         ids=[c[0] for c in LIMITED])
def test_a_bond_dimension_too_small_for_the_size_warns(label, S, r, expected):
    msgs = _flagged([x*S**2 for x in r], S)
    assert [int(m.split()[2]) for m in msgs] == expected


def test_the_bound_sits_between_the_converged_and_the_short_rows():
    top = max(max(r) for _, _, r in CONVERGED)
    bottom = min(min(r) for _, _, r in SHORT)
    c = excited.EXCITED_VARIANCE_BOUND
    assert 3*top < c < bottom/3


def _backend(version):
    marks = ()
    if version in (2, 3):
        marks = pytest.mark.skipif(not cppext.available(version),
            reason="needs the compiled itensor_version=%d extension" % version)
    ident = "v%d" % version if version in (2, 3) else str(version)
    return pytest.param(version, id=ident, marks=marks)


def _solve(version, maxm, nsweeps):
    n = 12
    sc = spinchain.Spin_Chain(["S=1/2"]*n, itensor_version=version)
    sc.set_hamiltonian(sum(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                           + sc.Sz[i]*sc.Sz[i+1] for i in range(n-1)))
    sc.maxm, sc.nsweeps = maxm, nsweeps
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        sc.get_excited_states(n=2, purify=False)
    return [str(w.message) for w in caught
            if str(w.message).startswith("excited_states: state")]


@pytest.mark.parametrize("version", [_backend("python"), _backend(3)])
def test_a_short_schedule_warns(version):
    # 12 sites at maxm=10 in 4 sweeps: 2e-8 to 2e-7 S^2, ratios of order 1
    msgs = _solve(version, 10, 4)
    assert msgs and all("maxm (now 10)" in m and "nsweeps (now 4)" in m
                        for m in msgs)


@pytest.mark.parametrize("version", [_backend(3)])
def test_a_converged_solve_does_not_warn(version):
    # 12 sites at maxm=64 in 12 sweeps: 2e-14 to 6e-14 S^2
    assert _solve(version, 64, 12) == []
