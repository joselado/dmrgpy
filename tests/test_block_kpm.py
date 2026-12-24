"""The KPM recursion on charge blocks (pyitensor/blockkpm.py) against ED and
against the dense recursion."""
import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain
from dmrgpy.pyitensor import blockkpm


def _spins(n=8, dm=0.0, sector=False):
    sc = spinchain.Spin_Chain(["1/2"]*n, itensor_version="python")
    h = sum(sc.SS(i, i + 1) for i in range(n - 1))
    h = h + sum(0.2*(-1)**i*sc.Sz[i] for i in range(n))
    if dm:
        h = h + sum(dm*(1 + 0.3*i)*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
                    for i in range(n - 1))
    sc.set_hamiltonian(h)
    if sector:
        sc.set_conserved_sector(Sz=0)
    return sc


def _hubbard(n=4):
    fc = fermionchain.Spinful_Fermionic_Chain_Native(n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        for c, cd in ((fc.Cup, fc.Cdagup), (fc.Cdn, fc.Cdagdn)):
            h = h - cd[i]*c[i+1] - cd[i+1]*c[i]
    fc.set_hamiltonian(h + sum(3*fc.Nup[i]*fc.Ndn[i] - 1.3*fc.Nup[i]
                               - 1.7*fc.Ndn[i] for i in range(n)))
    return fc


def _hop(sc): # a pair whose vectors differ by a phase i
    s = sc.Sx[2]*sc.Sy[3] - sc.Sy[2]*sc.Sx[3]
    return s, sc.Sz[3]


CASES = [
    (_spins, lambda c: (c.Sz[3], c.Sz[3])),
    (_spins, lambda c: (c.Sz[2], c.Sz[5])),
    (_spins, _hop),
    (lambda: _spins(dm=0.4), lambda c: (c.Sz[2], c.Sz[5])),
    (lambda: _spins(dm=0.4), lambda c: (c.Sx[2] - 1j*c.Sy[2],
                                        c.Sx[3] + 1j*c.Sy[3])),
    (lambda: _spins(sector=True), lambda c: (c.Sz[3], c.Sz[3])),
    (_hubbard, lambda c: (c.Cup[1], c.Cdagup[2])),
]


def _taken(monkeypatch, mode):
    taken = []
    moments = blockkpm.moments

    def spy(*args):
        out = moments(*args)
        taken.append(out is not None)
        return out
    monkeypatch.setattr(blockkpm, "ENABLED", mode)
    monkeypatch.setattr(blockkpm, "moments", spy)
    return taken


@pytest.mark.parametrize("make,ops", CASES, ids=[
    "local", "pair", "imaginary", "complex H", "ladder operators", "sector",
    "hubbard"])
def test_curve_against_ed(make, ops, monkeypatch):
    taken = _taken(monkeypatch, "always")
    c = make()
    c.maxm, c.nsweeps = 40, 14
    es = np.linspace(-0.5, 5, 120)
    ed = c.get_dynamical_correlator(mode="ED", submode="KPM", name=ops(c),
                                    es=es, delta=0.3)[1]
    y = c.get_dynamical_correlator(mode="DMRG", submode="KPM", name=ops(c),
                                   es=es, delta=0.3)[1]
    assert taken == [True]
    assert np.max(np.abs(y - ed)) < 5e-3*np.max(np.abs(ed))


def test_an_operator_that_mixes_charges_stays_dense(monkeypatch):
    taken = _taken(monkeypatch, "always")
    c = _spins()
    c.get_dynamical_correlator(mode="DMRG", submode="KPM",
                               name=(c.Sx[3], c.Sx[3]), delta=0.5)
    assert taken == [False]


def test_truncated_recursion_is_as_good_as_the_dense_one(monkeypatch):
    """14 sites at a small bond dimension: the distance to a recursion at a
    large one, for the two routes."""
    es = np.linspace(-0.5, 5, 120)
    c = _spins(14)
    c.maxm, c.nsweeps = 64, 14
    c.get_gs()

    def curve(mode, kpmmaxm):
        monkeypatch.setattr(blockkpm, "ENABLED", mode)
        c.kpmmaxm = kpmmaxm
        return c.get_dynamical_correlator(
            mode="DMRG", submode="KPM", name=(c.Sz[7], c.Sz[7]), es=es,
            delta=0.2)[1]
    ref = curve(False, 128)
    block, dense = (np.max(np.abs(curve(m, 24) - ref)) for m in ("always", False))
    assert dense > 1e-5*np.max(np.abs(ref)) # it does truncate
    assert block < 2*dense


@pytest.mark.parametrize("accelerate", [True, False])
def test_an_operator_that_is_zero_in_the_sector(accelerate, monkeypatch):
    """X = N_2 N_3 with one particle: X|gs> = 0 has no charge block, and
    T_k(0) = 1, 0, -1, 0, ..."""
    monkeypatch.setattr(blockkpm, "ENABLED", "always")
    n = 6
    f = fermionchain.Fermionic_Chain(n, itensor_version="python")
    h = 0
    for i in range(n - 1):
        h = h - f.Cdag[i]*f.C[i + 1] - f.Cdag[i + 1]*f.C[i]
    f.set_hamiltonian(h + sum(0.1*i*f.N[i] for i in range(n)))
    f.set_conserved_sector(Nf=1)
    f.kpm_accelerate = accelerate
    mus = np.array(f.get_distribution_moments(
        X=f.N[2]*f.N[3], scale=1.0, delta=0.2)[0])
    exact = np.cos(np.pi/2*np.arange(len(mus)))
    assert mus == pytest.approx(exact, abs=1e-9)
