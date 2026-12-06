"""Static profiles and two-point values on itensor_version=3 in one NumPy
sweep of the state (v3sweep.py, through correlator.sweep_vevs), against
the per-term v3 vev it replaces (one AutoMPO and one contraction per
operator) on the same state, and against ED.

Every site type the sweep serves is here: spins 1/2 to 5/2, spinless
fermions (and the interleaved spinful chain built on them), the native
spinful sites and bosons, with and without a conserved sector, with the
Jordan-Wigner strings of fermion-odd pairs in both orders. The states are
complex, so a transposed or conjugated one-site matrix shows."""
from contextlib import contextmanager
from functools import lru_cache

import numpy as np
import pytest

from dmrgpy import (bosonchain, correlator, cppext, fermionchain,
                    parafermionchain, spinchain, v3sweep)

pytestmark = pytest.mark.skipif(not cppext.available(3),
                                reason="v3 extension not compiled")

TOL = 1e-12     # against the per-term v3 vev, on the same state
ED_TOL = 1e-9   # against ED: the convergence of the state, which the per-term
                # vev shares (1.3e-10 on the spins 1/2 to 5/2, 1e-11 or less
                # elsewhere)


@contextmanager
def per_term():
    old = correlator.ONE_SWEEP
    correlator.ONE_SWEEP = False
    try:
        yield
    finally:
        correlator.ONE_SWEEP = old


def _solve(chain, h, sector=None):
    chain.maxm = 400
    chain.nsweeps = 20
    chain.cutoff = 1e-14
    chain.set_hamiltonian(h)
    if sector:
        chain.set_conserved_sector(**sector)
    chain.gs_energy()
    return chain


def _all_pairs(n):
    return [(i, j) for i in range(n) for j in range(n)]


@lru_cache(maxsize=None)
def spins(kind):
    """XXZ with a Dzyaloshinskii-Moriya term and fields, so the state is
    complex and <Sy>, <S+> are not zero unless a sector is asked for."""
    labels = {"half": ["S=1/2"]*6, "sector": ["S=1/2"]*6,
              "higher": ["S=1/2", "S=1", "S=3/2", "S=2", "S=5/2"]}[kind]
    sc = spinchain.Spin_Chain(labels, itensor_version=3)
    n = sc.ns
    h = 0
    for i in range(n-1):
        h = h + sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
        h = h + 0.7*sc.Sz[i]*sc.Sz[i+1]
        h = h + 0.4*(sc.Sx[i]*sc.Sy[i+1] - sc.Sy[i]*sc.Sx[i+1])
    if kind == "sector":
        h = h + 0.2*sc.Sz[0] - 0.1*sc.Sz[3]
        return _solve(sc, h, sector=dict(Sz=0))
    h = h + 0.3*sc.Sx[0] + 0.2*sc.Sz[n-1] + 0.1*sc.Sy[2]
    return _solve(sc, h)


@lru_cache(maxsize=None)
def spinless(kind):
    fc = fermionchain.Fermionic_Chain(6, itensor_version=3)
    n = fc.ns
    h = 0
    for i in range(n-1):
        h = h + np.exp(0.7j)*fc.Cdag[i]*fc.C[i+1]
        if kind == "parity":
            h = h + 0.3*fc.C[i]*fc.C[i+1]
    h = h + h.get_dagger()
    h = h + sum(1.5*fc.N[i]*fc.N[i+1] for i in range(n-1))
    h = h + 0.2*fc.N[0] - 0.1*fc.N[4]
    return _solve(fc, h, sector=dict(Nf=3) if kind == "sector" else None)


@lru_cache(maxsize=None)
def spinful(kind):
    """Hubbard chain of 3 sites, interleaved on spinless sites or on the
    native spinful sites, with a spin-mixing term. Without it Sz is
    conserved too, and the v3 solve in an Nf sector stays in the Sz of
    its start (-1.635 for an exact -1.924 at Nf=3)."""
    cls = {"interleaved": fermionchain.Spinful_Fermionic_Chain,
           "native": fermionchain.Spinful_Fermionic_Chain_Native,
           "native-sector": fermionchain.Spinful_Fermionic_Chain_Native}[kind]
    fc = cls(3, itensor_version=3)
    h = 0
    for i in range(2):
        h = h + np.exp(0.3j)*(fc.Cdagup[i]*fc.Cup[i+1]
                              + fc.Cdagdn[i]*fc.Cdn[i+1])
    h = h + 0.2*fc.Cdagup[1]*fc.Cdn[1]  # spin mixing, Sz is not conserved
    h = h + h.get_dagger()
    h = h + 2.0*sum(fc.Nup[i]*fc.Ndn[i] for i in range(3))
    h = h + 0.3*fc.Nup[0] - 0.2*fc.Ndn[2]
    if kind == "native-sector":
        return _solve(fc, h, sector=dict(Nf=3))
    return _solve(fc, h)


@lru_cache(maxsize=None)
def bosons():
    bc = bosonchain.Bosonic_Chain(4, maxnb=[3]*4, itensor_version=3)
    n = bc.ns
    h = 0
    for i in range(n-1):
        h = h - np.exp(0.5j)*bc.Adag[i]*bc.A[i+1]
    h = h + 0.2*bc.A[2]  # no particle-number conservation
    h = h + h.get_dagger()
    h = h + sum(0.8*bc.N[i]*bc.N[i] - 0.9*bc.N[i] for i in range(n))
    return _solve(bc, h)


def _spin_ops(c, op, ladder=True):
    """ladder=False leaves out S+ and S-, which the pyitensor spin-3/2 and
    spin-5/2 sites do not define (the sweep then leaves them to the
    per-term route)."""
    n, ops = c.ns, []
    for name in ("Sx", "Sy", "Sz") + (("S+",) if ladder else ()):
        ops += [op(name, i) for i in range(n)]
    ops += [c.Sx[i]*c.Sz[i] for i in range(n)]  # a product on one site
    pairs = [("Sz", "Sz"), ("Sx", "Sy")]
    if ladder:
        pairs += [("S+", "S-"), ("S+", "S+")]
    for a, b in pairs:
        ops += [op(a, i)*op(b, j) for i, j in _all_pairs(n)]
    return ops


def _sector_spin_ops(c, op):
    n = c.ns
    ops = [op("Sz", i) for i in range(n)]
    for a, b in (("Sz", "Sz"), ("S+", "S-"), ("S-", "S+")):
        ops += [op(a, i)*op(b, j) for i, j in _all_pairs(n)]
    return ops


def _spinless_ops(c, op, parity=False):
    n = c.ns
    ops = [c.N[i] for i in range(n)] + [c.N[i]*c.N[i] for i in range(n)]
    ops += [c.Cdag[i]*c.C[i] for i in range(n)]
    pairs = [("Cdag", "C"), ("C", "Cdag"), ("N", "N")]
    if parity:
        pairs += [("C", "C"), ("Cdag", "Cdag")]
    for a, b in pairs:
        A, B = getattr(c, a), getattr(c, b)
        ops += [A[i]*B[j] for i, j in _all_pairs(n)]
    return ops


def _spinful_ops(c, op, sector=False, native=False):
    n = len(c.Nup)  # spinful sites; the interleaved chain has 2n
    ops = [c.Nup[i] for i in range(n)] + [c.Ndn[i] for i in range(n)]
    ops += [c.Nup[i]*c.Ndn[j] for i, j in _all_pairs(n)]
    ops += [c.Cdagup[i]*c.Cup[j] for i, j in _all_pairs(n)]
    ops += [c.Cdagdn[i]*c.Cdn[j] for i, j in _all_pairs(n)]
    if not sector:
        ops += [c.Sx[i] for i in range(n)] + [c.Sy[i] for i in range(n)]
        ops += [c.Cup[i]*c.Cdagdn[j] for i, j in _all_pairs(n)]
    if native:  # one-site products, on the native sites only
        ops += [(c.Cdagup[i]*c.Cdn[i])*(c.Cdagdn[j]*c.Cup[j])
                for i, j in _all_pairs(n) if i != j]
    return ops


def _boson_ops(c, op):
    n = c.ns
    ops = [c.N[i] for i in range(n)] + [c.A[i] for i in range(n)]
    ops += [c.N[i]*c.N[i] for i in range(n)]
    for a, b in (("A", "Adag"), ("Adag", "A"), ("A", "A"), ("N", "N")):
        A, B = getattr(c, a), getattr(c, b)
        ops += [A[i]*B[j] for i, j in _all_pairs(n)]
    return ops


CASES = {
    "spin-1/2": lambda: (spins("half"), _spin_ops),
    "spins-1/2-to-5/2": lambda: (spins("higher"),
                                 lambda c, op: _spin_ops(c, op, ladder=False)),
    "spin-sector": lambda: (spins("sector"), _sector_spin_ops),
    "spinless": lambda: (spinless("plain"), _spinless_ops),
    "spinless-parity": lambda: (spinless("parity"),
                                lambda c, op: _spinless_ops(c, op, parity=True)),
    "spinless-sector": lambda: (spinless("sector"), _spinless_ops),
    "interleaved": lambda: (spinful("interleaved"), _spinful_ops),
    "native": lambda: (spinful("native"),
                       lambda c, op: _spinful_ops(c, op, native=True)),
    "native-sector": lambda: (spinful("native-sector"),
                              lambda c, op: _spinful_ops(c, op, sector=True, native=True)),
    "bosons": lambda: (bosons(), _boson_ops),
}


def _case(name, ed=False):
    """The chain and its operators. With ed=True, S+ and S- are written
    Sx + iSy and Sx - iSy, the names the ED spin chain builds."""
    chain, build = CASES[name]()
    op = chain.get_operator
    if ed:
        def op(name, i):
            if name in ("S+", "S-"):
                s = 1 if name == "S+" else -1
                return chain.Sx[i] + s*1j*chain.Sy[i]
            return chain.get_operator(name, i)
    return chain, build(chain, op)


@pytest.mark.parametrize("case", list(CASES))
def test_sweep_is_the_per_term_v3_vev(case):
    chain, ops = _case(case)
    new = correlator.sweep_vevs(chain, ops)
    assert new is not None  # the sweep served every operator
    with per_term():
        assert correlator.sweep_vevs(chain, ops) is None
        old = np.array([chain.vev(o) for o in ops])
    assert np.max(np.abs(new - old)) < TOL


@pytest.mark.parametrize("case", list(CASES))
def test_sweep_is_ed(case):
    chain, ops = _case(case)
    new = correlator.sweep_vevs(chain, ops)
    _, ed_ops = _case(case, ed=True)
    ref = np.array([chain.vev(o, mode="ED") for o in ed_ops])
    assert np.max(np.abs(new - ref)) < ED_TOL


def test_the_values_are_not_trivial():
    """A transposed one-site matrix flips <Sy> and swaps <S+> and <S->,
    a product in the wrong order changes Sx Sz, and a lost string or
    sign changes the lower triangle of C C."""
    c = spins("half")
    n = c.ns
    sy = correlator.sweep_vevs(c, c.Sy)
    sp = correlator.sweep_vevs(c, [c.get_operator("S+", i) for i in range(n)])
    assert np.max(np.abs(sy)) > 1e-3
    assert np.max(np.abs(sp.imag)) > 1e-3
    sxsz = correlator.sweep_vevs(c, [c.Sx[i]*c.Sz[i] for i in range(n)])
    assert np.max(np.abs(sxsz.imag)) > 1e-3  # Sx Sz = -i Sy/2 on spin 1/2
    f = spinless("parity")
    cc = correlator.sweep_vevs(f, [f.C[i]*f.C[j] for i, j in _all_pairs(f.ns)])
    cc = cc.reshape(f.ns, f.ns)
    assert np.max(np.abs(cc)) > 1e-3
    assert np.max(np.abs(cc + cc.T)) < TOL  # C_i C_j = -C_j C_i


def test_callers_take_the_sweep(tmp_path, monkeypatch):
    """The public calls give the per-term answers, also on a state passed
    by wf= that is not normalized."""
    monkeypatch.chdir(tmp_path)  # get_magnetization writes a file
    c = spins("half")
    wf = c.get_gs()*2.0
    for call in (lambda: c.get_magnetization(),
                 lambda: c.get_magnetization(wf=wf),
                 lambda: correlator.get_correlator(
                     c, pairs=_all_pairs(c.ns), name="SS"),
                 lambda: c.get_correlator(pairs=[(0, 3), (4, 1)])):
        new = np.asarray(call())
        with per_term():
            old = np.asarray(call())
        assert np.max(np.abs(new - old)) < TOL


def test_an_operator_that_breaks_the_sector_still_raises():
    c = spins("sector")
    assert correlator.sweep_vevs(c, c.Sx) is None
    # <Sx> = <Sy> = 0 exactly in an Sz sector: the profile reads zeros
    # (2026-12-06 size benchmark), and a single vev(Sx) still refuses
    m = c.get_magnetization()
    assert np.all(m[0] == 0.0) and np.all(m[1] == 0.0)
    with pytest.raises(ValueError):
        c.vev(c.Sx[0])
    # S.S as a sum conserves Sz, so it takes the sweep in its ladder form
    ss = correlator.get_correlator(c, pairs=[(0, 1), (2, 5)], name="SS")
    with per_term():
        old = correlator.get_correlator(c, pairs=[(0, 1), (2, 5)], name="SS")
    assert np.max(np.abs(ss - old)) < TOL


def test_odd_profiles_and_mixed_pairs_keep_the_per_term_route():
    f = spinless("parity")
    assert correlator.sweep_vevs(f, f.C) is None
    assert correlator.sweep_vevs(f, [f.Cdag[0]*f.N[3]]) is None
    adapter = v3sweep.adapter(f)
    wf = f.get_gs().cpp_handle
    with pytest.raises(ValueError, match="odd"):
        adapter.sweep_measure(wf, ones=[("C", [0])])
    with pytest.raises(ValueError, match="mixes"):
        adapter.sweep_measure(wf, twos=[("Cdag", "N", [(0, 1)])])


def test_parafermions_keep_the_per_term_route():
    pc = parafermionchain.Parafermionic_Chain(4, Z=3, itensor_version=3)
    h = 0
    for i in range(pc.ns-1):
        h = h + pc.Sig[i]*pc.Sigd[i+1]
    h = h + h.get_dagger() + sum(pc.Tau[i] + pc.Taud[i] for i in range(pc.ns))
    pc.set_hamiltonian(h)
    pc.gs_energy()
    assert v3sweep.adapter(pc) is None
    assert correlator.sweep_vevs(pc, pc.N) is None


def test_a_name_the_site_type_lacks_keeps_the_per_term_route():
    """The pyitensor spin-3/2 site has no S+, so the sweep leaves it to
    the per-term vev, which raises as it did before (v3 has none either)."""
    c = spins("higher")
    sp = c.get_operator("S+", 2)
    assert correlator.sweep_vevs(c, [c.Sz[0], sp]) is None
    with pytest.raises(RuntimeError, match=r"S\+"):
        c.vev(sp)
