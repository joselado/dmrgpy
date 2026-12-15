"""The v3 session's apply_charged_terms: B|0> for an operator B that
changes the conserved charge, on a chain that holds a sector (QN-carrying
site indices, where AutoMPO cannot build B), and on a chain without one.

The reference is dense ED on the full space: the sector ground state is
the lowest eigenvector of H restricted to the sector and embedded back,
and B|0> is the dense matrix of B times it. Every check compares a norm
or an overlap of applied states, which do not depend on the phase of the
ground state."""
import numpy as np
import pytest

from dmrgpy import cppext, fermionchain, spinchain
from dmrgpy.multioperator import MO2matrix, obj2MO
from dmrgpy.operatornames import name2MO
from dmrgpy.pyitensor.sector import combine_terms, expand_xy_terms
from dmrgpy.pyitensor.sites import SiteX

pytestmark = pytest.mark.skipif(not cppext.available(3),
                                reason="v3 extension not compiled")

TOL = 1e-6
MAXM, CUTOFF = 64, 1e-14


def normalized_terms(chain, op):
    """The term list the Python caller hands over: Sx/Sy written as S+/S-
    and equal strings combined."""
    sites = SiteX(list(chain.sites))
    return combine_terms(expand_xy_terms(sites, obj2MO(op).to_terms()))


def apply(chain, op, wf):
    return chain._session.apply_charged_terms(
        normalized_terms(chain, op), wf.cpp_handle, MAXM, CUTOFF)


def overlap(chain, a, b):
    """<a|b> of two session handles."""
    return complex(chain._session.overlap(a, b))


def ed_sector_state(chain, h, charges):
    """Lowest eigenvector of h restricted to the sector, embedded in the
    full ED space. `charges` is a list of (diagonal operator, target)."""
    ed = chain.get_ED_obj()
    H = np.array(MO2matrix(h, ed).todense())
    sel = np.ones(H.shape[0], dtype=bool)
    for q, target in charges:
        Q = np.array(MO2matrix(q, ed).todense())
        sel &= np.abs(np.diag(Q).real - target) < 1e-9
    e, v = np.linalg.eigh(H[np.ix_(sel, sel)])
    assert e[1] - e[0] > 1e-3  # a unique sector ground state
    psi = np.zeros(H.shape[0], dtype=complex)
    psi[sel] = v[:, 0]
    return psi


def ed_apply(chain, op, psi):
    return np.array(MO2matrix(obj2MO(op), chain.get_ED_obj()).todense()) @ psi


def solve(chain, h, **sector):
    chain.maxm, chain.nsweeps = MAXM, 30
    chain.set_hamiltonian(h)
    if sector:
        chain.set_conserved_sector(**sector)
    chain.gs_energy()
    return chain.get_gs()


def tV_chain(n, v=2.0):
    fc = fermionchain.Fermionic_Chain(n, itensor_version=3)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i] * fc.C[i + 1] + fc.Cdag[i + 1] * fc.C[i]
        h = h + v * fc.N[i] * fc.N[i + 1]
    h = h + 0.3 * fc.N[0]  # breaks the reflection of the open chain
    return fc, h


def test_cdag_in_a_particle_sector_matches_ed():
    """t-V chain of 8 sites at Nf=3: <C_j Cdag_j> = 1-<n_j> and the
    two-point <C_i Cdag_j> from the overlap of two applied states."""
    n, nf = 8, 3
    fc, h = tV_chain(n)
    gs = solve(fc, h, Nf=nf)
    psi = ed_sector_state(fc, h, [(sum(fc.N), nf)])
    sites = [0, 3, 4, 7]
    mps = {j: apply(fc, fc.Cdag[j], gs) for j in sites}
    vec = {j: ed_apply(fc, fc.Cdag[j], psi) for j in sites}
    for j in sites:
        nj = np.vdot(psi, ed_apply(fc, fc.N[j], psi)).real
        assert overlap(fc, mps[j], mps[j]).real == pytest.approx(1 - nj, abs=TOL)
    for i in sites:
        for j in sites:
            if i == j:
                continue
            ref = np.vdot(vec[i], vec[j])
            assert abs(overlap(fc, mps[i], mps[j]) - ref) < TOL


def test_cdag_at_one_momentum_matches_ed():
    """One operator of several terms, sum_j exp(ikj) Cdag_j."""
    n, nf, k = 8, 3, 0.7
    fc, h = tV_chain(n)
    gs = solve(fc, h, Nf=nf)
    psi = ed_sector_state(fc, h, [(sum(fc.N), nf)])
    ck = sum(np.exp(1j * k * j) * fc.Cdag[j] for j in range(n))
    got = apply(fc, ck, gs)
    ref = ed_apply(fc, ck, psi)
    assert overlap(fc, got, got).real == pytest.approx(np.vdot(ref, ref).real, abs=TOL)
    # and against a single-site piece, which fixes the relative phases
    c3 = apply(fc, fc.Cdag[3], gs)
    ref3 = ed_apply(fc, fc.Cdag[3], psi)
    assert abs(overlap(fc, c3, got) - np.vdot(ref3, ref)) < TOL


def xxz_chain(n, delta=0.6, b=0.4):
    sc = spinchain.Spin_Chain([2] * n, itensor_version=3)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1]
        h = h + delta * sc.Sz[i] * sc.Sz[i + 1]
    h = h + b * sum(sc.Sz) + 0.2 * sc.Sz[0]
    return sc, h


def test_spin_raising_in_an_sz_sector_matches_ed():
    """XXZ chain in a field at Sz=0: S+_j, the +2 piece of Sx_j, and a
    same-site product, whose factors act rightmost first."""
    n = 8
    sc, h = xxz_chain(n)
    gs = solve(sc, h, Sz=0)
    psi = ed_sector_state(sc, h, [(sum(sc.Sz), 0.0)])
    Sp = name2MO("Sp", sc)
    for j in (0, 4):
        sp = apply(sc, Sp[j], gs)
        ref = ed_apply(sc, Sp[j], psi)
        assert overlap(sc, sp, sp).real == pytest.approx(np.vdot(ref, ref).real, abs=TOL)
        # the +2 part of Sx_j = (S+ + S-)/2, as the caller splits it
        half = [(c, f) for c, f in normalized_terms(sc, sc.Sx[j])
                if f[0][0] == "S+"]
        got = sc._session.apply_charged_terms(half, gs.cpp_handle, MAXM, CUTOFF)
        assert overlap(sc, got, got).real == pytest.approx(
            0.25 * np.vdot(ref, ref).real, abs=TOL)
        # Sz_j S+_j: S+ acts first, so <S+0|Sz S+ 0> = +1/2 ||S+ 0||^2
        term = [(1.0 + 0j, [("Sz", j + 1), ("S+", j + 1)])]
        zs = sc._session.apply_charged_terms(term, gs.cpp_handle, MAXM, CUTOFF)
        refzs = ed_apply(sc, sc.Sz[j] * Sp[j], psi)
        assert abs(overlap(sc, sp, zs) - np.vdot(ref, refzs)) < TOL


def test_without_a_sector_it_is_the_dense_apply():
    """No sector: the same route on dense sites, against ED."""
    n = 8
    sc, h = xxz_chain(n)
    gs = solve(sc, h)
    ed = sc.get_ED_obj()
    H = np.array(MO2matrix(h, ed).todense())
    psi = np.linalg.eigh(H)[1][:, 0]
    Sp = name2MO("Sp", sc)
    op = sum(np.exp(0.4j * j) * Sp[j] for j in range(n)) + sc.Sz[2] * Sp[2]
    got = apply(sc, op, gs)
    ref = ed_apply(sc, op, psi)
    assert overlap(sc, got, got).real == pytest.approx(np.vdot(ref, ref).real, abs=TOL)


def test_cdag_up_on_the_native_spinful_chain_matches_ed():
    """Native Hubbard chain at Nf=4, Sz=0 on 5 sites: Cdag_up and
    Cdag_dn (whose own site carries Fup next to Adagdn)."""
    n = 5
    hc = fermionchain.Spinful_Fermionic_Chain_Native(n, itensor_version=3)
    h = 0
    for i in range(n - 1):
        for c, cdag in [(hc.Cup, hc.Cdagup), (hc.Cdn, hc.Cdagdn)]:
            h = h + cdag[i] * c[i + 1] + cdag[i + 1] * c[i]
    h = h + sum(3.0 * hc.Nup[i] * hc.Ndn[i] for i in range(n))
    h = h + 0.3 * (hc.Nup[0] + hc.Ndn[0])
    gs = solve(hc, h, Nf=4, Sz=0)
    psi = ed_sector_state(hc, h, [(sum(hc.Nup) + sum(hc.Ndn), 4),
                                  (sum(hc.Nup) - sum(hc.Ndn), 0)])
    for op in (hc.Cdagup[2], hc.Cdagdn[2], hc.Cdagup[0] + 0.5 * hc.Cdagup[4]):
        got = apply(hc, op, gs)
        ref = ed_apply(hc, op, psi)
        assert overlap(hc, got, got).real == pytest.approx(np.vdot(ref, ref).real, abs=TOL)
