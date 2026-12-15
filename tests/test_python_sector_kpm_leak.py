"""KPM of itensor_version="python" in a conserved sector, and the charged
apply that the cross-sector KPM builds on (docs/kpm_cross_sector_plan.md).

The "python" recursion runs on dense storage with a charge grading, and
every truncation of a Chebyshev vector puts weight into other sectors.
With a chemical potential those sectors lie outside the Chebyshev window,
and the weight grows as T_k does outside [-1,1], until the moment bound
raised. Every Chebyshev vector is now projected on its sector
(Chain._kpm_project), so H + mu*N, a constant inside the sector, gives the
curve of H. The charged apply (Chain.apply_charged_terms) maps the ground
state of Nf to Nf+1, and the recursion then runs in that sector."""

import numpy as np
import pytest

from dmrgpy import fermionchain
from dmrgpy.pyitensor import sector as sectortk
from dmrgpy.pyitensor.mpsalgebra import inner


def _tv_chain(n, mu, nf, version="python"):
    """Open t-V chain of spinless fermions, hopping 1 and V = 1, plus mu*N,
    in the sector Nf = nf."""
    fc = fermionchain.Fermionic_Chain(n, itensor_version=version)
    h = 0
    for i in range(n - 1):
        h = h + fc.Cdag[i]*fc.C[i + 1] + fc.Cdag[i + 1]*fc.C[i] \
            + fc.N[i]*fc.N[i + 1]
    h = h + mu*sum(fc.N)
    fc.set_hamiltonian(h)
    fc.set_conserved_sector(Nf=nf)
    fc.maxm = 30
    return fc, h


def test_a_chemical_potential_does_not_move_a_sector_kpm_curve():
    """8 sites at Nf=3, the pair (N_1, N_5): mu = 12 gives the mu = 0
    curve, and both agree with ED in the same sector. Without the
    projection mu = 12 raised "KPM moments diverging"."""
    n, nf = 8, 3
    es = np.linspace(-0.5, 6.0, 80)
    curves = []
    for mu in (0.0, 12.0):
        fc, _ = _tv_chain(n, mu, nf)
        fc.kpmmaxm = 16 # the full bond dimension at 8 sites
        _, y = fc.get_dynamical_correlator(name=(fc.N[1], fc.N[5]), es=es,
                                           delta=0.2)
        curves.append(y)
    fc, _ = _tv_chain(n, 0.0, nf)
    _, yed = fc.get_dynamical_correlator(name=(fc.N[1], fc.N[5]), es=es,
                                         delta=0.2, mode="ED")
    peak = np.max(np.abs(yed))
    assert np.max(np.abs(curves[1] - curves[0])) < 1e-6*peak
    for y in curves:
        assert np.max(np.abs(y - yed)) < 1e-3*peak


def _ed_reference(fc, h, nf):
    """The ground state of the sector Nf = nf in the full space of a chain
    with no sector, and the matrices of the operators, from the same ED
    object, so that one basis and one sign convention hold for all."""
    ed = fc.get_ED_obj()
    H = ed.MO2matrix(h).toarray()
    N = np.real(np.diag(ed.MO2matrix(sum(fc.N)).toarray()))
    assert np.allclose(ed.MO2matrix(sum(fc.N)).toarray(), np.diag(N))
    block = np.nonzero(np.abs(N - nf) < 1e-9)[0]
    _, vecs = np.linalg.eigh(H[np.ix_(block, block)])
    gs = np.zeros(len(N), dtype=complex)
    gs[block] = vecs[:, 0]
    return ed, H, N, gs


def test_a_charged_apply_and_its_recursion_agree_with_ed():
    """Cdag_j on the ground state of Nf = 3 at 8 sites, to Nf = 4: the
    overlaps <Cdag_i 0|Cdag_j 0> = <C_i Cdag_j> (the sum rule 1 - <n_j> on
    the diagonal) against ED, and the Chebyshev moments of H + mu*N in the
    target sector, with mu = 12 placing Nf = 3 and 5 far outside the
    window, against the recursion on the ED vectors."""
    n, nf, mu = 8, 3, 12.0
    fc, _ = _tv_chain(n, mu, nf)
    fc.gs_energy()
    s = fc._session
    target = [("Nf", nf + 1)]
    sites = [1, 4, 6]
    out = {}
    for j in sites:
        terms = sectortk.combine_terms(
            sectortk.expand_xy_terms(s.sites, fc.Cdag[j].to_terms()))
        out[j] = s.apply_charged_terms(terms, s.wf0, 64, 1e-14, target)
    ref, h0 = _tv_chain(n, mu, nf)
    ref.set_conserved_sector() # the full space, for the ED reference
    ed, H, N, gs = _ed_reference(ref, h0, nf)
    cd = {j: ed.MO2matrix(ref.Cdag[j]).toarray() @ gs for j in sites}
    for i in sites:
        for j in sites:
            assert complex(inner(out[i], out[j])) == pytest.approx(
                complex(np.vdot(cd[i], cd[j])), abs=1e-8)
    # the moments of X = scale*(H - centre) in the sector Nf+1
    block = np.nonzero(np.abs(N - (nf + 1)) < 1e-9)[0]
    lev = np.linalg.eigvalsh(H[np.ix_(block, block)])
    centre, scale = 0.5*(lev[0] + lev[-1]), 1.0/(0.7*(lev[-1] - lev[0]))
    x = (h0 - centre)*scale
    X = scale*(H - centre*np.eye(len(N)))
    nmom = 120
    for i, j, accelerate in [(1, 6, False), (4, 4, True)]:
        mus = s.general_kpm(x.to_terms(), out[j], out[i], 64, accelerate,
                            nmom, 1e-14, sector=target)
        mus = mus[:nmom + 2]
        a0, a1 = cd[j], X @ cd[j]
        exact = [np.vdot(cd[i], a0), np.vdot(cd[i], a1)]
        for _ in range(nmom):
            a0, a1 = a1, 2*X @ a1 - a0
            exact.append(np.vdot(cd[i], a1))
        assert np.max(np.abs(np.array(mus) - np.array(exact))) < 1e-8
