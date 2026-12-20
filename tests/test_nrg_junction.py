"""Tests of the Josephson junction by the exact NRG (nrgpairing:
junction_poles, junction_spectrum, josephson_current): a fermion cluster
whose orbitals couple to two or three superconducting leads, each with
its own gap and phase, on Route B with a complex pairing
Delta_c f^dag_up f^dag_dn + h.c. on the sites of lead c. The references
are the dense diagonalization of the physical model with the complex
pairings written out, in blocks of the fermion parity and 2Sz, which
shares neither the labels nor the order of the sites of the iteration;
the Bogoliubov-de Gennes (BdG) diagonalization of a free level on the
same Wilson chains; and the gauge identities of the phases. The current
of a lead is checked as dF/dphi of the exact free energy, its
definition."""

import numpy as np
import pytest
import scipy.sparse as sp

from dmrgpy import nrgpairing, nrgspectral
from test_impurity_cluster_nrg import cluster_h, modes
from test_impurity_cluster_nrg_two_bath import sparse_modes

pytestmark = [
    pytest.mark.filterwarnings(
        "ignore::dmrgpy.capabilities.ExperimentalWarning"),
    # a dropped imaginary part is an error here, not a warning
    pytest.mark.filterwarnings("error::numpy.exceptions.ComplexWarning")]

ZS = np.linspace(-1.0, 1.0, 401) + 0.01j

LEVEL = dict(e=[-0.2], hop={}, U=[0.5]) # away from eps_d = -U/2
DIMER = dict(e=[0.1, -0.05], hop={(0, 1): 0.3}, U=[1.0, 0.7])


def resolvent(w, W, zs=ZS):
    return np.array([np.sum(W/(z - w)) for z in zs])


def junction_shell(model, vs, tips):
    """The cluster shell with the labels (Q mod 2, 2Sz), lead c on the
    orbital sum_i vs[c][i] c_i."""
    no = len(model["e"])
    c = modes(2*no)
    H = cluster_h(c[0::2], c[1::2], **model)
    kw = {"v%d" % (k + 1): v for k, v in enumerate(vs) if k}
    E, F, ops = nrgspectral.dense_cluster_blocks(H, c[0::2], c[1::2],
                                                 v=vs[0], tips=tips, **kw)
    return nrgspectral.fermion_impurity_shell(E, F, ops, parity=True)


def physical_ed(model, vs, chains, tDs, Deltas, tip, T, tol=1e-9):
    """Poles of a^dag_up of the tip orbital and the ground energy of the
    cluster with lead c, the Wilson chain chains[c] = (eps, t) with the
    pairing Deltas[c] (f^dag_up f^dag_dn) + h.c. on every site, hopping
    tDs[c] from sum_i vs[c][i] c_i onto its first site; the modes are the
    cluster, then each chain in turn, diagonalized in blocks of the
    fermion parity and 2Sz."""
    no = len(model["e"])
    nm = 2*no + sum(2*len(eps) for eps, t in chains)
    c = sparse_modes(nm)
    cu, cd = c[0:2*no:2], c[1:2*no:2]
    H = cluster_h(cu, cd, **model).astype(complex)
    off = 2*no
    for (eps, t), v, tD, Dl in zip(chains, vs, tDs, Deltas):
        fu, fd = c[off:off+2*len(eps):2], c[off+1:off+2*len(eps):2]
        off += 2*len(eps)
        for cc, ff in ((cu, fu), (cd, fd)):
            d = sum(v[i]*cc[i] for i in range(no))
            h = d.T @ ff[0]
            H = H + tD*(h + h.T)
            for k in range(len(eps)):
                H = H + eps[k]*(ff[k].T @ ff[k])
            for k in range(len(eps) - 1):
                h = ff[k].T @ ff[k+1]
                H = H + t[k]*(h + h.T)
        for k in range(len(eps)):
            pair = fu[k].T @ fd[k].T # f^dag_up f^dag_dn
            H = H + Dl*pair + np.conj(Dl)*pair.T
    H = sp.csr_matrix(H)
    x = np.arange(2**nm)
    bits = (x[:, None] >> np.arange(nm)[::-1][None, :]) & 1
    nup, ndn = bits[:, 0::2].sum(1), bits[:, 1::2].sum(1)
    idx = {}
    for k, lab in enumerate(zip(((nup + ndn) % 2).tolist(),
                                (nup - ndn).tolist())):
        idx.setdefault(lab, []).append(k)
    idx = {lab: np.array(v) for lab, v in idx.items()}
    E, V = {}, {}
    for lab, ix in idx.items():
        E[lab], V[lab] = np.linalg.eigh(H[ix][:, ix].toarray())
    e0 = min(e[0] for e in E.values())
    p = {lab: (np.exp(-(e - e0)/T) if T > 0 else (e - e0 <= tol)*1.0)
         for lab, e in E.items()}
    Z = sum(np.sum(q) for q in p.values())
    F = e0 - T*np.log(Z) if T > 0 else e0
    if tip is None:
        return F
    A = sum(tip[i]*cu[i] for i in range(no)).T.tocsr() # a^dag_up
    ws, Ws = [], []
    for lab, ix in idx.items():
        up = ((lab[0] + 1) % 2, lab[1] + 1)
        if up not in idx:
            continue
        M = V[up].conj().T @ (A[idx[up]][:, ix] @ V[lab])
        ws.append((E[up][:, None] - E[lab][None, :]).ravel())
        Ws.append((np.abs(M)**2*(p[up][:, None] + p[lab][None, :])
                   / Z).ravel())
    return np.concatenate(ws), np.concatenate(Ws), F


PHASES = (0.1*np.exp(0.3j), 0.07*np.exp(-1.1j)) # two gaps, two phases
GAMMA = (0.05, 0.03)


@pytest.mark.parametrize("su2", [False, "auto"], ids=["abelian", "auto"])
@pytest.mark.parametrize("model,vs,tips,Deltas,L,T,step", [
    # a level off its symmetric point between two leads; with two sites
    # per lead, the site A1 hops to A0 across B0, with its pairing, in the
    # interleaved step (the default) and in the pair step
    pytest.param(LEVEL, [[1.0], [1.0]], {"d": 0}, PHASES, 2, 0.0, None,
                 id="level-T0"),
    pytest.param(LEVEL, [[1.0], [1.0]], {"d": 0}, (0.1, 0.1*np.exp(0.7j)),
                 2, 0.03, None, id="level-T"),
    pytest.param(LEVEL, [[1.0], [1.0]], {"d": 0}, PHASES, 2, 0.0, "pair",
                 id="level-pair-T0"),
    pytest.param(LEVEL, [[1.0], [1.0]], {"d": 0}, (0.1, 0.1*np.exp(0.7j)),
                 2, 0.03, "pair", id="level-pair-T"),
    # a Hubbard dimer with each orbital on its own superconductor
    pytest.param(DIMER, [[1.0, 0.0], [0.0, 1.0]], {"o0": 0, "o1": 1},
                 PHASES, 1, 0.0, None, id="dimer-T0"),
    pytest.param(DIMER, [[1.0, 0.0], [0.0, 1.0]], {"o0": 0, "o1": 1},
                 (0.1, 0.1*np.exp(0.7j)), 1, 0.03, None, id="dimer-T"),
    # three leads on the level (the start shell of the cluster and the
    # first site of each lead, a third channel)
    pytest.param(LEVEL, [[1.0], [1.0], [1.0]], {"d": 0},
                 PHASES + (0.05*np.exp(2.0j),), 1, 0.02, None,
                 id="level3-T"),
    # three leads with chains of 2, 2 and 1 sites, so that the iteration
    # adds sites and carries the last site of the third chain (full suite)
    pytest.param(LEVEL, [[1.0], [1.0], [1.0]], {"d": 0},
                 PHASES + (0.05*np.exp(2.0j),), (2, 2, 1), 0.02, None,
                 id="level3b-T"),
    # the same with two sites per lead (full suite, 30 to 70 s each)
    pytest.param(DIMER, [[1.0, 0.0], [0.0, 1.0]], {"o0": 0, "o1": 1},
                 PHASES, 2, 0.0, None, id="dimer2-T0"),
    pytest.param(DIMER, [[1.0, 0.0], [0.0, 1.0]], {"o0": 0, "o1": 1},
                 (0.1, 0.1*np.exp(0.7j)), 2, 0.03, None, id="dimer2-T")])
def test_untruncated_junction_equals_physical_ed(model, vs, tips, Deltas,
                                                 L, T, step, su2):
    """With no truncation on L sites per lead, the spectrum of every tip,
    the ground energy and the current of every lead (dF/dphi_c of the
    exact free energy, by a central difference of step 1e-4) are those of
    the dense physical H with the complex pairings, on both routes
    (measured 3e-14 to 2e-13 of the resolvent, 1e-15 to 3e-15 in the
    energy, and the current to the error of the difference)."""
    Gamma = (GAMMA + (0.04,))[:len(vs)]
    st = junction_shell(model, vs, tips)
    for name, w in tips.items():
        tip = np.eye(len(model["e"]))[w]
        om, wt, info = nrgpairing.junction_poles(
            st, Deltas, Gamma, tip=name, n=L, D=1.0, keep=None, T=T,
            su2=su2, step=step, stop_gap=1e-9, check=False)
        chains, tDs = info["chains"], info["leads"]["tD"]
        w_ed, W_ed, F = physical_ed(model, vs, chains, tDs, Deltas, tip, T)
        ref = resolvent(w_ed, W_ed)
        assert np.max(np.abs(resolvent(om, wt) - ref)) < 1e-10*np.max(
            np.abs(ref))
        if T == 0.0:
            assert info["E_gs"] == pytest.approx(F, abs=1e-12)
        assert np.sum(wt) == pytest.approx(1.0, abs=1e-12)
    # the current of every lead: dF/dphi_c of the exact free energy
    for c in range(len(vs)):
        F = []
        for h in (-1e-4, 1e-4):
            D2 = np.array(Deltas, dtype=complex)
            D2[c] *= np.exp(1j*h)
            F.append(physical_ed(model, vs, chains, tDs, D2, None, T))
        dF = (F[1] - F[0])/2e-4
        assert info["current"][c] == pytest.approx(dF, abs=1e-7)
    assert abs(np.sum(info["current"])) < 1e-12


def resolvents_agree(r1, r2, tol):
    a, b = resolvent(*r1), resolvent(*r2)
    return np.max(np.abs(a - b)) <= tol*np.max(np.abs(b))


@pytest.mark.parametrize("T", [0.0, 0.02])
def test_the_phase_enters_through_its_differences_only(T):
    """On a truncated run (the dimer with one orbital on each lead, five
    sites per lead, keep 60) the gauge identities of the phases hold to
    rounding: a phase common to both leads is the real run, a difference
    of pi is the real run with the second gap negative, and -phi has the
    spectrum of phi with every current reversed. The route on multiplets
    is the abelian one with a phase, and at T > 0 the full and the disk
    stores are the lean one (the discarded pairs and the backward step of
    the lean store, complex). The same identities hold for three leads,
    where the iteration carries the last site of each chain (measured
    below 1e-13 of the resolvent and 1e-15 in the currents). Every pair
    of runs here differs by more than 0.1 of the resolvent, so the phase
    is not dropped."""
    st = junction_shell(DIMER, [[1.0, 0.0], [0.0, 1.0]], {"o0": 0, "o1": 1})
    kw = dict(tip="o0", n=5, D=1.0, keep=60, T=T, check=False,
              stop_gap=1e-9)

    def run(Deltas, st=st, Gamma=GAMMA, **extra):
        om, wt, info = nrgpairing.junction_poles(st, Deltas, Gamma,
                                                 **dict(kw, **extra))
        return (om, wt), info
    real, ireal = run((0.1, 0.07))
    flip, iflip = run((0.1, -0.07))
    a, phi = 0.9, 1.3
    common, icommon = run((0.1*np.exp(1j*a), 0.07*np.exp(1j*a)))
    shifted, ishifted = run((0.1*np.exp(1j*a), 0.07*np.exp(1j*(a + np.pi))))
    plus, iplus = run((0.1, 0.07*np.exp(1j*phi)))
    minus, iminus = run((0.1, 0.07*np.exp(-1j*phi)))
    abelian, iabelian = run((0.1, 0.07*np.exp(1j*phi)), su2=False)
    assert iplus["su2"] and not iabelian["su2"]
    assert resolvents_agree(common, real, 1e-10)
    assert resolvents_agree(shifted, flip, 1e-10)
    assert resolvents_agree(minus, plus, 1e-10)
    assert resolvents_agree(abelian, plus, 1e-10)
    assert np.allclose(icommon["current"], ireal["current"], atol=1e-12)
    assert np.allclose(ishifted["current"], iflip["current"], atol=1e-12)
    assert np.allclose(iminus["current"], -iplus["current"], atol=1e-12)
    assert np.allclose(iabelian["current"], iplus["current"], atol=1e-12)
    assert icommon["E_gs"] == pytest.approx(ireal["E_gs"], abs=1e-12)
    assert np.max(np.abs(ireal["current"])) < 1e-12 # no phase, no current
    assert not resolvents_agree(plus, real, 0.1)
    assert abs(iplus["current"][1]) > 1e-4 # 5.9e-4
    if T > 0.0:
        for store in ("full", "disk"):
            other, iother = run((0.1, 0.07*np.exp(1j*phi)), su2=False,
                                store=store)
            assert resolvents_agree(other, abelian, 1e-12)
            assert np.allclose(iother["current"], iabelian["current"],
                               atol=1e-14)
    # three leads on the level
    st3 = junction_shell(LEVEL, [[1.0]]*3, {"d": 0})
    G3 = GAMMA + (0.04,)
    real3, ireal3 = run((0.1, 0.07, 0.05), st=st3, Gamma=G3, tip=None)
    common3, icommon3 = run(tuple(x*np.exp(1j*a) for x in (0.1, 0.07, 0.05)),
                            st=st3, Gamma=G3, tip=None)
    phase3, iphase3 = run((0.1, 0.07*np.exp(1j*phi), 0.05*np.exp(-0.4j)),
                          st=st3, Gamma=G3, tip=None)
    assert resolvents_agree(common3, real3, 1e-10)
    assert np.allclose(icommon3["current"], ireal3["current"], atol=1e-12)
    assert not resolvents_agree(phase3, real3, 0.05)


def bdg_level(eps_d, info, nsites, Deltas=None):
    """The BdG matrix of a free level at eps_d on the first nsites sites
    of the junction run info (its sites in the order of the pass), in the
    Nambu basis (c_up, c^dag_dn): its eigenvalues, the weight of the level
    in each, and the ground energy sum_{E_k < 0} E_k + Tr h."""
    eps, hops, chan = info["eps"], info["t"], info["site_channels"]
    Dl = info["leads"]["Delta"] if Deltas is None else np.asarray(Deltas)
    N = 1 + nsites
    h = np.zeros((N, N))
    h[0, 0] = eps_d
    last = {}
    for k in range(nsites):
        h[1 + k, 1 + k] = eps[k]
        j = last.get(chan[k], 0)
        h[1 + k, j] = h[j, 1 + k] = hops[k]
        last[chan[k]] = 1 + k
    Dm = np.concatenate([[0.0], Dl[np.asarray(chan[:nsites])]])
    E, V = np.linalg.eigh(np.block([[h, np.diag(Dm)],
                                    [np.diag(Dm.conj()), -h.T]]))
    return E, np.abs(V[0])**2, np.sum(E[E < 0.0]) + np.trace(h)


def bdg_current(eps_d, info, nsites, lead, h=1e-5):
    """dE_gs/dphi of lead by a central difference of the BdG energy."""
    E = []
    for dp in (-h, h):
        Dl = np.array(info["leads"]["Delta"], dtype=complex)
        Dl[lead] *= np.exp(1j*dp)
        E.append(bdg_level(eps_d, info, nsites, Dl)[2])
    return (E[1] - E[0])/(2.0*h)


def free_level(eps_d, K=2):
    """The shell of a level at eps_d with U = 0 on K leads."""
    return junction_shell(dict(e=[eps_d], hop={}, U=[0.0]), [[1.0]]*K,
                          {"d": 0})


@pytest.mark.parametrize("keep,levels,tol_e,tol_w,tol_cur", [
    (800, (0.03,), 2e-3, 3e-3, 1e-2),
    (1600, (0.0, 0.03), 3e-4, 1e-3, 1e-2)])
def test_free_level_is_the_bdg_of_the_same_chains(keep, levels, tol_e, tol_w,
                                                  tol_cur):
    """A free level between two leads with different couplings, at and
    off its symmetric point, at the full length of the chains (they stop
    at Delta/50; Lambda 4, the interleaved step): the Andreev levels and
    their weights, the ground energy and the current are those of the BdG
    matrix of the same sites, to the error of the truncation (measured at
    keep 800: 7.7e-4 in the levels, 9.8e-4 in the weights, 5.3e-3 of the
    current; at keep 1600: 8.8e-5, 3.3e-4 and 3.3e-3). The ground energy
    lies above the exact one, as a variational bound must. Both leads are
    read, and their currents add to zero within the same bound (measured
    2e-3 to 2.4e-3)."""
    for eps_d in levels:
        st = free_level(eps_d)
        for phi in (1.0, 2.5):
            om, wt, info = nrgpairing.junction_poles(
                st, (0.1, 0.1*np.exp(1j*phi)), (0.02, 0.03), D=1.0,
                keep=keep, check=False)
            ns = info["result"].nshells - 1 + 2
            E, w, egs = bdg_level(eps_d, info, ns)
            inside = np.abs(E) < 0.1*(1.0 - 1e-6)
            assert info["E_gs"] >= egs - 1e-12
            # the subgap poles of a^dag_up: the BdG levels inside the gap
            sub = info["subgap"]
            assert len(sub["omega"]) == np.sum(inside)
            assert np.allclose(np.sort(sub["omega"]), np.sort(E[inside]),
                               atol=tol_e)
            order = np.argsort(E[inside])
            assert np.allclose(sub["weight"][np.argsort(sub["omega"])],
                               w[inside][order], atol=tol_w)
            for c in (0, 1):
                Ib = bdg_current(eps_d, info, ns, c)
                assert info["current"][c] == pytest.approx(Ib, rel=tol_cur)
            assert info["current_sum"] < tol_cur


def test_the_josephson_current_of_a_free_level_is_the_bdg_one():
    """josephson_current on one mesh at keep 800 is the current of the BdG
    matrix of the same chains (measured below 6e-3), and its keep check
    passes there (keep 400 moves it by about 7%)."""
    st = free_level(0.0)
    phases = np.array([0.6, 2.6])
    ph, I, out = nrgpairing.josephson_current(
        st, (0.1, 0.1), (0.02, 0.03), phases, nz=1, D=1.0, keep=800,
        info=True)
    # the chains of the run, the same at every phase
    _, _, info = nrgpairing.junction_poles(
        st, (0.1, 0.1*np.exp(1j*phases[0])), (0.02, 0.03), D=1.0, keep=800,
        check=False)
    assert I[0] == pytest.approx(info["current"][1], abs=1e-12)
    ns = info["result"].nshells - 1 + 2
    for p, x in zip(phases, I):
        info["leads"]["Delta"] = np.array([0.1, 0.1*np.exp(1j*p)])
        assert x == pytest.approx(bdg_current(0.0, info, ns, 1), rel=1e-2)
    assert out["converged"]


def test_a_doublet_level_is_a_pi_junction():
    """A symmetric level with U above Delta and far above its Kondo scale
    holds one electron, its ground state is the doublet (odd parity), and
    its current is reversed against the free level: a pi junction, the
    fourth-order cotunnelling of Glazman and Matveev. The doublet current
    is a small part of the bond and converges slowly in keep (-1.52e-3,
    -1.58e-3 and -1.62e-3 at keep 400, 800 and 1600 here), and its sign
    is the point here."""
    U, G = 0.25, (0.03, 0.03)
    lev = junction_shell(dict(e=[-U/2.0], hop={}, U=[U]), [[1.0], [1.0]],
                         {"d": 0})
    kw = dict(nz=1, D=1.0, keep=800, keep_check=False, info=True)
    _, Iu, ou = nrgpairing.josephson_current(lev, (0.1, 0.1), G,
                                             [np.pi/2], **kw)
    _, I0, o0 = nrgpairing.josephson_current(free_level(0.0), (0.1, 0.1), G,
                                             [np.pi/2], **kw)
    assert np.all(ou["parity"] == 1) and np.all(o0["parity"] == 0)
    assert I0[0] > 1e-3 and Iu[0] < -1e-3


def test_the_spectrum_of_a_free_level_has_the_andreev_level_of_the_continuum():
    """junction_spectrum of a free level between two leads, averaged over
    two twists at keep 800: the mean Andreev level is that of the
    continuum, the BdG level of long chains at Lambda 1.3 averaged over
    four twists (measured 0.56% off), every mesh has the sum rule of
    a^dag_up, and the curve is that of the spin sum, finite and positive
    in the continuum."""
    from dmrgpy import wilsonchain
    phi, G = 2.0, (0.02, 0.03)
    levels = []
    for z in (0.0, 0.25, 0.5, 0.75):
        eps, t = wilsonchain.wilson_chain(160, Lambda=1.3, band=(-1.0, 1.0),
                                          z=z, mesh="zp")
        info = dict(eps=np.concatenate([[eps[0]]*2, np.ravel(
            np.column_stack([eps[1:], eps[1:]]))]),
                    t=np.concatenate([[nrgspectral.bath_hopping(
                        g, D=1.0, Lambda=1.3, mesh="zp") for g in G],
                        np.ravel(np.column_stack([t, t]))]),
                    site_channels=[0, 1]*160,
                    leads=dict(Delta=np.array([0.1, 0.1*np.exp(1j*phi)])))
        E = bdg_level(0.0, info, 320)[0]
        levels.append(np.min(np.abs(E)))
    es = np.linspace(-0.3, 0.3, 61)
    e, A, out = nrgpairing.junction_spectrum(
        es, free_level(0.0), (0.1, 0.1*np.exp(1j*phi)), G, D=1.0, nz=2,
        keep=800, keep_check=False, info=True)
    assert out["E_sub_mean"] == pytest.approx(np.mean(levels), rel=2e-2)
    assert np.allclose(out["total"], 1.0, atol=1e-10)
    assert np.allclose(out["sum_rule"], 1.0, atol=1e-10)
    outside = np.abs(es) > 0.12
    assert np.all(np.isfinite(A)) and np.all(A[outside] > 0.0)
