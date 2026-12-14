"""The leading-log flow on the eigenstates below an energy cut
(leadinglog.leading_log_dIdV(e_cut=), get_kondo_spectrum(order="LL",
e_cut=)), README section 7.

A cut above the spectrum is the full flow to the bit. A real cut keeps
the occupied states, every final state open at a bias and whole levels,
and the third order on the full spectrum minus the third order on the
kept states is its exact error at first order in Jrho_s. That number
times the growth of the sample coupling, cut_error, tracks the error of
the whole flow within a factor 2 where the error is above 1e-4.
"""
import warnings
from types import SimpleNamespace

import numpy as np
import pytest

from dmrgpy.kondospectrumtk import leadinglog
from dmrgpy.edtk import eigenblocks
from test_kondo_spectrum_tmatrix import _spin

KB = 8.617333262e-5
EVS = np.linspace(-6e-4, 6e-4, 9) + 1.3e-6
FLOW = dict(omega0=4e-4, Gamma0=1e-6, sz_blocks=False, return_info=True)


def _chain(n, by=0., T=0.):
    """n spins 1/2, anisotropic exchange 1 meV, a field along z that grows
    along the chain, a weak one along x and by along y (complex route);
    tip on spin 0. Spread 3.8 meV at n=6, against omega0 = 0.4 meV."""
    S = _spin(0.5)
    def at(a, i):
        ops = [np.eye(2)]*n; ops[i] = S[a]
        out = ops[0]
        for o in ops[1:]: out = np.kron(out, o)
        return out
    H = sum(1e-3*(at(0, i)@at(0, i+1) + at(1, i)@at(1, i+1) + 0.8*at(2, i)@at(2, i+1))
            for i in range(n-1))
    H = H + sum(1e-4*(1 + 0.1*i)*at(2, i) + 3e-5*at(0, i) + by*at(1, i) for i in range(n))
    e, v = np.linalg.eigh(H)
    e = e - e[0]
    Se = [v.conj().T @ at(a, 0) @ v for a in range(3)]
    if T == 0.:
        p = (e <= 1e-9*e[-1]).astype(float)
    else:
        p = np.exp(-e/(KB*T))
    return SimpleNamespace(e=e, p=p/p.sum(), dim=len(e), T=T, kB=KB,
                           Sx=Se[0], Sy=Se[1], Sz=Se[2])


def _flow(ks, Jrho_s=-0.1, **kw):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return leadinglog.leading_log_dIdV(ks, EVS, Jrho_s, **FLOW, **kw)


@pytest.mark.parametrize("by", [0.])
def test_a_cut_above_the_spectrum_is_the_full_flow(by):
    ks = _chain(5, by)
    assert leadinglog._block_is_real(leadinglog._spin_ops(ks)) == (by == 0.)
    full, _ = _flow(ks)
    got, info = _flow(ks, e_cut=1.)
    assert np.array_equal(got, full)
    assert info["n_kept"] == ks.dim and info["cut_error"] == 0.


@pytest.mark.parametrize("by,T,J", [
    pytest.param(0., 0., -0.1, id="0.0-0.0--0.1"),
    pytest.param(0., 0., -0.3, id="0.0-0.0--0.3"),
    pytest.param(2e-5, 0.1, -0.3, id="2e-05-0.1--0.3")])
def test_the_certificate_tracks_the_error_of_the_cut(by, T, J):
    """At 1.5 and 2 meV (13 and 23 of 64 states, real and complex, T=0 and
    0.1 K, a coupling that grows by 1.1 and by 1.75) the error of the flow
    is between half of cut_error and twice it, and it falls as the cut
    rises. At 1 K the occupied states and the
    40 kT above them reach the top of this chain, and nothing is cut."""
    ks = _chain(6, by, T)
    full, _ = _flow(ks, Jrho_s=J)
    fin = np.isfinite(full) # at -0.3 and T=0 two biases are at the stop
    assert np.sum(fin) >= 7
    peak = np.max(np.abs(full[fin]))
    errors = []
    for cut in (1.5e-3, 2e-3):
        got, info = _flow(ks, Jrho_s=J, e_cut=cut)
        assert info["n_kept"] < ks.dim
        true = np.max(np.abs(got - full)[fin])/peak
        assert 0.5*info["cut_error"] < true < 2.*info["cut_error"]
        assert info["cut_error"] >= info["cut_error_first_order"]
        assert info["cut_weight"] > info["cut_error"] # the proxy is looser
        errors.append(true)
    assert errors[1] < 0.2*errors[0]


def test_a_large_error_warns_naming_e_cut():
    ks = _chain(6)
    with pytest.warns(RuntimeWarning, match="raise e_cut"):
        _, info = leadinglog.leading_log_dIdV(ks, EVS, -0.1, e_cut=1e-3, **FLOW)
    assert info["cut_error"] > leadinglog.CUT_TOL
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        leadinglog.leading_log_dIdV(ks, EVS, -0.1, e_cut=3e-3, **FLOW)


@pytest.mark.parametrize("T", [1.])
def test_the_cut_keeps_the_occupied_and_the_open_final_states(T):
    """A cut below them is raised to the highest of them, with a warning;
    the second order is then the same as on the full spectrum."""
    from dmrgpy.kondospectrumtk import conductance
    ks = _chain(5, 0., T)
    occ = conductance._occupied_states(ks)
    need = np.union1d(occ, conductance._final_states(ks, occ, EVS))
    with pytest.warns(RuntimeWarning, match="the cut is raised"):
        keep, e_cut = leadinglog._cut_states(ks, 0., occ, EVS)
    assert e_cut == np.max(ks.e[need])
    assert set(need) <= set(keep)
    kept = leadinglog._CutSpectrum(ks, keep)
    assert np.array_equal(conductance.second_order_dIdV(kept, EVS),
                          conductance.second_order_dIdV(ks, EVS))


def test_a_level_is_never_split():
    """Four spins at zero field: a cut between two members of a multiplet
    keeps the whole multiplet."""
    S = _spin(0.5)
    n = 4
    def at(a, i):
        ops = [np.eye(2)]*n; ops[i] = S[a]
        out = ops[0]
        for o in ops[1:]: out = np.kron(out, o)
        return out
    H = sum(1e-3*sum(at(a, i)@at(a, i+1) for a in range(3)) for i in range(n-1))
    e = np.linalg.eigvalsh(H)
    e = e - e[0]
    ks = SimpleNamespace(e=e, p=(e <= 1e-12).astype(float), T=0., kB=KB)
    occ = np.nonzero(ks.p)[0]
    level = e[5]
    members = np.nonzero(np.abs(e - level) < 1e-12)[0]
    assert len(members) > 1
    keep, _ = leadinglog._cut_states(ks, level + 1e-13, occ, np.zeros(1))
    assert set(members) <= set(keep)
    assert np.max(e[keep]) < level + 1e-9


def test_get_kondo_spectrum_passes_e_cut():
    """order="LL" with e_cut on a spin chain is the module's result on its
    KondoSpectrum, and e_cut without order="LL" is an unknown keyword."""
    from dmrgpy import spinchain
    from dmrgpy.kondospectrumtk.edkondo import KondoSpectrum
    sc = spinchain.Spin_Chain(["1/2"]*5)
    h = sum(1e-3*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1] + 0.8*sc.Sz[i]*sc.Sz[i+1])
            for i in range(4))
    h = h + sum(1e-4*(1 + 0.1*i)*sc.Sz[i] + 3e-5*sc.Sx[i] for i in range(5))
    sc.set_hamiltonian(h)
    kw = dict(Jrho_s=-0.1, T=0., omega0=4e-4, Gamma0=1e-6)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        _, got = sc.get_kondo_spectrum(EVS, site=0, order="LL", e_cut=1.5e-3, **kw)
        ref = leadinglog.leading_log_dIdV(KondoSpectrum(sc, 0, 0.), EVS, -0.1,
                                          omega0=4e-4, Gamma0=1e-6, e_cut=1.5e-3)
        assert np.max(np.abs(got - ref)) < 1e-12*np.max(np.abs(ref))
    with pytest.raises(TypeError, match="e_cut"):
        sc.get_kondo_spectrum(EVS, site=0, order=3, e_cut=1.5e-3, **kw)


def test_the_sz_blocks_run_on_the_cut_spectrum(monkeypatch):
    """Six spins 1/2 at zero field: every multiplet mixes S^z sectors, so
    the blocks need the eigenbasis of S^z_tot, read through the restricted
    eigenbasis_operator. On a cut that keeps whole levels they run rotated,
    without a fallback warning, and give the dense flow on the same cut."""
    # the dense eigh mixes S^z sectors inside a level, which is the basis
    # this pins; the block eigh gives pure S^z states and needs no rotation
    monkeypatch.setattr(eigenblocks, "use_blocks", False)
    from dmrgpy import spinchain
    from dmrgpy.kondospectrumtk.edkondo import KondoSpectrum
    sc = spinchain.Spin_Chain(["1/2"]*6)
    sc.set_hamiltonian(sum(1e-3*(sc.Sx[i]*sc.Sx[i+1] + sc.Sy[i]*sc.Sy[i+1]
                                 + sc.Sz[i]*sc.Sz[i+1]) for i in range(5)))
    ks = KondoSpectrum(sc, 0, 0.)
    kw = dict(omega0=4e-4, Gamma0=1e-6, return_info=True, e_cut=2e-3)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dense, di = leadinglog.leading_log_dIdV(ks, EVS, -0.1, sz_blocks=False, **kw)
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        got, info = leadinglog.leading_log_dIdV(ks, EVS, -0.1, sz_blocks=True, **kw)
    assert not [x for x in w if "sz_blocks" in str(x.message)]
    assert 20 <= info["n_kept"] < ks.dim
    assert info["sz_blocks"] and info["sz_rotated"]
    assert np.max(np.abs(got - dense)) < 1e-9*np.max(np.abs(dense))
