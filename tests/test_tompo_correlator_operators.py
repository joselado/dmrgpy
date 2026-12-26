"""`name=` accepts the operators `toMPO()` returns, not just MultiOperators.

`Many_Body_Chain.toMPO()` is the documented build-once/reuse-many fast
path for a dynamical correlator: build the two operators once, hand them
to `get_dynamical_correlator(name=(A,B))`, sweep the frequency grid.
Centralizing `name=` resolution in
`Many_Body_Chain.get_dynamical_correlator` (commit 1b87543) routed every
submode through `operatornames.str2MO`, whose explicit-pair branch only
ever admitted `MultiOperator` -- so the paths that used to consume an
already-built operator directly (`mode="ED"` and DMRG `submode="EX"`,
neither of which reached `str2MO` before) started rejecting it with a
`ValueError`, including the product form real code builds
(`toMPO(Cdag[0])*toMPO(C[1])`).

What is pinned here: the compiled operators pass through and give the
same numbers as the MultiOperators they were built from, also on the
submodes that rebuild the operator inside the backend from
`MultiOperator.to_terms()`, which read the terms of the MPO back. An ED
operator has none, and these say so with a `TypeError`.
"""
import numpy as np
import pytest

from dmrgpy import fermionchain, spinchain

ES = np.linspace(-1.0, 4.0, 40)
DELTA = 0.1


def _heisenberg(n=6):
    sc = spinchain.Spin_Chain(["S=1/2"] * n)
    h = 0
    for i in range(n - 1):
        h = h + sc.Sx[i] * sc.Sx[i + 1] + sc.Sy[i] * sc.Sy[i + 1] \
                + sc.Sz[i] * sc.Sz[i + 1]
    sc.set_hamiltonian(h)
    return sc


def _correlator(sc, A, B, es=ES, **kwargs):
    return sc.get_dynamical_correlator(name=(A, B), es=es, delta=DELTA,
                                       **kwargs)[1]


@pytest.mark.parametrize("submode", ["ED"])
def test_ed_accepts_tompo_operators(submode):
    """The ED submode: toMPO(mode="ED") output is accepted and gives the
    same spectrum as the MultiOperator it was built from. ED is exact and
    deterministic here, so the two agree to machine precision rather than
    to a DMRG tolerance."""
    sc = _heisenberg()
    ref = _correlator(sc, sc.Sz[0], sc.Sz[0], mode="ED", submode=submode)
    sc = _heisenberg()
    B = sc.toMPO(sc.Sz[0], mode="ED")
    out = _correlator(sc, B, B, mode="ED", submode=submode)
    assert np.max(np.abs(np.array(out) - np.array(ref))) == pytest.approx(
        0.0, abs=1e-10)


@pytest.mark.parametrize("submode, solver", [("CVM", "direct"),
                                             ("CVM", "variational")])
def test_dmrg_accepts_tompo_operators(submode, solver):
    """CVM reads the terms of a StaticOperator, by the direct sweeps and by
    the variational solver. itensor_version="python" so this needs no
    compiled extension."""
    # a coarse grid: the pass-through does not depend on the number of
    # frequencies
    es = np.linspace(-1.0, 4.0, 8)
    sc = _heisenberg()
    sc.setup_python()
    sc.cvm_solver = solver
    ref = _correlator(sc, sc.Sz[0], sc.Sz[0], es=es, submode=submode)
    sc = _heisenberg()
    sc.setup_python()
    sc.cvm_solver = solver
    B = sc.toMPO(sc.Sz[0])
    out = _correlator(sc, B, B, es=es, submode=submode)
    assert np.array(out) == pytest.approx(np.array(ref), abs=1e-6)


@pytest.mark.parametrize("submode", ["KPM", "TD", "TDZ"])
def test_symbolic_submodes_read_the_terms_of_an_mpo(submode):
    """KPM/TD/TDZ rebuild their operators inside the backend from
    to_terms(), which an MPO keeps, also through its algebra."""
    sc = _heisenberg(4)
    sc.setup_python()
    A = sc.Sz[0]*sc.Sz[1] + 0.5*sc.Sz[2]
    ref = _correlator(sc, A, sc.Sz[2], submode=submode)
    Sz = [sc.toMPO(x) for x in sc.Sz]
    out = _correlator(sc, Sz[0]*Sz[1] + 0.5*Sz[2], Sz[2], submode=submode)
    assert np.max(np.abs(ref)) > 1e-2
    assert np.array(out) == pytest.approx(np.array(ref), abs=1e-6)


def test_symbolic_submodes_refuse_an_ed_operator():
    sc = _heisenberg(4)
    sc.setup_python()
    B = sc.toMPO(sc.Sz[0], mode="ED")
    with pytest.raises(TypeError):
        _correlator(sc, B, B, submode="TDZ")


def test_product_of_tompo_operators():
    """The form real code builds: a product of two already-built
    operators, with its dagger as the second half of the pair (the
    cotunneling channel of a spinful-fermion forward model)."""
    def build():
        fc = fermionchain.Spinful_Fermionic_Chain(3)
        h = 0
        for i in range(2):
            h = h + fc.Cdagup[i] * fc.Cup[i + 1] + fc.Cdagdn[i] * fc.Cdn[i + 1]
        h = h + h.get_dagger()
        for i in range(3):
            h = h + 2.0 * fc.Nup[i] * fc.Ndn[i]
        fc.set_hamiltonian(h)
        return fc

    fc = build()
    Amo = fc.Cdagup[0] * fc.Cup[1]
    ref = _correlator(fc, Amo, Amo.get_dagger(), mode="ED", submode="ED")

    fc = build()
    Cdagup = [fc.toMPO(A, mode="ED") for A in fc.Cdagup]
    Cup = [fc.toMPO(A, mode="ED") for A in fc.Cup]
    A01 = Cdagup[0] * Cup[1]
    out = _correlator(fc, A01, A01.get_dagger(), mode="ED", submode="ED")

    assert np.max(np.abs(np.array(ref))) > 1e-3  # the channel is not empty
    assert np.max(np.abs(np.array(out) - np.array(ref))) == pytest.approx(
        0.0, abs=1e-10)
