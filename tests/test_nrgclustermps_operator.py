"""The cluster of nrgclustermps given as an operator: a
Spinful_Fermionic_Chain_Native of the cluster orbitals with its
Hamiltonian set, or a MultiOperator built on one, instead of a function
hcluster(fc, pos) (cluster_from_operator). The head chain must be the
same operator as the one of the function form, term for term, for every
order of the orbitals on the sites."""

import warnings

import numpy as np
import pytest

from dmrgpy import fermionchain, nrgclustermps
from test_impurity_cluster_nrg import CLUSTERS
from test_nrgclustermps import TD, hcluster, wilson

pytestmark = pytest.mark.filterwarnings(
    "ignore::dmrgpy.capabilities.ExperimentalWarning")


def heads(model, v, order):
    """The head chain from the function form and from the two operator
    forms, on "python" (no solve happens)."""
    eps, t = wilson(4)
    no = len(model["e"])
    fc0 = fermionchain.Spinful_Fermionic_Chain_Native(no)
    h0 = hcluster(model)(fc0, list(range(no)))
    fc0.set_hamiltonian(h0)
    kw = dict(mu=0.07, order=order, itensor_version="python")
    return [nrgclustermps.cluster_head_chain(h, v, TD, eps, t, **kw)
            for h in (hcluster(model), h0, fc0)]


@pytest.mark.parametrize("name,v,order", [
    ("dimer", [1.0, 0.0], None), ("dimer", [0.6, 0.8], [1, 0]),
    ("trimer", [0.0, 1.0, 0.0], None), ("trimer", [0.5, 0.5, 0.7], [2, 0, 1])])
def test_the_operator_forms_give_the_head_of_the_function_form(name, v,
                                                                order):
    if name not in CLUSTERS:
        pytest.skip("no cluster %r in test_impurity_cluster_nrg" % name)
    ref, op, chain = heads(CLUSTERS[name], v, order)
    for fc in (op, chain):
        assert fc.orbital_pos == ref.orbital_pos
        assert (fc.hamiltonian - ref.hamiltonian).is_zero()


def test_an_interleaved_chain_is_refused():
    eps, t = wilson(4)
    fc0 = fermionchain.Spinful_Fermionic_Chain(2)
    fc0.set_hamiltonian(fc0.Cdag[0]*fc0.C[1] + fc0.Cdag[1]*fc0.C[0])
    with pytest.raises(ValueError, match="Spinful_Fermionic_Chain_Native"):
        nrgclustermps.cluster_head_chain(fc0, [1.0, 0.0], TD, eps, t,
                                         itensor_version="python")
    # its operator runs over 2 sites per orbital, past the cluster
    h = 0
    for i in range(3):
        h = h + fc0.Cdag[i]*fc0.C[i + 1] if i + 1 < 4 else h
    with pytest.raises(ValueError, match="outside the cluster"):
        nrgclustermps.cluster_head_chain(h, [1.0, 0.0], TD, eps, t,
                                         itensor_version="python")


def test_a_chain_without_hamiltonian_and_other_objects_are_refused():
    eps, t = wilson(4)
    fc0 = fermionchain.Spinful_Fermionic_Chain_Native(2)
    fc0.hamiltonian = None
    with pytest.raises(ValueError, match="no Hamiltonian"):
        nrgclustermps.cluster_head_chain(fc0, [1.0, 0.0], TD, eps, t,
                                         itensor_version="python")
    with pytest.raises(TypeError, match="hcluster must be"):
        nrgclustermps.cluster_head_chain(np.eye(4), [1.0, 0.0], TD, eps, t,
                                         itensor_version="python")


def chain_operator(n):
    """A spinful chain of n orbitals with nearest-neighbour hopping, as a
    MultiOperator with orbital i on site i."""
    fc0 = fermionchain.Spinful_Fermionic_Chain_Native(n)
    h = 0
    for i in range(n - 1):
        h = h + (fc0.Cdagup[i]*fc0.Cup[i + 1] + fc0.Cdagdn[i]*fc0.Cdn[i + 1])
    return h + h.get_dagger()


def test_graph_order_reverses_a_chain_coupled_near_its_start():
    """graph_order keeps the chain linear and picks its direction: coupled
    at its first orbital the chain is reversed, so that the neighbour of
    the bath orbital is next to it; coupled at its last orbital or in its
    middle it keeps the order of the index, the bath orbital last."""
    n = 7
    h = chain_operator(n)
    v = np.zeros(n)
    v[0] = 1.0
    assert nrgclustermps.graph_order(h, v) == [6, 5, 4, 3, 2, 1, 0]
    v = np.zeros(n)
    v[n - 1] = 1.0
    assert nrgclustermps.graph_order(h, v) == list(range(n))
    v = np.zeros(n)
    v[3] = 1.0
    assert nrgclustermps.graph_order(h, v) == [0, 1, 2, 4, 5, 6, 3]
    v = np.zeros(n)
    v[1] = 1.0
    assert nrgclustermps.graph_order(h, v) == [6, 5, 4, 3, 2, 0, 1]
    # a constant written with an identity factor on the bath orbital, as
    # (N - 1/2) products leave it, joins nothing
    fc0 = fermionchain.Spinful_Fermionic_Chain_Native(n)
    hc = h + 0.3*(fc0.Nup[n - 1] - 0.5)*(fc0.Ndn[1] - 0.5)
    hc = hc + sum(0.1*(fc0.Nup[i] - 0.5)*(fc0.Ndn[i] - 0.5) for i in range(n))
    assert any(f[0] == "Id" for t in hc.op for f in t[1:])
    v = np.zeros(n)
    v[0] = 1.0
    assert nrgclustermps.graph_order(hc, v) == [6, 5, 4, 3, 2, 1, 0]


def test_graph_order_gives_the_same_operator_on_the_head():
    """order="graph" is only another order of the sites: the head chain
    holds the same operator as with the permutation given by hand."""
    eps, t = wilson(4)
    n = 5
    h = chain_operator(n)
    v = [0.0, 0.0, 1.0, 0.0, 0.0]
    kw = dict(itensor_version="python")
    a = nrgclustermps.cluster_head_chain(h, v, TD, eps, t, order="graph",
                                         **kw)
    b = nrgclustermps.cluster_head_chain(
        h, v, TD, eps, t, order=nrgclustermps.graph_order(h, v), **kw)
    assert a.orbital_pos == b.orbital_pos
    assert (a.hamiltonian - b.hamiltonian).is_zero()
    # the default is the graph order, "index" the order of the index
    c = nrgclustermps.cluster_head_chain(h, v, TD, eps, t, **kw)
    assert c.orbital_pos == a.orbital_pos
    d = nrgclustermps.cluster_head_chain(h, [1.0, 0, 0, 0, 0], TD, eps, t,
                                         order="index", **kw)
    assert [d.orbital_pos[i] for i in range(n)] == [4, 0, 1, 2, 3]
    with pytest.raises(ValueError, match="order must be"):
        nrgclustermps.cluster_head_chain(h, v, TD, eps, t, order="bfs", **kw)


def test_didv_from_twists_is_the_average_of_cluster_didv():
    """didv_from_twists on the results of the twists of cluster_didv gives
    its curves bit for bit, in any order of the twists, and its scatter;
    a twist without an operator is refused."""
    from dmrgpy import nrgclustermps as ncm
    model = CLUSTERS["dimer"]
    es = np.linspace(-0.3, 0.3, 31)
    kw = dict(nz=2, keep=200, nh=4, maxm=32, itensor_version="python")
    np.random.seed(0)
    es, curves, info = ncm.cluster_didv(es, hcluster(model), [1.0, 0.0],
                                        0.05, {"end": 0}, 1e-3, info=True,
                                        **kw)
    res = info["results"]
    for order in (res, res[::-1]):
        c2, extra = ncm.didv_from_twists(es, order, 1e-3)
        assert np.array_equal(c2["end_up"], curves["end_up"])
    assert extra["twist_scatter"] == info["twist_scatter"]
    assert sorted(extra["sectors"]) == sorted(info["sectors"])
    with pytest.raises(ValueError, match="has no"):
        ncm.didv_from_twists(es, res, 1e-3, keys=["far_up"])
