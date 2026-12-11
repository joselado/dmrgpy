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
