import numpy as np
import scipy.linalg as lg
from .entropytk.correlationentropy import get_correlation_matrix
from .entropytk.correlationentropy import get_four_correlation_tensor
from .entropytk.correlationentropy import _is_own_C,nambu_operators


def _modes_per_site(self):
    """The number of consecutive modes of the chain's C on one site: up and
    down on the two spinful chains and on a fermion location of
    Mixed_Spin_Fermion_Chain, up, down and f on Spinful_F, one
    otherwise. An ED state is measured through its ED object, which does
    not know the chain and carries the number as modes_per_site."""
    from . import fermionchain as fch
    if isinstance(self,(fch.Spinful_Fermionic_Chain,
                        fch.Spinful_Fermionic_Chain_Native)): return 2
    if isinstance(self,fch.Spinful_F_Fermionic_Chain): return 3
    return getattr(self,"modes_per_site",1)


def _hermitian_correlation_matrix(self,**kwargs):
    """The correlation matrix for the readers of its natural occupations.
    The thermal average of a non-Hermitian H gives a matrix that is not
    Hermitian, whose orbitals and occupations between 0 and 1 do not
    exist; eigh would read its lower triangle only."""
    return _with_natural_occupations(get_correlation_matrix(self,**kwargs))


def _with_natural_occupations(cm):
    """The matrix cm, refused when it is not Hermitian"""
    cm = np.asarray(cm)
    if np.max(np.abs(cm-cm.conj().T),initial=0.)>1e-6:
        raise ValueError("the correlation matrix is not Hermitian (the "
                "thermal average of a non-Hermitian Hamiltonian), so it "
                "has no natural occupations and no correlation entropy")
    return cm


def get_correlation_entropy_density(self,**kwargs):
    """The correlation entropy resolved by site, one entry per site: each
    natural orbital gives its entropy to the sites by its weight on them,
    so that the sum is get_correlation_entropy. The modes of one site (the
    two spins, the particle and the hole part of basis="Nambu") are added.
    A spin of Mixed_Spin_Fermion_Chain has no electrons and gives zero.
    With operators= other than the chain's own C, whose entries have no
    site, it is one entry per operator, and in basis="Nambu" the part of a
    dagger that is not in the list goes to its operator."""
    cm = _hermitian_correlation_matrix(self,**kwargs)
    ce,ws = lg.eigh(cm) # return eigenvalues
    ws = ws.T # transpose
    # per-mode entanglement entropy of a free-fermion/orbital occupation
    # number n: -[n*log(n) + (1-n)*log(1-n)] (Peschel's formula), not just
    # -n*log(n) -- the single-term version silently discarded the
    # complementary contribution, undercounting the entropy by roughly 2x
    # for eigenvalues away from 0/1 (confirmed against the ED backend on
    # examples/entanglement_entropy/correlation_entropy's model). Clipping
    # both ends avoids log(0) without needing the old ce<1e-6 special case,
    # since both terms already vanish smoothly as n->0 or n->1.
    ce = np.clip(ce.real,1e-12,1.-1e-12)
    ss = -(ce*np.log(ce) + (1.-ce)*np.log(1.-ce)) # entropies
    if kwargs.get("basis") == "Nambu": # the eigenvalues come in pairs
        # (nu, 1 - nu), so the two-term formula counted each mode twice
        ss = 0.5*ss
    out = 0.*ws[0].real # initialize
    for i in range(len(ss)): out = out + ss[i]*np.abs(ws[i])**2
    operators = kwargs.get("operators")
    if operators is None and kwargs.get("basis") == "Nambu":
        # the operators are every C and then every Cdag
        out = out.reshape(2,-1).sum(axis=0)
    elif kwargs.get("basis") == "Nambu": # the daggers that were added
        n = len(operators)
        partner = nambu_operators(operators)[1]
        out,added = out[:n].copy(),out[n:]
        for i,s in zip(partner,added): out[i] = out[i] + s
    if operators is None or _is_own_C(self,operators):
        out = out.reshape(-1,_modes_per_site(self)).sum(axis=1)
        kind = getattr(self,"kind",None)
        if operators is None and kind is not None: # zero at a spin
            full = np.zeros(len(kind))
            full[[k=="fermion" for k in kind]] = out
            out = full
    return np.array(out) # return the density

 

def get_correlation_eigenvalues(self,**kwargs):
    """Return the correlation eigenvalues"""
    cm = _hermitian_correlation_matrix(self,**kwargs)
    ce = lg.eigvalsh(cm) # return eigenvalues
    # a sanity check
    if np.max(ce)>1.01: raise RuntimeError("Correlation eigenvalue %g is above 1" % np.max(ce)) # they should be at most 1.
    if np.min(ce)<-0.01: raise RuntimeError("Correlation eigenvalue %g is below 0" % np.min(ce)) # they should be zero the smallest
    return ce


def get_correlation_entropy(self,**kwargs):
    """Return the correlation entropy"""
    vs = get_correlation_eigenvalues(self,**kwargs)
    # see get_correlation_entropy_density's comment: use the symmetric
    # -[v*log(v) + (1-v)*log(1-v)] formula, not just -v*log(v)
    vs = np.clip(vs.real,1e-12,1.-1e-12)
    S = -np.sum(vs*np.log(vs) + (1.-vs)*np.log(1.-vs))
    # in the Nambu basis the eigenvalues come in pairs (nu, 1 - nu), so the
    # two-term formula counts each mode twice: -Tr G ln G is half of it
    return 0.5*S if kwargs.get("basis") == "Nambu" else S



def get_correlation_entropy_from_wf(self,**kwargs):
    """Return the correlation entropy of a wavefunction"""
    if self.MBO is not None: # if it has an MBO
        return get_correlation_entropy(self.MBO,wf=self,**kwargs)
    else: raise RuntimeError("The wavefunction has no MBO attached")





def get_correlated_orbitals(self,ordered=True,**kwargs):
    """Return the most correlated orbitals"""
    cm = _hermitian_correlation_matrix(self,**kwargs)
    es,vs = lg.eigh(cm) # diagonalize
    vs = np.abs(vs.T)**2 # transpose
    esa = np.abs(es-.5)
    if ordered: vs = [y for (x,y) in sorted(zip(esa,vs),key=lambda x: x[0])]
    return vs


def get_correlated_density(self,n=4,**kwargs):
    """Return the most correlated orbitals"""
    vs = get_correlated_orbitals(self,**kwargs)
    return np.sum(vs[0:n],axis=0)



def get_second_order_correlation_entropy(self,**kwargs):
    """Return the second_order correlation entropy"""
    from .entropytk.correlationentropy import get_highorder_correlation_matrix
    # its entropy depended on the order of the sites for a non-Hermitian H
    # at T>0 (2026-12-27 hole hunt, finding 22)
    cm = _with_natural_occupations(
            get_highorder_correlation_matrix(self,**kwargs))
    vs = lg.eigvalsh(cm) # return eigenvalues
    # see get_correlation_entropy_density's comment: use the symmetric
    # -[v*log(v) + (1-v)*log(1-v)] formula, not just -v*log(v)
    vs = np.clip(vs.real,1e-12,1.-1e-12)
    out = -np.sum(vs*np.log(vs) + (1.-vs)*np.log(1.-vs))
#    print(np.round(vs,3),np.round(out,2))
    return out
