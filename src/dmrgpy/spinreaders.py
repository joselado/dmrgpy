"""The readers of the spin that every chain with the lists Sx, Sy and Sz
shares: spins, electrons on one or two sites, and spins next to electrons or
bosons."""
import numpy as np

from . import correlator


def _parts(self):
    """Sx, Sy and Sz of every site or orbital, a zero operator where a chain
    with several kinds of sites has the number 0 (a boson)"""
    return [[0.*self.Id if type(o) in (int,float) else o for o in S]
            for S in (self.Sx,self.Sy,self.Sz)]


class SpinReadersMixin():
    def SS(self,i,j):
        """The product S_i . S_j of the spins of two sites or orbitals"""
        return sum(S[i]*S[j] for S in _parts(self))
    def get_magnetization(self,**kwargs):
        """(<Sx>,<Sy>,<Sz>) of every site or orbital, as an array (n,3),
        zero where there is no spin"""
        # in a conserved Sz sector <Sx> and <Sy> are exact zeros
        # (correlator.profile_vevs)
        m = correlator.profile_vevs(self,sum(_parts(self),[]),**kwargs)
        m = correlator.real_averages(self,m,**kwargs)
        return m.reshape(3,len(self.Sx)).T
    def get_full_SS_correlator(self,**kwargs):
        """(es, 1/3 sum_a S^{aa}_ij(w)), the dynamical spin correlator summed
        over the three directions (dynamicstk/spincorrelators.py). i and j are
        sites or orbitals"""
        from .dynamicstk import spincorrelators
        return spincorrelators.get_full_SS_correlator(self,**kwargs)
