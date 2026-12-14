"""The ED object of a spin chain (pychain/build.py's Spin_chain), built
for a Spin_Chain with its Hamiltonian and its conserved sector, and kept
while those stay the same."""
import numpy as np


def get_full_hamiltonian(self):
    if self.hamiltonian is None:
        raise RuntimeError("get_full_hamiltonian: no Hamiltonian has been "
                "set on this chain; call set_hamiltonian() first")
    sc = get_pychain(self) # get pychain object, cached
    # through sc.get_hamiltonian (not multioperator.MO2matrix directly) so
    # that a conserved sector restricts this to its own submatrix; the
    # matrix is kept on the cached object, and a copy goes out, so that a
    # caller who changes it does not change the next answer
    return sc.get_hamiltonian().copy()


def build_pychain(self):
    """A new pychain object for this chain: its sites, its Hamiltonian and
    its conserved sector. get_ED_obj() takes one of these, and so does the
    cache of get_pychain() below, never the same one."""
    from .pychain import build
    sc = build.Spin_chain()
    # the pychain library assumes that s=1/2 is for spin one-half
    # whereas in DMRG s = 2 is for S=1/2
    sc.build((np.array(self.sites)-1.)/2.) 
    sc.hamiltonian = self.hamiltonian
    # a conserved sector is applied here rather than in
    # Spin_Chain.get_ED_obj() because get_full_hamiltonian() and the T=0
    # spin dynamical correlator below take their pychain object from
    # get_pychain(), not from that cache
    self._apply_sector_to_ed(sc)
    return sc


def _pychain_key(self):
    """What the cached pychain object was built from: the Hamiltonian
    object itself (a MultiOperator has no in-place operation, so a new
    Hamiltonian is a new object), the conserved sector and the sites"""
    sector = getattr(self,"conserved_sector",None)
    return (self.hamiltonian,dict(sector) if sector else None,
            tuple(self.sites))


def get_pychain(self):
    """The pychain object of this chain, built once and kept while the
    Hamiltonian, the conserved sector and the sites stay the same.
    restart() and set_hamiltonian() drop it. It is a different object from
    the ED object of get_ED_obj(), so a solve never reaches it."""
    key = _pychain_key(self)
    old = getattr(self,"pychain_object",None)
    if old is not None:
        okey = getattr(self,"_pychain_built_from",None)
        if okey is not None and okey[0] is key[0] and okey[1:]==key[1:]:
            return old
    sc = build_pychain(self)
    self.pychain_object = sc
    self._pychain_built_from = key
    return sc
