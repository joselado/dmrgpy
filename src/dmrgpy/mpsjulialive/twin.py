"""A julia_live chain copied to "python", for the few routes that need a
session: the filter of a non-Hermitian ground state (nhfilter.py), the energy
filter of KPM (kpmwindow.py) and the DMRG head of the NRG (nrgmps.py). The
copy has the sites, the Hamiltonian, the settings, the sector and the state,
which is converted exactly (mpsinterop.py)."""

import warnings


def python_twin(self,what,stacklevel=4):
    """The copy of the chain on "python", with a warning that `what` runs
    there"""
    from ..groundstate import held_state,hold_state
    warnings.warn("%s has no implementation on itensor_version="
            "\"julia_live\"; it runs on a copy of the chain with "
            "itensor_version=\"python\"" % what,UserWarning,
            stacklevel=stacklevel)
    held = held_state(self)
    out = self.clone()
    out.setup_python()
    if held is not None: hold_state(out,held)
    return out


def session_chain(self,what):
    """The chain itself, or its python_twin on julia_live"""
    if self.itensor_version!="julia_live": return self
    return python_twin(self,what,stacklevel=5)


def gs_energy_filter(self,**kwargs):
    """nhfilter.gs_energy_filter of the copy, whose pair becomes that of
    this chain"""
    from ..groundstate import held_state,hold_state
    twin = python_twin(self,"nh_gs_method='filter'")
    # the twin holds the state of the chain, which a solve does not return
    twin.gs_energy(reconverge=True,**kwargs)
    hold_state(self,held_state(twin))
    for k in ("_nh_last_residual","_nh_last_backward","_nh_filter_info"):
        if hasattr(twin,k): setattr(self,k,getattr(twin,k))
    return self.gs_energy()
