import numpy as np
from .. import correlator


def get_correlator_spinless(self,name="cdc",mode="DMRG",**kwargs):
      """
      Wrapper for static correlator

      The DMRG branch goes through correlator.get_correlator (which turns
      the name into a pair of per-site MultiOperators and takes their
      vev) rather than a self.get_correlator_MB method: that method has
      never existed -- it sits commented out in manybodychain.py -- so
      every DMRG-mode caller of this function raised AttributeError
      instead of returning a correlator. That took the whole spinful
      static-correlator path down with it (get_magnetization_spinful and
      get_pairing_spinless both route through here), which is how
      Spinful_Fermionic_Chain.get_magnetization() came to be dead on
      arrival.
      """
      if mode in ("DMRG","ED"):
        # through self.vev on both solvers: the ED object knows neither the
        # projector of a Spinon_Chain at T>0 nor a negative site
        return correlator.get_correlator(self,name=name,mode=mode,**kwargs)
      else: raise ValueError("Unknown mode %r, expected DMRG or ED" % mode)




def get_density_spinless(self,**kwargs):
    """Return the electronic density, complex for T>0 and a non-Hermitian H"""
    out = correlator.profile_vevs(self,self.N[:self.ns],**kwargs) # "python" and v3
    return correlator.real_averages(self,out,**kwargs)








def get_density_fluctuation_spinless(self,**kwargs):
    """Return the electronic density"""
    d = self.get_density_spinless(**kwargs) # get the density
    d2 = correlator.profile_vevs(self,[self.N[i]*self.N[i]
            for i in range(self.ns)],**kwargs) # one sweep on "python" and v3
    return correlator.real_averages(self,d2,**kwargs)-d**2 # return density fluctuations





def get_density_spinful(self,**kwargs):
    """
    Return the density in each site, summing over spin channels
    """
    ds = self.get_density_spinless(**kwargs) # get density
    return np.array([ds[2*i]+ds[2*i+1] for i in range(len(ds)//2)])






def get_magnetization_spinful(self,**kwargs):
    """Return the magnetization (mx,my,mz) of every orbital of a spinful
    fermionic chain, as an array of shape (norbitals,3).

    Orbital i occupies the two interleaved spinless sites 2i (up) and
    2i+1 (down), so with z = <Cdag_{2i} C_{2i+1}> = <cdag_up c_dn>,

        <Sx_i> = <(cdag_up c_dn + cdag_dn c_up)/2> = Re z
        <Sy_i> = <(-i cdag_up c_dn + i cdag_dn c_up)/2> = Im z
        <Sz_i> = (n_up - n_dn)/2

    (<cdag_dn c_up> is the conjugate of z on a state, the two operators
    being each other's dagger.) This matches Spinful_Fermionic_Chain's own
    Sx/Sy/Sz MultiOperators exactly.
    """
    pairsxc = [(2*i,2*i+1) for i in range(self.ns//2)]
    in_sz = "Sz" in (getattr(self,"conserved_sector",None) or {})
    if in_sz:
        # cdag_up c_dn changes Sz by one, so in an Sz sector (mode="ED"
        # only on this chain) <Sx> and <Sy> are exact zeros; the charge
        # tables of the spinless sites do not carry Sz, so
        # correlator.sector_part cannot tell
        xc = np.zeros(len(pairsxc),dtype=np.complex128)
    else:
        xc = np.array(self.get_correlator_spinless(pairs=pairsxc,
                name="cdc",**kwargs))
    mx = xc.real # get mx
    my = xc.imag # get my
    if kwargs.get("T",0.) and not in_sz:
        # e^{-H/T} of a non-Hermitian H is not Hermitian, and the two
        # averages are then not conjugate
        xd = np.array(self.get_correlator_spinless(
                pairs=[(j,i) for (i,j) in pairsxc],name="cdc",**kwargs))
        mx,my = [correlator.real_averages(self,x,**kwargs)
                for x in ((xc+xd)/2.,(xd-xc)*0.5j)]
    ds = self.get_density_spinless(**kwargs) # get density
    mz = (np.array([ds[2*i]-ds[2*i+1] for i in range(len(ds)//2)]))/2.
    return np.array([mx,my,mz]).T # return magnetization








def get_onsite_pairing_spinful(self,**kwargs):
    """
    Return the expectation value of the onsite pairing
    """
    pairs = [(2*i,2*i+1) for i in range(self.ns//2)]
    # an exact zero in a conserved Nf sector (correlator.sector_part)
    return correlator.profile_vevs(self,[self.C[i]*self.C[j]
            for (i,j) in pairs],**kwargs)


def get_pairing_spinless(self,pairs=[[]],**kwargs):
    """
    Return the expectation value of the onsite pairing
    """
    cs = self.get_correlator_spinless(pairs=pairs,
            name="cc",**kwargs)
    return cs





def get_density_fluctuation_spinful(self,**kwargs):
    """Return the electronic density"""
    d = self.get_density(**kwargs) # total density
    d2 = correlator.profile_vevs(self,[Ni*Ni for Ni in self.Ntot],
            **kwargs) # one sweep on "python" and v3

    return correlator.real_averages(self,d2,**kwargs)-d**2 # return density fluctuations

