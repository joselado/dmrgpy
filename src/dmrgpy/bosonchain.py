import numpy as np
import scipy.linalg as lg
from .pyfermion import mbfermion
from .algebra import algebra
from .manybodychain import Many_Body_Chain
from .pyboson import boson
from . import correlator
from . import multioperator
from .kondospectrumtk.kondomethod import KondoSpectrumMixin
from .esrstm import ESRSpectrumMixin
from .spinreaders import SpinReadersMixin


# The only boson site mpscpp2 (ITensor v2) knows is ITensor's own
# BosonFourSite, spelled as the site-type code 104 (mpscpp2/get_sites.h).
# Anything else falls through to that header's Error(), and ITensor's
# Error() calls abort(), so a non-default maxnb on that backend used to
# take the whole interpreter down with SIGABRT before any Python code
# could see it. The check therefore has to happen here, before the
# session is built -- nothing thrown from C++ is catchable.
V2_BOSON_DIM = 4 # the single local dimension itensor_version=2 supports


def _check_backend_supports_maxnb(version,maxnb):
    """Raise before a session is built for a (backend, local dimension)
    combination the backend cannot represent. maxnb entries that are None
    belong to non-bosonic sites and are skipped."""
    dims = [m for m in maxnb if m is not None]
    if version!=2: return # every other backend builds an arbitrary dimension
    bad = sorted(set(m for m in dims if m!=V2_BOSON_DIM))
    if len(bad)==0: return
    # mode="ED" is not offered as a way out: a constructor keyword takes
    # effect after the session is built, as if assigned afterwards, so
    # Bosonic_Chain(..., itensor_version=2, mode="ED") reaches this check
    # all the same
    raise ValueError(
        "itensor_version=2 only implements the fixed %d-level boson site "
        "(ITensor's BosonFourSite), but this chain asks for local boson "
        "dimension(s) %s. Use itensor_version=3 or itensor_version="
        "\"python\", which build a boson site of the requested dimension "
        "(and run by exact diagonalization under mode=\"ED\" as well)."
        %(V2_BOSON_DIM,str(bad)))


class Bosonic_Chain(Many_Body_Chain):
    """Bosonic Hamiltonian. maxnb is the local dimension of the sites, one
    number for all of them or a list with one entry per site"""
    def __init__(self,n,maxnb=None,**kwargs):
        if maxnb is None: maxnb = 4 # maximum # of bosons
        if np.ndim(maxnb)==0: maxnb = [maxnb]*n # the same on every site
        elif len(maxnb)!=n:
            raise ValueError("maxnb has length %d, but n=%d sites were requested"%(len(maxnb),n))
        bad = [m for m in maxnb if isinstance(m, bool) or
               int(m) != m or not 1 <= m <= 99]
        if bad: # the site code is 100 + dim, so a dimension outside
            # 1..99 is another site type, and v3 aborts the process on it
            raise ValueError("maxnb holds the local dimension of each site, "
                             "an integer from 1 to 99, got %s" % (bad,))
        maxnb = [int(m) for m in maxnb]
        self.maxnb = maxnb # local Hilbert space dimension of each site
        # Boson type codes are 100+dim (see mpscpp3/get_sites.h), so the
        # DMRG session actually gets a site of the requested dimension
        # instead of always the fixed 4-level BosonFourSite. This works on
        # itensor_version=3, on "python" (pyitensor/sites/boson.py builds
        # an arbitrary-dimension site) and under mode="ED"; mpscpp2 and
        # the Julia backend only understand the plain 104 code, and v2 is
        # refused outright in initialize() below rather than aborting the
        # process inside ITensor. See docs/user_guide.md.
        Many_Body_Chain.__init__(self,[100+m for m in maxnb],**kwargs)
        self.use_ampo_hamiltonian = True # use ampo
        self.N = [self.get_operator("N",i) for i in range(self.ns)]
        self.A = [self.get_operator("A",i) for i in range(self.ns)]
        self.Adag = [self.get_operator("Adag",i) for i in range(self.ns)]
        # the quadratures X = A + Adag and P = i(Adag - A)
        self.X = [self.get_operator("X",i) for i in range(self.ns)]
        self.P = [self.get_operator("P",i) for i in range(self.ns)]
        for i,m in enumerate(maxnb):
            # these are zero on a site of one level, and the ITensor of v3
            # without any element stops the process in the hopping
            if m==1: self.A[i] = self.Adag[i] = self.X[i] = self.P[i] = \
                    0*self.N[i]
        # occupation-number projectors N0..N{maxnb[i]-1}, per site
        self.D = [[self.get_operator("N"+str(k),i) for k in range(self.maxnb[i])]
                   for i in range(self.ns)]
        # D0..D3 convenience aliases, kept for backwards compatibility,
        # only defined when every site actually has >=4 levels
        if all(m>=4 for m in self.maxnb):
            self.D0 = [self.D[i][0] for i in range(self.ns)]
            self.D1 = [self.D[i][1] for i in range(self.ns)]
            self.D2 = [self.D[i][2] for i in range(self.ns)]
            self.D3 = [self.D[i][3] for i in range(self.ns)]
    def initialize(self,**kwargs):
        """Build the backend session, refusing a (backend, local
        dimension) pair the backend cannot represent first. This hook
        covers both routes onto such a pair: itensor_version=2 passed to
        the constructor (Many_Body_Chain.__init__ calls initialize) and
        setup_cpp(version=2) on an existing chain (which does too)."""
        if self.mode=="ED": return # no session is built at all, nothing to check
        _check_backend_supports_maxnb(self.itensor_version,self.maxnb)
        return Many_Body_Chain.initialize(self,**kwargs)
    def get_density(self,**kwargs):
        """Return the average boson occupation in each site"""
        out = correlator.profile_vevs(self,self.N[:self.ns],**kwargs) # "python" and v3
        return correlator.real_averages(self,out,**kwargs)
    def get_density_fluctuation(self,**kwargs):
        """Return the occupation-number fluctuations <N^2>-<N>^2 in each site"""
        d = self.get_density(**kwargs) # get the density
        d2 = correlator.profile_vevs(self,[self.N[i]*self.N[i]
                for i in range(self.ns)],**kwargs) # one sweep on "python" and v3
        return correlator.real_averages(self,d2,**kwargs)-d**2
    def get_charge_gap(self,**kwargs):
        """E0(N+d) - E0(N), the energy to add d bosons (d=1 by default) to
        the ground state, with the keywords of
        Fermionic_Chain.get_charge_gap (gap.charge_gap)"""
        from . import gap
        return gap.charge_gap(self,sum(self.N),
                sum(m-1 for m in self.maxnb),charge="Nb",**kwargs)
    def get_sector_charge_operators(self):
        """A bosonic chain conserves the total boson number"""
        return {"Nb":sum(self.N)}
    def get_modular_charge_operators(self):
        """The parity Pb of the number of bosons"""
        return {"Pb":(2,sum(self.N))}
    def get_ED_obj(self):
        """Return the associated ED object"""
        # Same has_ED_obj/ED_obj caching protocol every other chain class
        # uses (see Fermionic_Chain.get_ED_obj): restart() clears the
        # flag, and set_hamiltonian()/set_conserved_sector() both call
        # restart(), so the cached object can never outlive the
        # Hamiltonian it was built for. Without it every single
        # vev(...,mode="ED") rebuilt the sparse operator dictionary and
        # redid the full ground-state solve.
        if self.has_ED_obj: # if the ED object has been computed
            return self.ED_obj # return the stored object
        else:
            # the cap of 10000 states is on what the ED object builds:
            # the full space without a sector, the sector with one
            out = boson.bosonchain(self.maxnb)
            out.hamiltonian = self.hamiltonian
            self._apply_sector_to_ed(out) # conserved sector, if any
            self.ED_obj = out # store object
            self.has_ED_obj = True # set to True
            return self.ED_obj


from .spinchain import get_site as get_site_spin
from .spinchain import label2site as spin_label2site

# boson site labels accepted by SpinBoson_Chain. "B" is the historical
# spelling and means the default 4-level site; "B<k>" names the local
# dimension explicitly (so "B4" == "B", and "B6" is a 6-level site).
BOSON_LABELS = "\"B\" (4 levels) or \"B<k>\" for a k-level site, e.g. B4, B6"


def get_site(label,maxnb=None):
    """Site-type code for one label of a SpinBoson_Chain. maxnb, when
    given, is the local dimension asked for at this position and applies
    only to bosonic labels (a spin label carries its own dimension)."""
    out = get_site_spin(label) # get the spin site
    if out is None: # this is not a spin, try a boson
        dim = None
        if label=="B": dim = 4 # historical spelling, the default site
        elif isinstance(label,str) and label.startswith("B") and label[1:].isdigit():
            dim = int(label[1:]) # "B4", "B6", ... names the dimension
        if dim is None:
            raise ValueError("unknown site label "+repr(label)+"; this "
                    "chain accepts the spin labels "
                    +str(sorted(k for k in spin_label2site if isinstance(k,str)))
                    +" and the boson labels "+BOSON_LABELS)
        if maxnb is not None: dim = maxnb # an explicit maxnb wins
        if dim<2:
            raise ValueError("a boson site needs at least 2 levels, got "
                    +repr(dim))
        return 100+dim # boson type code, see mpscpp3/get_sites.h
    if maxnb is not None:
        raise ValueError("maxnb was given for site label "+repr(label)
                +", which is a spin site and carries its own dimension; "
                "pass None at that position")
    return out # otherwise


def is_boson(n):
    """Check if a certain site is a boson"""
    if 1<n<10: return False # nope, this is a spin
    elif 101<n<200: return True # yes
    else:
        raise ValueError("unrecognized site type code "+repr(n))

class SpinBoson_Chain(KondoSpectrumMixin,ESRSpectrumMixin,SpinReadersMixin,
        Many_Body_Chain):
    """Bosons and spins. The tip of get_kondo_spectrum and get_esr_spectrum
    is on a spin site. maxnb is the local dimension of the boson sites, one
    number for all of them or a list with None at the spin sites"""
    def __init__(self,sitesin,n=None,maxnb=None,**kwargs):
        if n is not None and n!=len(sitesin):
            # n is redundant -- sitesin already gives the length -- and it
            # used to be accepted and dropped on the floor
            raise ValueError("n=%d contradicts the %d site labels given"
                    %(n,len(sitesin)))
        if np.ndim(maxnb)==0: # None, or the same on every boson site
            maxnb = [maxnb if get_site_spin(s) is None else None
                     for s in sitesin]
        elif len(maxnb)!=len(sitesin):
            raise ValueError("maxnb has length %d, but %d site labels were "
                    "given; pass one entry per site (None at the spin "
                    "sites)"%(len(maxnb),len(sitesin)))
        sites = [get_site(sitesin[i],maxnb[i]) for i in range(len(sitesin))]
        # local boson dimension per site, None at the spin sites -- this
        # is what initialize()'s backend check and get_ED_obj() read, and
        # it is set before Many_Body_Chain.__init__ because that calls
        # initialize()
        self.maxnb = [sites[i]-100 if is_boson(sites[i]) else None
                      for i in range(len(sites))]
        Many_Body_Chain.__init__(self,sites,**kwargs) # initialize
        self.use_ampo_hamiltonian = True # use ampo
        self.N = [self.get_operator("N",i) for i in range(self.ns)]
        self.A = [self.get_operator("A",i) for i in range(self.ns)]
        self.Adag = [self.get_operator("Adag",i) for i in range(self.ns)]
        self.X = [self.get_operator("X",i) for i in range(self.ns)]
        self.P = [self.get_operator("P",i) for i in range(self.ns)]
        self.Sx = [self.get_operator("Sx",i) for i in range(self.ns)]
        self.Sy = [self.get_operator("Sy",i) for i in range(self.ns)]
        self.Sz = [self.get_operator("Sz",i) for i in range(self.ns)]
        # occupation-number projectors per site, empty at the spin sites
        self.D = [[self.get_operator("N"+str(k),i)
                   for k in range(self.maxnb[i])] if self.maxnb[i] is not None
                  else [] for i in range(self.ns)]
        # now depurate the operators
        for i in range(self.ns): # loop over sites
            if is_boson(sites[i]): # for bosonic sites
                self.Sx[i] = 0 # set to zero
                self.Sy[i] = 0 # set to zero
                self.Sz[i] = 0 # set to zero
            else: # for spin sites
                self.N[i] = 0 # set to zero
                self.A[i] = 0 # set to zero
                self.Adag[i] = 0 # set to zero
                self.X[i] = 0 # set to zero
                self.P[i] = 0 # set to zero
        # D0..D3 convenience aliases, kept for backwards compatibility.
        # 0 at a spin site, as the other per-site operators are, and only
        # defined when every boson site actually has >=4 levels.
        if all(m is None or m>=4 for m in self.maxnb):
            for k in range(4):
                setattr(self,"D"+str(k),
                        [self.D[i][k] if self.maxnb[i] is not None else 0
                         for i in range(self.ns)])
    def get_density(self,**kwargs):
        """The average number of bosons of every site, zero at a spin"""
        out = correlator.profile_vevs(self,[0.*self.Id if m is None else N
                for N,m in zip(self.N,self.maxnb)],**kwargs)
        return correlator.real_averages(self,out,**kwargs)
    def get_density_fluctuation(self,**kwargs):
        """<N^2>-<N>^2 of the bosons of every site, zero at a spin"""
        d2 = correlator.profile_vevs(self,[0.*self.Id if m is None else N*N
                for N,m in zip(self.N,self.maxnb)],**kwargs)
        return correlator.real_averages(self,d2,**kwargs) \
                - self.get_density(**kwargs)**2
    def get_charge_gap(self,**kwargs):
        """E0(N+d) - E0(N), the energy to add d bosons (d=1 by default) next
        to the spins, as Bosonic_Chain.get_charge_gap"""
        from . import gap
        return gap.charge_gap(self,multioperator.msum(self.N),
                sum(m-1 for m in self.maxnb if m is not None),
                charge="Nb",**kwargs)
    def initialize(self,**kwargs):
        """See Bosonic_Chain.initialize -- same backend check, same reason."""
        if self.mode=="ED": return # no session is built at all
        _check_backend_supports_maxnb(self.itensor_version,self.maxnb)
        return Many_Body_Chain.initialize(self,**kwargs)
    def get_sector_charge_operators(self):
        """The total boson number Nb of the boson sites and the total Sz of
        the spin sites, in 2*Sz units, each when the chain has such sites,
        and with both kinds of sites the number of excitations Nexc, the
        bosons and the steps of the spins from their lowest state. The
        exchange S+ A + S- Adag conserves only this one."""
        out = dict()
        if any(m is not None for m in self.maxnb):
            out["Nb"] = multioperator.msum(self.N)
        if any(m is None for m in self.maxnb):
            out["Sz"] = 2*multioperator.msum(self.Sz)
        if len(out)==2: out["Nexc"] = self._excitations()
        return out
    def _excitations(self):
        """The number of excitations: the bosons, and the steps of every
        spin from its lowest state"""
        return multioperator.msum([self.N[i] if m is not None
                 else self.Sz[i] + 0.5*(self.sites[i]-1)*self.Id
                 for i,m in enumerate(self.maxnb)])
    def get_modular_charge_operators(self):
        """The parity Pb of the number of excitations. A coupling Sx (A+Adag)
        conserves it, where neither Nb nor Sz is conserved. Ps is that of the
        spins alone."""
        out = Many_Body_Chain.get_modular_charge_operators(self)
        if any(m is not None for m in self.maxnb):
            out["Pb"] = (2,self._excitations())
        return out
    def get_ED_obj(self):
        """Return the associated ED object"""
        # same caching protocol as Bosonic_Chain.get_ED_obj above
        if self.has_ED_obj: # if the ED object has been computed
            return self.ED_obj # return the stored object
        else:
            out = boson.SpinBosonChain(self.sites)
            out.hamiltonian = self.hamiltonian
            self._apply_sector_to_ed(out) # conserved sector, if any
            self.ED_obj = out # store object
            self.has_ED_obj = True # set to True
            return self.ED_obj
