from .manybodychain import Many_Body_Chain
from .spinchain import label2site
from .kondospectrumtk.kondomethod import KondoSpectrumMixin
from .kondoscreening import KondoScreeningMixin
from .esrstm import ESRSpectrumMixin

_fermion_labels = ("F", "f", "fermion", "Fermion")


def is_fermion_label(label):
    """Check if a mixed-chain site label denotes a spinful-fermion
    location (as opposed to a spin location)"""
    return label in _fermion_labels


def boson_levels(label):
    """The levels of a mode "B" (4) or "B6" (6), None for another label"""
    if label=="B": return 4 # as on SpinBoson_Chain
    if isinstance(label,str) and label[:1]=="B" and label[1:].isdigit() \
            and 2<=int(label[1:])<=99: return int(label[1:])
    return None


def get_site_label(label):
    """Classify a mixed-chain site label as "spin", "fermion" or "boson" """
    if is_fermion_label(label): return "fermion"
    elif boson_levels(label) is not None: return "boson"
    elif label in label2site: return "spin"
    else: raise ValueError("Unrecognized mixed-chain site label "+str(label))


class Mixed_Spin_Fermion_Chain(KondoSpectrumMixin,KondoScreeningMixin,
        ESRSpectrumMixin,Many_Body_Chain):
    """
    Chain mixing genuine spin sites and spinful-fermion locations in the
    same chain (e.g. for Kondo-lattice-like models coupling a literal
    local moment to a conduction-electron site, instead of the
    large-U two-fermion-site trick used by
    fermionchain.Spinful_Fermionic_Chain/spinfermionchain.py).

    `sitesin` is a list with one entry per logical location, each either
    a spin label recognized by spinchain.label2site ("1/2","1","3/2",...),
    a fermion marker ("F"/"f"/"fermion") or a boson mode ("B" with 4 levels,
    "B6" with 6), for electrons or spins coupled to phonons or photons. A fermion location is built,
    exactly like fermionchain.Spinful_Fermionic_Chain, as a pair of
    physical spinless-fermion (type-code 0) sites for the up/down
    channels; a spin label is a single physical site of the
    corresponding spin type. This reuses the existing C/Cdag/A/Adag/F
    operator vocabulary and multioperatortk/jordanwigner.py unchanged.

    Operator lists are indexed by *logical* location (length
    len(sitesin)), not by physical site (self.ns, which counts each
    fermion location twice) -- the same convention
    Spinful_Fermionic_Chain already uses for its own Sx/Sy/Sz/Cup/Cdn/...

    Sx/Sy/Sz are defined at every location: at a spin location they are
    the native spin operators, at a fermion location they are the usual
    spin-density bilinear (0.5*Cdagup*Cdn + h.c., etc, same formula as
    Spinful_Fermionic_Chain). The fermionic operators (Cup/Cdagup/Cdn/
    Cdagdn/Nup/Ndn/Ntot/Delta) are only meaningful at fermion locations
    and are set to the literal int 0 at spin locations (same masking
    pattern bosonchain.py::SpinBoson_Chain uses for its boson/spin mix).
    With a boson location the chain has N, A, Adag and the quadratures
    X = A + Adag and P = i(Adag - A) too, zero at the other locations. The
    Jordan-Wigner string is the identity on a boson, as on a spin. The
    itensor_version is then 3 or "python".

    For itensor_version=3, a Jordan-Wigner string that has to cross a
    spin location (e.g. a hopping term between two fermion locations
    with a spin location in between) is handled correctly because
    ITensor v3's SiteSet::op() (mpscpp3/ITensor/itensor/mps/siteset.h)
    resolves an unrecognized "F" request -- which is what a spin site
    receives, since it defines no "F" operator -- to the identity,
    rather than erroring; see tests/test_mixed_chain.py for a
    regression test exercising this directly. itensor_version=2 has no
    such fallback and hard-aborts the whole process on the same input,
    so it is rejected up front in __init__; this class only supports
    itensor_version in (3,"python","julia_live"). On "julia_live" the
    string is threaded by ITensorMPS, which puts an "F" on every site a
    fermionic term crosses, and mpsjulialive/sites_custom.jl defines that
    "F" as the identity on every spin site type.

    mode="ED" is exact diagonalization on the tensor product of the
    physical sites (edtk/mixededchain.py): a fermion mode is a two-state
    site, a spin S site has 2S+1 states, and C/Cdag carry the
    Jordan-Wigner string over the fermion modes to their left only, the
    same convention as the DMRG backends (F is the identity on a spin
    site). It is what itensor_version=3's automatic ns<3 fallback and
    "python"'s ns<2 fallback (mode.py) answer with. Checked in
    tests/test_mixed_chain_ed.py against Spin_Chain's and
    Spinful_Fermionic_Chain's own ED backends (all-spin and all-fermion
    sitesin, identical spectra), against the dense oracle
    tests/_dense_jw_reference.py, and against DMRG on both backends.

    Conserved sectors (set_conserved_sector): the total Sz (2*Sz units,
    spins and electrons together) and, when there is a fermion location,
    Nf. On DMRG an up mode carries Sz=+1 and a down mode Sz=-1 next to
    Nf (_site_spins), and a spin site carries Sz, so Sz alone and Nf with
    Sz are sectors on every backend with sectors. Nf alone is a sector on
    itensor_version=3 and "python", where a spin site takes the charge
    zero, and on mode="ED"; julia_live refuses it. With bosons Nb is a
    sector too, and so are the number of excitations Nexc and its parity Pb
    (SpinBoson_Chain; an up electron counts as one excitation).

    The Hamiltonian is built directly from
    Cup/Cdagup/Cdn/Cdagdn/Nup/Ndn/Ntot/Delta and Sx/Sy/Sz, as
    tests/test_mixed_chain.py, examples/fermion_models/mixed_spin_fermion_chain
    and examples/fermion_models/mixed_spin_fermion_chain_VS_ED do.
    """
    def __init__(self, sitesin, **kwargs):
        itensor_version = kwargs.get("itensor_version", None)
        if itensor_version is None:
            from .cppext import default_backend
            itensor_version = default_backend()
        if itensor_version not in (3, "python", "julia_live"):
            raise ValueError("Mixed_Spin_Fermion_Chain only supports "
                    "itensor_version in (3,'python','julia_live'), got "
                    +str(itensor_version)+" -- itensor_version=2 has no "
                    "fallback for a Jordan-Wigner string crossing a spin "
                    "site and hard-aborts the process (see this class's "
                    "docstring)")
        kinds = [get_site_label(s) for s in sitesin]
        if "boson" in kinds and itensor_version=="julia_live":
            raise NotImplementedError("Mixed_Spin_Fermion_Chain with boson "
                    "locations runs on itensor_version 3 and \"python\" and "
                    "with mode=\"ED\", not on \"julia_live\"")
        phys_types = [] # flat physical type-code list
        phys_index = [] # per logical location: int (spin) or (up,dn) tuple (fermion)
        for label, kind in zip(sitesin, kinds):
            if kind=="fermion":
                up = len(phys_types)
                phys_types.append(0)
                phys_types.append(0)
                phys_index.append((up, up+1))
            elif kind=="boson": # type code 100 + the number of levels
                phys_index.append(len(phys_types))
                phys_types.append(100+boson_levels(label))
            else: # spin
                i = len(phys_types)
                phys_types.append(label2site[label])
                phys_index.append(i)
        Many_Body_Chain.__init__(self, phys_types, **kwargs)
        self.kind = kinds # "spin", "fermion" or "boson" per location
        self.phys_index = phys_index
        # orbitals per logical location, for the one-sweep correlators
        self.site_cells = tuple(2 if k=="fermion" else 1 for k in kinds)
        self.use_ampo_hamiltonian = True # use ampo
        n = len(sitesin)
        # per-physical-site fermionic operators (only meaningful at the
        # physical sites belonging to a fermion location)
        Cp = [self.get_operator("C",i) for i in range(self.ns)]
        Cdagp = [self.get_operator("Cdag",i) for i in range(self.ns)]
        Np = [self.get_operator("N",i) for i in range(self.ns)]
        # Masked-out entries are real (numerically zero) MultiOperator
        # instances, not the literal int 0: a plain 0 would degrade to a
        # bare Python int the moment two masked entries at spin locations
        # get multiplied together (0*0==0, an int with none of
        # MultiOperator's API, e.g. no .get_dagger()), and would also
        # break vev() on a masked entry, since MultiOperator.obj2MO's
        # bare-number branch does not use the target vev name (see
        # multioperator.py). "0*self.Id" builds a fresh, independent,
        # properly-typed zero operator per list entry.
        self.Sx = [0 for i in range(n)]
        self.Sy = [0 for i in range(n)]
        self.Sz = [0 for i in range(n)]
        self.Cup = [0*self.Id for i in range(n)]
        self.Cdagup = [0*self.Id for i in range(n)]
        self.Cdn = [0*self.Id for i in range(n)]
        self.Cdagdn = [0*self.Id for i in range(n)]
        self.Nup = [0*self.Id for i in range(n)]
        self.Ndn = [0*self.Id for i in range(n)]
        self.Ntot = [0*self.Id for i in range(n)]
        self.Delta = [0*self.Id for i in range(n)]
        for loc in range(n):
            if kinds[loc]=="spin":
                i = phys_index[loc]
                self.Sx[loc] = self.get_operator("Sx",i)
                self.Sy[loc] = self.get_operator("Sy",i)
                self.Sz[loc] = self.get_operator("Sz",i)
            elif kinds[loc]=="boson":
                self.Sx[loc],self.Sy[loc],self.Sz[loc] = [0*self.Id
                                                          for _ in range(3)]
            else: # fermion
                up,dn = phys_index[loc]
                self.Cup[loc] = Cp[up]
                self.Cdagup[loc] = Cdagp[up]
                self.Cdn[loc] = Cp[dn]
                self.Cdagdn[loc] = Cdagp[dn]
                self.Nup[loc] = Np[up]
                self.Ndn[loc] = Np[dn]
                self.Ntot[loc] = Np[up] + Np[dn]
                self.Delta[loc] = 0.5*Cp[up]*Cp[dn]
                self.Sx[loc] = 0.5*Cdagp[up]*Cp[dn] + 0.5*Cdagp[dn]*Cp[up]
                self.Sy[loc] = -0.5*1j*Cdagp[up]*Cp[dn] + 1j*0.5*Cdagp[dn]*Cp[up]
                self.Sz[loc] = 0.5*Np[up] - 0.5*Np[dn]
        self.Si = [self.Sx, self.Sy, self.Sz]
        if "boson" in kinds:
            for name in ("N","A","Adag","X","P"):
                setattr(self,name,[self.get_operator(name,p) if k=="boson"
                        else 0*self.Id for k,p in zip(kinds,phys_index)])
        # up and down of each fermion location, the default operators of the
        # correlation matrices (fermionchain.electron_modes)
        up_dn = lambda up,dn: [o for k in range(n) if kinds[k]=="fermion"
                               for o in (up[k],dn[k])]
        self._electron_modes = None if "fermion" not in kinds else \
                (up_dn(self.Cup,self.Cdn),up_dn(self.Cdagup,self.Cdagdn))
        self.modes_per_site = 2 # of _electron_modes, on one location
    def SS(self,i,j):
        """Spin-spin coupling between two locations (either kind)"""
        return self.Sx[i]*self.Sx[j] + self.Sy[i]*self.Sy[j] + self.Sz[i]*self.Sz[j]
    def get_density(self,**kwargs):
        """The electron number of every location, zero at a spin"""
        from . import correlator
        return correlator.profile_vevs(self,self.Ntot,**kwargs).real
    def get_density_fluctuation(self,**kwargs):
        """<N^2>-<N>^2 of the electrons of every location, zero at a spin"""
        from . import correlator
        d2 = correlator.profile_vevs(self,[N*N for N in self.Ntot],**kwargs)
        return d2.real - self.get_density(**kwargs)**2
    def get_onsite_pairing(self,**kwargs):
        """<c_{i up} c_{i dn}> of every location, zero at a spin"""
        from . import correlator
        return correlator.profile_vevs(self,[u*d for u,d in
                zip(self.Cup,self.Cdn)],**kwargs)
    def get_charge_gap(self,**kwargs):
        """E0(N+d) - E0(N), the energy to add d electrons (d=1 by default)
        to the ground state next to the moments, with the keywords of
        Fermionic_Chain.get_charge_gap (gap.charge_gap). In a sector with
        Sz the lowest total Sz that d electrons reach is taken."""
        from . import gap
        return gap.charge_gap(self,sum(self.Ntot),
                2*self.kind.count("fermion"),**kwargs)
    def get_two_particle_density_matrix(self,**kwargs):
        """<c_i^dag c_j^dag c_l c_k> of the electrons, with the pairs i<j as
        rows and k<l as columns, see
        Fermionic_Chain.get_two_particle_density_matrix. The modes are the
        up and the down electron of each fermion location."""
        from .entropytk.correlationentropy import \
                get_highorder_correlation_matrix
        return get_highorder_correlation_matrix(self,**kwargs)
    def get_magnetization(self,**kwargs):
        """(<Sx>,<Sy>,<Sz>) of every location, the spin of a spin site and
        the electron spin of a fermion location, as an array (n,3)"""
        from . import correlator
        m = correlator.profile_vevs(self,self.Sx+self.Sy+self.Sz,**kwargs)
        return m.real.reshape(3,len(self.Sx)).T
    def get_gr(self,**kwargs):
        """(es, G^R_ij(w)), the retarded Green's function of the electrons
        (fermionchain.get_gr). i and j count two modes per location, 2k the
        up and 2k+1 the down electron of the fermion location k"""
        from .fermionchain import get_gr
        return get_gr(self,**kwargs)
    def setup_julia(self,**kwargs):
        if "boson" in self.kind:
            raise NotImplementedError("Mixed_Spin_Fermion_Chain with boson "
                    "locations does not run on \"julia_live\"")
        return Many_Body_Chain.setup_julia(self,**kwargs)
    def setup_cpp(self,version=3):
        """Switch the C++ DMRG backend -- only version=3 is supported
        here (see this class's docstring)."""
        if version!=3:
            raise ValueError("Mixed_Spin_Fermion_Chain only supports "
                    "itensor_version=3, got "+str(version))
        Many_Body_Chain.setup_cpp(self,version)
    def get_ED_obj(self):
        """The ED object (edtk/mixededchain.py) on this chain's physical
        sites, built once and cached until the next restart()"""
        if self.has_ED_obj: return self.ED_obj
        from .edtk.mixededchain import MixedSpinFermionED
        ed = MixedSpinFermionED(self.sites)
        ed.hamiltonian = self.hamiltonian
        ed._electron_modes = self._electron_modes # C of the electrons
        ed.modes_per_site,ed.kind = self.modes_per_site,self.kind
        self._apply_sector_to_ed(ed) # conserved sector, if any
        self.ED_obj = ed
        self.has_ED_obj = True
        return self.ED_obj
    def get_sector_charge_operators(self):
        """Total Sz in 2*Sz units (2 Sz on a spin site, Nup-Ndn on a fermion
        location) and, when the chain has a fermion location, the electron
        number Nf. With a boson location also the boson number Nb and the
        number of excitations Nexc. All are diagonal in the ED product
        basis."""
        sz = 0*self.Id
        for loc in range(len(self.kind)):
            if self.kind[loc]=="spin": sz = sz + 2*self.Sz[loc]
            elif self.kind[loc]=="fermion":
                sz = sz + self.Nup[loc] + (-1)*self.Ndn[loc]
        out = {"Sz":sz} if set(self.kind)!={"boson"} else dict()
        if "fermion" in self.kind: out["Nf"] = sum(self.Ntot)
        if "boson" in self.kind:
            out["Nb"] = sum(self.N)
            if len(out)>1: out["Nexc"] = self._excitations()
        return out
    def _excitations(self):
        """The bosons, the steps of every spin from its lowest state and the
        up electrons"""
        steps = sum(self.N)
        for k,p in enumerate(self.phys_index):
            if self.kind[k]=="fermion": steps = steps + self.Nup[k]
            elif self.kind[k]=="spin":
                steps = steps + self.Sz[k] + 0.5*(self.sites[p]-1)*self.Id
        return steps
    def get_modular_charge_operators(self):
        """Pf and Ps as on every chain, and with a boson location the parity
        Pb of the number of excitations"""
        out = Many_Body_Chain.get_modular_charge_operators(self)
        if "boson" in self.kind: out["Pb"] = (2,self._excitations())
        return out
    def _site_spins(self):
        """+1 and -1 on the up and down mode of every fermion location, 0
        on a spin site; None without fermion locations"""
        if "fermion" not in self.kind: return None
        out = [0]*self.ns
        for kind,p in zip(self.kind,self.phys_index):
            if kind=="fermion": out[p[0]],out[p[1]] = 1,-1
        return tuple(out)
    def _ed_only_quantum_numbers(self):
        """Nf without Sz on a chain with both kinds of locations on
        julia_live, whose spin sites carry Sz only; nothing otherwise"""
        if self.itensor_version in (3,"python"): return set()
        sector = getattr(self,"conserved_sector",None) or {}
        if len(set(self.kind))==2 and set(sector)=={"Nf"}: return {"Nf"}
        return set()
    def _apply_conserved_sector(self):
        """Nf alone on a chain with both kinds of locations never reaches
        a julia_live session: on a chain pinned to mode="ED" the ED object targets
        it alone, otherwise it is refused here with what to do instead."""
        sector = self.conserved_sector or {}
        if not sector or not hasattr(self,"kind") or self.mode=="ED" \
                or len(self._ed_only_quantum_numbers())==0:
            return Many_Body_Chain._apply_conserved_sector(self)
        raise NotImplementedError(
            "conserved sector %s: a spin site of julia_live carries Sz and "
            "no Nf, so a chain with spin and fermion locations cannot hold a "
            "sector of Nf alone there. Use itensor_version=3 or \"python\", "
            "fix Sz too, "
            "set_conserved_sector(Nf=...,Sz=...), when the Hamiltonian "
            "conserves it, or pin the chain to mode=\"ED\". The dynamical "
            "correlators with submode=\"KPM\", \"TD\" or \"CVM\" need no "
            "sector."%(dict(sector),))
