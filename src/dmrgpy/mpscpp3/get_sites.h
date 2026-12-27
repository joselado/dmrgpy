// Port of mpscpp2/get_sites.h to the ITensor v3 API.
//
// Site-type code convention is unchanged from v2 (see chain_session.h's
// Chain constructor / manybodychain.py's callers): 2=spin-1/2, 0=spinless
// fermion, 1=spinful fermion (Hubbard), 3=spin-1, 4=spin-3/2, 5=spin-2,
// 6=spin-5/2, -1=Z2, -2=Z3, -3=Z4. Boson is a *range* of codes, 102..199,
// v3-only (mpscpp2/pyitensor still only understand the single 104 code):
// code = 100+dim, dim being the local Hilbert space dimension (dmrgpy's
// own "maxnb" convention, see bosonchain.py's Bosonic_Chain) so 104 is
// the original fixed 4-level site and e.g. 108 is an 8-level site. This
// generalizes BosonFourSite's fixed dim=4 to an arbitrary MaxOcc=dim-1
// (see extra/bosonfour.h) so DMRG can actually honor a non-default
// maxnb instead of silently truncating to dim 4 regardless of what the
// Python layer requested.
//
// Class-name changes vs v2: SpinlessSite/HubbardSite are v3's own
// deprecated-but-supported aliases for FermionSite/ElectronSite (same
// operator names, see mpscpp3/ITensor/itensor/mps/sites/{fermion,electron}.h);
// SpinTwoSite is v3's own stock class (itensor/mps/sites/spintwo.h) with the
// same operator names/values dmrgpy's v2-only extra/spintwo.h had; the
// IQIndex-based read() path uses Index/dim() instead of IQIndex/.m().
//
// By default every site is built with ConserveQNs=false, and the opt-in
// sector mode below (SpinX(site_types,conserved), reached from Python via
// Many_Body_Chain.set_conserved_sector) is the only thing that changes
// that. The default isn't a v2/v3 API
// difference to paper over -- it reproduces a real v2 *behavior*: v2's
// Chain::gs_energy() seeds dmrg() from a plain default-constructed
// "MPS(sites_)" with no InitState, which in v2's IQIndex-based MPS ends up
// with ordinary (non-QN) auxiliary link indices, so despite every site
// being built from a QN-carrying IQIndex, the actual DMRG run v2 performs
// is an *unconstrained* search of the full Hilbert space, not one pinned to
// whatever total-Sz/particle-number sector a specific starting product
// state would fix. Verified directly against the compiled v2 extension: a
// Heisenberg chain plus a strong field favors a fully-polarized ground
// state (total Sz = N/2, not 0), and v2's gs_energy() finds exactly that
// energy -- something only possible without a fixed QN sector. v3's own
// "MPS(sites_)" with no InitState instead leaves every site tensor
// completely unallocated (a hard error the moment anything tries to
// contract it, not a silently-wrong-sector result like v2's), so simply
// not passing an InitState isn't an option at all in v3; building sites
// with ConserveQNs=false and starting from MPS(InitState(sites_)) (see
// chain_session.h's default_mps()) is what actually reproduces v2's
// unconstrained-search behavior, at the cost of the QN block-sparsity
// speedup -- a real perf/memory tradeoff of this backend, not a bug.
//
// Sector mode (opt-in) turns the QNs back on for a chain whose caller
// *wants* the search confined -- "the ground state at exactly N=6
// particles", "at total Sz=0". Note default_mps()'s own comment about
// DMRG being "stuck at the product energy no matter how large a noise
// term" is a statement about the *all-first-basis-state* start it was
// measured with, NOT about QN mode: that state (all spins up) is the
// unique state of its own Sz=N/2 sector, so of course no amount of noise
// moves it, and its energy is the correct answer for that sector.
// Measured directly on a 12-site Heisenberg chain: QN sites started from
// a Neel state, or from a sum of random in-sector product states,
// converge to -5.142090632836, the exact same energy the ordinary
// dense/randomMPS path finds. Whether sector mode is also faster depends
// on the size of the solve -- block sparsity scales, the per-block
// bookkeeping that buys it does not. Measured through dmrgpy on
// Heisenberg chains: 0.6x (i.e. slower) at n=20/maxdim=60, 2.0x at
// n=40/maxdim=100, 4.2x at n=60/maxdim=200.

#include <set>
#include <stdexcept>
#include <string>
#include <vector>


// The conserved quantities a given site-type code is able to carry, spelled
// the way ITensor's own site headers name them (see
// ITensor/itensor/mps/sites/{spinhalf,spinone,spintwo,fermion,electron}.h and
// extra/{spinthreehalf,spinfivehalf,bosonfour}.h). An empty list means the
// site type carries no additive charge: the parafermion sites (Z2/Z3/Z4) have
// the clock charge of site_named_charges() below only.
std::vector<std::string> inline
site_qn_names(int type_code)
    {
    if(type_code==0) return {"Nf"}; // spinless fermion
    if(type_code==1) return {"Nf","Sz"}; // Hubbard: independently selectable
    if(type_code>=2 && type_code<=6) return {"Sz"}; // spin-1/2 .. spin-5/2
    if(type_code>100 && type_code<200) return {"Nb"}; // boson, dim=code-100
    return {}; // Z2/Z3/Z4
    }


// The same for one site of a chain that stores spinful electrons on spinless
// modes: `spin` is +1 on a mode that holds an up electron, -1 on a down one,
// 0 where there is no label. A labelled mode carries Sz next to Nf.
std::vector<std::string> inline
site_qn_names(int type_code, int spin)
    {
    auto out = site_qn_names(type_code);
    if(type_code==0 && spin!=0) out.push_back("Sz");
    return out;
    }


// The charges a sector asks for by name, next to those of site_qn_names():
// "Pf" the fermion parity (0 even, 1 odd) and "T" the clock charge of a
// parafermion site, with ITensor's own names, "Nexc" the number of
// excitations (the bosons, the steps of a spin from its lowest state and the
// up electrons), "Pb" its parity, and "Ps" the parity of the spins and the up
// electrons alone. The same table as _MODQN of pyitensor/sites.
std::vector<std::string> inline
site_named_charges(int type_code, int spin)
    {
    if(type_code==0 && spin==0) return {"Pf"};
    if(type_code==0 || type_code==1) return {"Pf","Ps","Pb","Nexc"};
    if(type_code>=2 && type_code<=6) return {"Ps","Pb","Nexc"};
    if(type_code>100 && type_code<200) return {"Pb","Nexc"};
    if(type_code<=-1 && type_code>=-3) return {"T"};
    return {};
    }


// Whether `name` is one of them, and the modulus of a charge on a site of
// this type, 0 for one that adds up.
bool inline
is_named_charge(std::string const& name)
    {
    return name=="Pf" || name=="T" || name=="Ps" || name=="Pb" || name=="Nexc";
    }

int inline
charge_modulus(std::string const& name, int type_code)
    {
    if(name=="Pf" || name=="Ps" || name=="Pb") return 2;
    if(name=="T" && type_code<=-1 && type_code>=-3) return 1-type_code; // Z2/Z3/Z4
    return 0;
    }


// The value of any charge in basis state `st` (from 1) of one site, 0 for a
// charge that the site does not carry.
int inline
site_charge(int type_code, int spin, std::string const& name, int st)
    {
    int up = 0, dn = 0; // electrons of a fermion site
    if(type_code==0) { up = (st==2 && spin>=0); dn = (st==2 && spin<0); }
    if(type_code==1) { up = (st==2 || st==4); dn = (st==3 || st==4); } // Emp, Up, Dn, UpDn
    bool is_spin = type_code>=2 && type_code<=6;
    bool is_boson = type_code>100 && type_code<200;
    if(name=="Nf") return up+dn;
    if(name=="Pf") return (up+dn)%2;
    if(name=="Nb") return is_boson ? st-1 : 0;
    if(name=="T") return type_code<0 ? st-1 : 0;
    if(name=="Sz")
        {
        if(is_spin) return type_code+1-2*st; // highest Sz first
        return (type_code==0 && spin==0) ? 0 : up-dn;
        }
    if(type_code==0 && spin==0) return 0; // a mode with no spin
    int n = is_spin ? type_code-st : up;
    if(name=="Ps") return n%2;
    if(is_boson) n = st-1;
    if(name=="Pb") return n%2;
    if(name=="Nexc") return n;
    return 0;
    }


// A spinless fermion mode with a spin label, conserving those of Nf, Pf and
// Sz that appear in `conserved` (Pf is not set next to Nf, which fixes it):
// the occupied state has Nf=1, Pf=1 and Sz=spin, in 2*Sz units. Basis order and operators are those of FermionSite, whose own
// "OddEvenUpDown" flag is not used, since it always conserves both and reads
// the spin off the parity of the site number, which a chain that also holds
// spin sites does not follow.
SpinlessSite inline
labelled_fermion_site(int i, int spin, std::set<std::string> const& conserved)
    {
    bool nf = conserved.count("Nf")>0;
    bool sz = conserved.count("Sz")>0;
    bool pf = conserved.count("Pf")>0;
    auto ts = TagSet("Site,Fermion");
    ts.addTags("n="+str(i));
    if(nf && sz) return SpinlessSite(Index(QN({"Sz",0},{"Nf",0,-1}),1,
                                           QN({"Sz",spin},{"Nf",1,-1}),1,Out,ts));
    if(pf && sz) return SpinlessSite(Index(QN({"Sz",0},{"Pf",0,-2}),1,
                                           QN({"Sz",spin},{"Pf",1,-2}),1,Out,ts));
    if(pf) return SpinlessSite(Index(QN({"Pf",0,-2}),1,QN({"Pf",1,-2}),1,Out,ts));
    if(sz) return SpinlessSite(Index(QN({"Sz",0}),1,QN({"Sz",spin}),1,Out,ts));
    if(nf) return SpinlessSite(Index(QN({"Nf",0,-1}),1,QN({"Nf",1,-1}),1,Out,ts));
    return SpinlessSite(Index(2,ts));
    }


// Spin and boson sites can take the charge zero in every state.
bool inline
can_be_neutral(int type_code)
    {
    return (type_code>=2 && type_code<=6) || (type_code>100 && type_code<200);
    }


// The index of a spin or boson site of a chain that conserves only charges
// of the other sites (Nf alone on a chain of electrons and spins, Nb or Sz
// alone on one of bosons and spins): one block of charge zero, so that every
// operator of the site conserves the sector. With the parity Pb, one block per
// state with its own parity.
Index inline
neutral_index(int i, int type_code, std::set<std::string> const& conserved)
    {
    static const char* names[] = {"S=1/2","S=1","S=3/2","S=2","S=5/2"};
    bool boson = type_code>100;
    int d = boson ? type_code-100 : type_code;
    auto ts = TagSet("Site");
    ts.addTags(boson ? "Boson="+str(d) : std::string(names[type_code-2]));
    ts.addTags("n="+str(i));
    if(conserved.count("Pb"))
        {
        auto blocks = Index::qnstorage(d);
        for(int st=1;st<=d;++st)
            blocks[st-1] = QNInt(QN({"Pb",site_charge(type_code,0,"Pb",st),-2}),1);
        return Index(std::move(blocks),Out,ts);
        }
    auto q = QN();
    if(conserved.count("Nf")) q = QN({"Nf",0,-1});
    else if(conserved.count("Pf")) q = QN({"Pf",0,-2});
    else if(conserved.count("Nb")) q = QN({"Nb",0});
    else q = QN({"Sz",0});
    return Index(q,d,Out,ts);
    }


// Whether a sector needs named_index(): the charges by name that the stock
// sites do not have, but for the parity Pb alone of bosons and spins, which
// neutral_index() has.
bool inline
needs_named_index(std::vector<int> const& site_types,
                  std::set<std::string> const& conserved)
    {
    if(conserved.count("Ps") || conserved.count("Nexc")) return true;
    if(!conserved.count("Pb")) return false;
    if(conserved.size()>1) return true;
    for(int t : site_types) if(t==0 || t==1) return true; // an up electron counts
    return false;
    }


// The index of a site with every charge of `conserved` (at most four, the
// size of a QN), zero for those that the site does not carry: one block per
// run of basis states with equal charges, in the order of the dense site,
// whose tags it takes.
Index inline
named_index(Index const& dense, int type_code, int spin,
            std::set<std::string> const& conserved)
    {
    auto blocks = Index::qnstorage();
    for(int st=1;st<=dim(dense);++st)
        {
        auto q = QN();
        for(auto const& name : conserved)
            {
            int m = charge_modulus(name,type_code);
            q.addNum(QNum(QNName(name.c_str()),site_charge(type_code,spin,name,st),
                          name=="Nf" ? -1 : name=="Pf" ? -2 : m>0 ? m : 1));
            }
        if(!blocks.empty() && blocks.back().first==q) ++blocks.back().second;
        else blocks.push_back(QNInt(q,1));
        }
    return Index(std::move(blocks),Out,tags(dense));
    }


// The Args that build one site of `type_code` conserving exactly those of
// its own quantities that appear in `conserved`, and nothing else. Passing a
// `conserved` that shares no name with site_qn_names(type_code) yields a
// dense (ConserveQNs=false) site -- a SiteSet mixing dense and QN indices is
// not something ITensor supports, so Chain::set_conserved_sector() rejects
// that combination up front and this is only a backstop. The stock fermion
// site conserves the parity "Pf" alone with ConserveNf=false.
//
// The one non-obvious case is the Hubbard site with ConserveNf=false (i.e.
// "Sz" requested alone): electron.h then keeps a fermion-parity QN ("Pf")
// alongside Sz rather than dropping to Sz only. That is strictly more
// conservation than was asked for, but it is conservation every legitimate
// fermionic Hamiltonian already respects -- including the pairing terms that
// break Nf, which is exactly when a caller would ask for Sz alone.
Args inline
site_qn_args(int type_code, std::set<std::string> const& conserved)
    {
    bool nf = conserved.count("Nf")>0;
    bool sz = conserved.count("Sz")>0;
    bool nb = conserved.count("Nb")>0;
    bool pf = conserved.count("Pf")>0;
    if(type_code==0) return Args("ConserveQNs",nf||pf,"ConserveNf",nf);
    if(type_code==1) return Args("ConserveQNs",nf||sz||pf,"ConserveNf",nf,"ConserveSz",sz);
    if(type_code<0) return Args("ConserveQNs",conserved.count("T")>0);
    if(type_code>=2 && type_code<=6) return Args("ConserveQNs",sz,"ConserveSz",sz);
    if(type_code>100 && type_code<200) return Args("ConserveQNs",nb,"MaxOcc",type_code-101);
    return Args("ConserveQNs",false);
    }


class SpinX : public SiteSet
    {
    public:


    SpinX(Args const& args = Args::global());

    // Build directly from in-memory per-site type codes, with no file I/O
    // at all (same type-code convention as the sites.in-based constructor
    // below). This is what the in-process Chain session (chain_session.h)
    // uses instead of writing/reading sites.in + sites.sites.
    SpinX(std::vector<int> const& site_types);

    // Same, but with quantum-number conservation turned on for the named
    // quantities ("Nf", "Sz", "Nb", "Pf", "T", "Ps", "Pb", "Nexc" -- see
    // site_qn_names() and site_named_charges() for which site type offers
    // which). Sector mode only; every other constructor
    // builds dense (ConserveQNs=false) sites exactly as before.
    // `spins` is empty, or one label per site (labelled_fermion_site()).
    SpinX(std::vector<int> const& site_types, std::set<std::string> const& conserved,
          std::vector<int> const& spins = {});


    void
    read(std::istream& s);

    };


void inline SpinX::
read(std::istream& s)
    {
    int N = itensor::read<int>(s);
    if(N > 0)
        {
        auto store = SiteStore(N);
        ifstream sfile; // file to read
        sfile.open("sites.in"); // file with the coupling
	int N2 = 0;
        sfile >> N2; // read the number of sites from file
        auto sites = SiteStore(N); // get an empty list of sites
	int nm = 0; // initialize
        for(int j = 1; j <= N; ++j)
            {
            auto I = Index{}; // generate an identity for this index
            sfile >> nm ; // read the label of the site from sites.in
            I.read(s); // read the site from sites.sites
	    cout << "Reading site from sites.sites "<< nm << endl ;
	    cout << "Read from sites.sites "<< I << endl ;
            if(nm == 3) store.set(j,SpinOneSite(I));
            else if (nm==0) store.set(j,SpinlessSite(I)); // use fermions
            else if(nm == 1) store.set(j,HubbardSite(I));
            else if(nm == 2) store.set(j,SpinHalfSite(I));
            else if(nm == 4) store.set(j,SpinThreeHalfSite(I));
            else if(nm == 5) store.set(j,SpinTwoSite(I));
            else if(nm == 6) store.set(j,SpinFiveHalfSite(I));
            else if(nm == -2) store.set(j,Z3Site(I));
            else if(nm == -3) store.set(j,Z4Site(I));
            else if(nm == -1) store.set(j,Z2Site(I));
            else if(nm > 100 && nm < 200) store.set(j,BosonFourSite(I)); // dim baked into serialized Index I
            else throw std::invalid_argument(tinyformat::format("SpinX cannot read index of size %d",nm));
            }
	sfile.close() ;
        init(std::move(store));
        }
    }

//} //namespace itensor







inline SpinX::
SpinX(Args const& args)
    {
    ifstream sfile; // file to read
    sfile.open("sites.in"); // file with the coupling
    int N, nm;
    sfile >> N; // read the number of sites and number of projections
    auto sites = SiteStore(N); // get an empty list of sites
    for (int i=1;i<=N;i++)  {
      sfile >> nm ; // read the name of that site
      cout << "Reading  " << nm << endl; // record this
      if (nm==2) sites.set(i,SpinHalfSite({"SiteNumber=",i,"ConserveQNs=",false})); // use spin=1/2
      else if (nm==0) sites.set(i,SpinlessSite({"SiteNumber=",i,"ConserveQNs=",false})); // use fermions
      else if (nm==1) sites.set(i,HubbardSite({"SiteNumber=",i,"ConserveQNs=",false})); // use spinful fermions
      else if (nm==3) sites.set(i,SpinOneSite({"SiteNumber=",i,"ConserveQNs=",false})); // use spin=1
      else if (nm==4) sites.set(i,SpinThreeHalfSite(i,{"ConserveQNs",false})); // use spin=3/2
      else if (nm==5) sites.set(i,SpinTwoSite({"SiteNumber=",i,"ConserveQNs=",false})); // use spin=2
      else if (nm==6) sites.set(i,SpinFiveHalfSite(i,{"ConserveQNs",false})); // use spin=5/2
      else if (nm>100 && nm<200) sites.set(i,BosonFourSite(i,{"ConserveQNs",false,"MaxOcc",nm-101})); // Boson, dim=nm-100
      else if (nm==(-2)) sites.set(i,Z3Site({"SiteNumber=",i,"ConserveQNs=",false})); // use Z3
      else if (nm==(-3)) sites.set(i,Z4Site(i,{"ConserveQNs",false})); // use Z4
      else if (nm==(-1)) sites.set(i,Z2Site(i,{"ConserveQNs",false})); // use Z2
      else throw std::invalid_argument(tinyformat::format("no site of code %d",nm));
    } ;
    sfile.close(); // close file

    SiteSet::init(std::move(sites));
    }


inline SpinX::
SpinX(std::vector<int> const& site_types)
    {
    int N = site_types.size();
    auto sites = SiteStore(N); // get an empty list of sites
    for (int i=1;i<=N;i++)  {
      int nm = site_types.at(i-1); // read the name of that site
      if (nm==2) sites.set(i,SpinHalfSite({"SiteNumber=",i,"ConserveQNs=",false})); // use spin=1/2
      else if (nm==0) sites.set(i,SpinlessSite({"SiteNumber=",i,"ConserveQNs=",false})); // use fermions
      else if (nm==1) sites.set(i,HubbardSite({"SiteNumber=",i,"ConserveQNs=",false})); // use spinful fermions
      else if (nm==3) sites.set(i,SpinOneSite({"SiteNumber=",i,"ConserveQNs=",false})); // use spin=1
      else if (nm==4) sites.set(i,SpinThreeHalfSite(i,{"ConserveQNs",false})); // use spin=3/2
      else if (nm==5) sites.set(i,SpinTwoSite({"SiteNumber=",i,"ConserveQNs=",false})); // use spin=2
      else if (nm==6) sites.set(i,SpinFiveHalfSite(i,{"ConserveQNs",false})); // use spin=5/2
      else if (nm>100 && nm<200) sites.set(i,BosonFourSite(i,{"ConserveQNs",false,"MaxOcc",nm-101})); // Boson, dim=nm-100
      else if (nm==(-2)) sites.set(i,Z3Site({"SiteNumber=",i,"ConserveQNs=",false})); // use Z3
      else if (nm==(-3)) sites.set(i,Z4Site(i,{"ConserveQNs",false})); // use Z4
      else if (nm==(-1)) sites.set(i,Z2Site(i,{"ConserveQNs",false})); // use Z2
      else throw std::invalid_argument(tinyformat::format("no site of code %d",nm));
    } ;

    SiteSet::init(std::move(sites));
    }


// Sector mode: same site-type codes, but each site built conserving those of
// its own quantum numbers named in `conserved` (see site_qn_args() above).
inline SpinX::
SpinX(std::vector<int> const& site_types, std::set<std::string> const& conserved,
      std::vector<int> const& spins)
    {
    int N = site_types.size();
    auto sites = SiteStore(N); // get an empty list of sites
    if (needs_named_index(site_types,conserved))
        {
        auto dense = SpinX(site_types);
        for (int i=1;i<=N;i++)
            {
            int nm = site_types.at(i-1);
            auto I = named_index(dense(i),nm,spins.empty() ? 0 : spins.at(i-1),conserved);
            if (nm==0) sites.set(i,SpinlessSite(I));
            else if (nm==1) sites.set(i,HubbardSite(I));
            else if (nm==2) sites.set(i,SpinHalfSite(I));
            else if (nm==3) sites.set(i,SpinOneSite(I));
            else if (nm==4) sites.set(i,SpinThreeHalfSite(I));
            else if (nm==5) sites.set(i,SpinTwoSite(I));
            else if (nm==6) sites.set(i,SpinFiveHalfSite(I));
            else if (nm>100 && nm<200) sites.set(i,BosonFourSite(I));
            else throw std::invalid_argument(tinyformat::format("SpinX: site type %d has none "
                                             "of these charges",nm));
            }
        SiteSet::init(std::move(sites));
        return;
        }
    for (int i=1;i<=N;i++)  {
      int nm = site_types.at(i-1); // type code of this site
      auto args = site_qn_args(nm,conserved); // which QNs this site keeps
      args.add("SiteNumber",i); // the stock ITensor sites read this out of Args;
                               // the extra/ ones take it positionally below
      if (nm==0 && !spins.empty() && spins.at(i-1)!=0)
          sites.set(i,labelled_fermion_site(i,spins.at(i-1),conserved));
      else if (can_be_neutral(nm) && !conserved.count(nm>100 ? "Nb" : "Sz"))
          {
          auto I = neutral_index(i,nm,conserved);
          if (nm==2) sites.set(i,SpinHalfSite(I));
          else if (nm==3) sites.set(i,SpinOneSite(I));
          else if (nm==4) sites.set(i,SpinThreeHalfSite(I));
          else if (nm==5) sites.set(i,SpinTwoSite(I));
          else if (nm==6) sites.set(i,SpinFiveHalfSite(I));
          else sites.set(i,BosonFourSite(I));
          }
      else if (nm==2) sites.set(i,SpinHalfSite(args)); // spin=1/2
      else if (nm==0) sites.set(i,SpinlessSite(args)); // spinless fermions
      else if (nm==1) sites.set(i,HubbardSite(args)); // spinful fermions
      else if (nm==3) sites.set(i,SpinOneSite(args)); // spin=1
      else if (nm==4) sites.set(i,SpinThreeHalfSite(i,args)); // spin=3/2
      else if (nm==5) sites.set(i,SpinTwoSite(args)); // spin=2
      else if (nm==6) sites.set(i,SpinFiveHalfSite(i,args)); // spin=5/2
      else if (nm>100 && nm<200) sites.set(i,BosonFourSite(i,args)); // Boson, dim=nm-100
      else if (nm==(-2)) sites.set(i,Z3Site(args)); // Z3
      else if (nm==(-3)) sites.set(i,Z4Site(i,args)); // Z4
      else if (nm==(-1)) sites.set(i,Z2Site(i,args)); // Z2
      else throw std::invalid_argument(tinyformat::format("SpinX: site type %d has no conserved-sector "
                                    "support (see site_qn_names())",nm));
    } ;

    SiteSet::init(std::move(sites));
    }




auto generate_sites() { // function to generate the sites
    auto sites = SpinX() ; // read from file
    return sites ;
}



auto get_sites() { // function to get the sites
    auto sites = generate_sites() ;  // generate the sites
    // overwrite the sites
    if (check_task("gs_from_file")) readFromFile("sites.sites",sites);
    if (check_task("sites_from_file")) readFromFile("sites.sites",sites);
    cout << "Number of sites " << sites.N() << endl ;
    return sites ;
}


auto write_sites() { // function to get the sites
    auto sites = get_sites(); // Get the different sites
    writeToFile("sites.sites",sites); // write the sites
}



// Explicit cache replacing the previous hidden per-function statics.
// Same lifetime/semantics as before (populated on first use, reused for the
// rest of one mpscpp.x invocation), but named and resettable so a future
// persistent-process backend can give each independent chain/session its
// own instance instead of silently sharing this one across chains of
// different site-type composition.
struct SiteTypeCache
    {
    bool loaded = false; // whether sites.in has been read
    int N = 0; // number of sites
    std::vector<int> stypes; // site type code per site
    };

static SiteTypeCache site_type_cache;

void inline
reset_site_type_cache()
    {
    site_type_cache = SiteTypeCache(); // drop any cached site types
    }

int site_type(int index) {
    if (!site_type_cache.loaded) {
      ifstream sfile; // file to read
      int nm;
      sfile.open("sites.in"); // file with the sites
      sfile >> site_type_cache.N; // read the number of sites and number of projections
      site_type_cache.stypes.resize(site_type_cache.N); // resize the array
      for (int i=1;i<=site_type_cache.N;i++)  {
        sfile >> nm ; // read this spin
	site_type_cache.stypes.at(i-1) = nm ;// store
        }
      sfile.close() ;
      site_type_cache.loaded = true; // next time do not read
      };
    int out = site_type_cache.stypes.at(index); // get the value
    cout << index << " site is of type  " << out << endl ;
    return out ;
}
