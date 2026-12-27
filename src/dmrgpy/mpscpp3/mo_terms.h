// Port of mpscpp2/mo_terms.h to the ITensor v3 API. The only actual change
// is toMPO(): v2 had a single-tensor-type-vs-QN-tensor-type template
// (toMPO<ITensor>(...)) because ITensor and IQTensor were distinct C++
// types; v3 merged them into one ITensor type (QN blocks live on the Index
// itself now), so toMPO() is no longer templated at all.
//
// In-memory replacement for the "ampotk" file format (get_ampo_operator.h +
// the generated extra/ampotk/ampotk.h switch). A MultiOperator on the
// Python side is already exactly a list of (coefficient, [(opname,site),...])
// terms (see multioperator.py's MultiOperator.op) -- this is the same shape,
// just handed over as in-memory objects instead of being serialized to text
// and reparsed. Builds directly on ITensor's own AutoMPO::add(HTerm)/
// HTerm::add(name,site) API, which the old ampotk switch was already calling
// indirectly through the "ampo += coef,name,site,..." accumulator syntax --
// no 99-way-switch code generation is needed at all.

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <set>
#include <string>
#include <vector>

struct OpFactor
    {
    std::string name;
    int site; // 1-based, matching ITensor's AutoMPO/HTerm convention
    };

struct MOTerm
    {
    Cplx coef;
    std::vector<OpFactor> factors;
    };

// -- "Sy" elimination: build a *real*-valued MPO whenever the operator
// actually is real ------------------------------------------------------
//
// ITensor's toMPO() (autompo.cc's svdMPO) picks real-valued MPO tensors
// only when every AutoMPO *coefficient* is real -- but the per-site
// operator matrices go in unexamined, and "Sy" is purely imaginary
// (spinhalf.h et al. set +-0.5i). So the textbook dmrgpy Heisenberg
// Hamiltonian, Sx.Sx + Sy.Sy + Sz.Sz with coefficient 1, produces a
// *complex* MPO even though the operator it represents is real in the Sz
// basis. Everything downstream then inherits that: DMRG's ground state
// comes out complex, and every later applyMPO/sum/inner runs in complex
// arithmetic (zgemm, 4 real multiplies per element) for no reason at all.
// Measured directly on an L=30 S=1/2 Heisenberg chain at bond dimension
// 50 -- the KPM Chebyshev recursion's own working point -- against the
// identical Hamiltonian written with S+/S- instead:
//
//     applyMPO   0.316 s (complex)  vs  0.072 s (real)   4.4x
//     sum(MPS)   0.104 s            vs  0.035 s          3.0x
//     inner      5.5e-3 s           vs  1.7e-3 s         3.2x
//
// Sy always appears an even number of times in a real Hamiltonian, and
// Sy = (S+ - S-)/(2i) exactly (any spin S, not just 1/2), so such a term
// can be expanded into 2^k products of the *real* operators S+/S- with a
// real overall coefficient -- i^(even) is real. Sx = (S+ + S-)/2 is
// expanded in the same pass, not because Sx is complex (it isn't) but
// because doing both is what lets AutoMPO see the exact cancellation
// Sx.Sx + Sy.Sy = (S+.S- + S-.S+)/2: expanding Sy alone leaves S+S+/S-S-
// strings that don't cancel and *grow* the MPO bond dimension (5 -> 6),
// eating much of the win.
//
// This is a representation change only -- the operator, and hence every
// number dmrgpy reports, is mathematically identical. It is applied only
// when all of the following hold (otherwise the terms are used verbatim):
//
//   * some term actually contains an "Sy" (nothing to gain otherwise),
//   * every coefficient is already real (a genuinely complex coefficient
//     makes the MPO complex regardless),
//   * every term has an *even* number of "Sy" factors (an odd one is a
//     genuinely imaginary operator -- e.g. a bare <Sy> observable -- and
//     must stay complex),
//   * no term carries more than MAX_XY_FACTORS Sx/Sy factors (the
//     expansion is 2^k terms; this bounds it at 16),
//   * every site carrying an Sx/Sy factor actually defines "S+"/"S-".
//
// The last check is what keeps this away from site types where an
// "imaginary" operator is not a spin at all (Z3/Z4 clock operators, whose
// complexity is genuine and irremovable) -- those never define S+/S-.
// SiteSet::op() throws ITError for an unrecognized name, so the probe is a
// real try/catch, not a name whitelist that would silently rot as site
// types are added.

// Process-global opt-out, for tests that want to prove the rewritten and
// verbatim paths agree numerically (see bindings.cc's
// set_realify_spin_terms). On by default -- it is a pure speedup.
inline bool&
realify_spin_terms_enabled()
    {
    static bool enabled = true;
    return enabled;
    }

namespace motermsdetail {

constexpr int MAX_XY_FACTORS = 4; // 2^4 = 16 expanded terms, worst case

// One (coefficient, operator-name) alternative in the expansion of a
// single Sx/Sy factor.
struct XYPiece { Cplx coef; char const* name; };

inline bool
site_has_ladder_ops(SiteSet const& sites, int site)
    {
    try { sites.op("S+",site); sites.op("S-",site); }
    catch(...) { return false; }
    return true;
    }

// Whether the Sy-elimination rewrite is both worthwhile and safe for this
// particular term list -- see the comment block above for each condition.
inline bool
should_realify(SiteSet const& sites, std::vector<MOTerm> const& terms)
    {
    if (!realify_spin_terms_enabled()) return false;
    bool any_sy = false;
    std::set<int> xy_sites;
    for (auto const& term : terms)
        {
        if (term.coef.imag() != 0.0) return false;
        int n_sy = 0, n_xy = 0;
        for (auto const& f : term.factors)
            {
            if (f.name=="Sy") { ++n_sy; ++n_xy; xy_sites.insert(f.site); }
            else if (f.name=="Sx") { ++n_xy; xy_sites.insert(f.site); }
            }
        if (n_sy % 2 != 0) return false;
        if (n_xy > MAX_XY_FACTORS) return false;
        if (n_sy > 0) any_sy = true;
        }
    if (!any_sy) return false;
    for (auto site : xy_sites)
        if (!site_has_ladder_ops(sites,site)) return false;
    return true;
    }

// Sx = (S+ + S-)/2, Sy = (S+ - S-)/(2i) = -i/2 S+ + i/2 S-.
inline std::vector<XYPiece>
expansion_of(std::string const& name)
    {
    if (name=="Sx")
        return {{Cplx(0.5,0.0),"S+"},{Cplx(0.5,0.0),"S-"}};
    return {{Cplx(0.0,-0.5),"S+"},{Cplx(0.0,0.5),"S-"}};
    }

} // namespace motermsdetail

// -- term-list normalization for conserved-sector (QN) mode --------------
//
// Both functions below exist for chain_session.h's set_conserved_sector():
// with QN-carrying site indices, a term whose operator string does not
// conserve the sector's quantum numbers is not merely wrong, it *aborts the
// process* (either inside SiteSet::op() building something like "Sx", or
// inside AutoMPO's own QN basis construction with "Index does not contain
// given QN block") rather than raising anything catchable. So sector mode
// has to normalize and inspect a term list before AutoMPO ever sees it.
//
// The textbook dmrgpy Heisenberg Hamiltonian is exactly why normalization,
// not just inspection, is needed: written as Sx.Sx + Sy.Sy + Sz.Sz it
// conserves Sz, but term by term it does not -- the S+S+ and S-S- strings
// only disappear once the Sx and Sy expansions are added together. Confirmed
// directly: handing AutoMPO both halves and letting them cancel numerically
// still aborts, because the automaton basis is built before any cancellation
// happens.

// The term with its factors in ascending site order (defined below)
MOTerm inline sort_by_site(MOTerm const& t);

namespace motermsdetail {

// A term on Sx and Sy of many sites may expand into this many strings.
constexpr int MAX_STRINGS = 1<<17;

// <a|O|b> of a one-site operator, as M[a*d+b]
inline std::vector<Cplx>
one_site_matrix(SiteSet const& sites, std::string const& name, int site)
    {
    auto s = sites(site);
    int d = dim(s);
    auto T = sites.op(name,site);
    std::vector<Cplx> M(d*d);
    for (int a=1;a<=d;a++)
    for (int b=1;b<=d;b++) M[(a-1)*d+b-1] = eltC(T,s=b,prime(s)=a);
    return M;
    }

inline std::vector<Cplx>
matmul(std::vector<Cplx> const& A, std::vector<Cplx> const& B, int d)
    {
    std::vector<Cplx> C(d*d,Cplx(0.,0.));
    for (int a=0;a<d;a++)
    for (int b=0;b<d;b++)
    for (int c=0;c<d;c++) C[a*d+c] += A[a*d+b]*B[b*d+c];
    return C;
    }

inline double
largest(std::vector<Cplx> const& A)
    {
    double x = 0.;
    for (auto const& z : A) x = std::max(x,std::abs(z));
    return x;
    }

// A spin: S+ joins every state to the next one. An electron site has S+
// too, between two of its four states.
inline bool
is_spin_site(SiteSet const& sites, int site)
    {
    if (!site_has_ladder_ops(sites,site)) return false;
    int d = dim(sites(site));
    auto M = one_site_matrix(sites,"S+",site);
    for (int k=0;k+1<d;k++) if (std::abs(M[k*d+k+1])<1e-12) return false;
    return true;
    }

// The string S+^m Sz^k, or S-^|m| Sz^k for m<0
struct SpinString { Cplx coef; int m; int k; };

// The product of the operators `names` on one spin site as such strings
// (multioperatortk/charge.py's _spin_strings): the part of the matrix that
// raises by m is S+^m p(Sz), with one polynomial p of degree below d-|m|.
inline std::vector<SpinString>
spin_strings(SiteSet const& sites, int site, std::vector<std::string> const& names)
    {
    int d = dim(sites(site));
    std::vector<Cplx> M(d*d,Cplx(0.,0.));
    for (int a=0;a<d;a++) M[a*d+a] = Cplx(1.,0.);
    double size = 1.;
    for (auto const& nm : names)
        {
        auto A = one_site_matrix(sites,nm,site);
        M = matmul(M,A,d);
        size *= std::max(largest(A),1e-300);
        }
    auto Sz = one_site_matrix(sites,"Sz",site);
    std::vector<SpinString> out;
    for (int m=-d+1;m<d;m++)
        {
        auto S = one_site_matrix(sites,m>0 ? "S+" : "S-",site);
        std::vector<Cplx> L(d*d,Cplx(0.,0.));
        for (int a=0;a<d;a++) L[a*d+a] = Cplx(1.,0.);
        for (int r=0;r<std::abs(m);r++) L = matmul(L,S,d);
        std::vector<double> z; // Sz of the states that S+^m does not kill
        std::vector<Cplx> x;   // p(Sz) on them
        double top = 0.;
        for (int a=0;a<d;a++)
        for (int b=0;b<d;b++)
            if (std::abs(L[a*d+b])>1e-12)
                {
                z.push_back(Sz[b*d+b].real());
                x.push_back(M[a*d+b]/L[a*d+b]);
                top = std::max(top,std::abs(M[a*d+b]));
                }
        int n = int(z.size());
        if (top<=1e-14*size) continue; // rounding of the product
        // the coefficients of p, by divided differences and then the
        // expansion of the Newton form in powers of Sz
        for (int j=1;j<n;j++)
            for (int i=n-1;i>=j;--i) x[i] = (x[i]-x[i-1])/(z[i]-z[i-j]);
        std::vector<Cplx> p(n,Cplx(0.,0.));
        for (int i=n-1;i>=0;--i)
            {
            for (int k=n-1;k>=1;--k) p[k] = p[k-1]-z[i]*p[k];
            p[0] = x[i]-z[i]*p[0];
            }
        std::vector<double> w(n,0.);
        for (int k=0;k<n;k++)
            for (double zi : z) w[k] = std::max(w[k],std::pow(std::abs(zi),k));
        double big = 0.;
        for (int k=0;k<n;k++) big = std::max(big,std::abs(p[k])*w[k]);
        for (int k=0;k<n;k++)
            if (std::abs(p[k])*w[k]>1e-13*big) out.push_back(SpinString{p[k],m,k});
        }
    return out;
    }

// The terms with the factors of every spin site multiplied into one matrix
// and written in the strings of spin_strings(), so that equal operators are
// spelled the same whatever the number of Sx and Sy on a site.
inline std::vector<MOTerm>
reduce_spin_terms(SiteSet const& sites, std::vector<MOTerm> const& terms)
    {
    std::map<int,bool> spin;
    std::vector<MOTerm> out;
    for (auto const& written : terms)
        {
        auto t = sort_by_site(written);
        MOTerm start; start.coef = t.coef;
        std::vector<MOTerm> partial = {start};
        for (size_t a=0;a<t.factors.size();)
            {
            int site = t.factors[a].site;
            std::vector<std::string> names;
            for (;a<t.factors.size() && t.factors[a].site==site;++a)
                if (t.factors[a].name!="Id") names.push_back(t.factors[a].name);
            if (names.empty()) continue;
            if (!spin.count(site)) spin[site] = is_spin_site(sites,site);
            std::vector<MOTerm> options;
            if (spin[site])
                for (auto const& s : spin_strings(sites,site,names))
                    {
                    MOTerm o; o.coef = s.coef;
                    for (int r=0;r<std::abs(s.m);r++)
                        o.factors.push_back(OpFactor{s.m>0 ? "S+" : "S-",site});
                    for (int r=0;r<s.k;r++) o.factors.push_back(OpFactor{"Sz",site});
                    options.push_back(o);
                    }
            else
                {
                MOTerm o; o.coef = Cplx(1.,0.);
                for (auto const& nm : names) o.factors.push_back(OpFactor{nm,site});
                options.push_back(o);
                }
            if (partial.size()*options.size()>size_t(MAX_STRINGS))
                throw std::invalid_argument(tinyformat::format("Conserved-sector mode: a term with "
                      "Sx or Sy on many sites expands into more than %d strings of definite "
                      "charge; write it with S+ and S-, or clear the sector",MAX_STRINGS));
            std::vector<MOTerm> grown;
            grown.reserve(partial.size()*options.size());
            for (auto const& p : partial)
                for (auto const& o : options)
                    {
                    auto g = p;
                    g.coef *= o.coef;
                    g.factors.insert(g.factors.end(),o.factors.begin(),o.factors.end());
                    grown.push_back(g);
                    }
            partial = std::move(grown);
            }
        for (auto& p : partial)
            {
            if (p.factors.empty()) p.factors.push_back(OpFactor{"Id",1});
            out.push_back(p);
            }
        }
    return out;
    }

} // namespace motermsdetail

// Expand every Sx/Sy factor into its two S+/S- pieces, term by term. This is
// the same expansion build_ampo() performs inline below (and it is exact for
// any spin S), materialized as a plain MOTerm list so sector mode can combine
// and check the result first. Factors are replaced in place, so the surviving
// factor order -- which matters for non-commuting same-site products -- is
// untouched. Terms with no Sx/Sy factor, and factors on sites that define no
// S+/S- at all (Z3/Z4 clock operators, where "Sy" is not a spin ladder
// operator in the first place), pass through verbatim.
std::vector<MOTerm> inline
expand_xy_terms(SiteSet const& sites, std::vector<MOTerm> const& given)
    {
    // with many factors in one term, all terms are reduced first
    bool crowded = false;
    for (auto const& term : given)
        {
        int nxy = 0;
        for (auto const& f : term.factors) if (f.name=="Sx" || f.name=="Sy") ++nxy;
        if (nxy>motermsdetail::MAX_XY_FACTORS) crowded = true;
        }
    auto terms = crowded ? motermsdetail::reduce_spin_terms(sites,given) : given;
    std::vector<MOTerm> out;
    out.reserve(terms.size());
    for (auto const& term : terms)
        {
        std::vector<int> xy_pos; // indices into term.factors
        for (size_t k=0;k<term.factors.size();++k)
            {
            auto const& f = term.factors[k];
            if ((f.name=="Sx" || f.name=="Sy")
                && motermsdetail::site_has_ladder_ops(sites,f.site))
                xy_pos.push_back(int(k));
            }
        int nxy = int(xy_pos.size());
        if (nxy==0) { out.push_back(term); continue; }
        if (nxy>16) // of electrons, which reduce_spin_terms leaves as they are
            throw std::invalid_argument(tinyformat::format("Conserved-sector mode: a term carries %d Sx/Sy "
                  "factors of electrons, more than the 16 this expansion supports -- write it "
                  "with S+/S- instead",nxy));
        int ncomb = 1 << nxy;
        for (int mask=0;mask<ncomb;++mask)
            {
            MOTerm t;
            t.coef = term.coef;
            t.factors = term.factors;
            for (int b=0;b<nxy;++b)
                {
                auto pieces = motermsdetail::expansion_of(term.factors[xy_pos[b]].name);
                auto const& piece = pieces.at((mask>>b)&1);
                t.coef *= piece.coef;
                t.factors[xy_pos[b]].name = piece.name;
                }
            if (t.coef == Cplx(0.0,0.0)) continue;
            out.push_back(t);
            }
        }
    return out;
    }

// The term with its factors in ascending site order, factors of one site in
// the order they were written, by HTerm::add(): the coefficient takes a sign
// for every two fermionic factors (a name that starts with C) exchanged.
MOTerm inline
sort_by_site(MOTerm const& t)
    {
    auto before = [](OpFactor const& a, OpFactor const& b) { return a.site < b.site; };
    if (std::is_sorted(t.factors.begin(),t.factors.end(),before)) return t;
    HTerm h;
    h.coef = t.coef;
    for (auto const& f : t.factors) h.add(f.name,f.site);
    MOTerm out;
    out.coef = h.coef;
    out.factors.reserve(h.ops.size());
    for (auto const& st : h.ops) out.factors.push_back(OpFactor{st.op,st.i});
    return out;
    }

// Sum the coefficients of identical operator strings and drop the ones that
// cancel, keeping first-appearance order otherwise. The factors are sorted by
// site first (sort_by_site), so that Sx(i)Sy(j) and Sy(j)Sx(i) line up: in a
// Dzyaloshinskii-Moriya term the S+S+ and S-S- strings cancel only then. Two
// factors on one site are never exchanged.
std::vector<MOTerm> inline
combine_terms(std::vector<MOTerm> const& terms)
    {
    double maxabs = 0.0;
    for (auto const& t : terms) maxabs = std::max(maxabs,std::abs(t.coef));
    // relative to the largest coefficient present: an exact cancellation
    // leaves rounding dust, a genuinely small term does not.
    double tol = 1e-12*maxabs;
    using Key = std::vector<std::pair<std::string,int>>;
    std::map<Key,size_t> seen; // key -> index into out
    std::vector<MOTerm> out;
    out.reserve(terms.size());
    for (auto const& written : terms)
        {
        auto t = sort_by_site(written);
        Key key;
        key.reserve(t.factors.size());
        for (auto const& f : t.factors) key.emplace_back(f.name,f.site);
        auto it = seen.find(key);
        if (it==seen.end()) { seen.emplace(key,out.size()); out.push_back(t); }
        else out[it->second].coef += t.coef;
        }
    std::vector<MOTerm> kept;
    kept.reserve(out.size());
    for (auto const& t : out) if (std::abs(t.coef) > tol) kept.push_back(t);
    return kept;
    }


AutoMPO inline
build_ampo(SiteSet const& sites, std::vector<MOTerm> const& terms)
    {
    auto ampo = AutoMPO(sites);
    bool realify = motermsdetail::should_realify(sites,terms);
    for (auto const& term : terms)
        {
        if (!realify)
            {
            HTerm hterm;
            hterm.coef = term.coef;
            for (auto const& f : term.factors) hterm.add(f.name,f.site);
            ampo.add(hterm);
            continue;
            }
        // Expand this term over every Sx/Sy factor's two ladder-operator
        // alternatives, in place, so the surviving factor order (which
        // matters for non-commuting same-site products) is untouched.
        std::vector<int> xy_pos; // indices into term.factors
        for (size_t k=0;k<term.factors.size();++k)
            if (term.factors[k].name=="Sx" || term.factors[k].name=="Sy")
                xy_pos.push_back(int(k));
        int nxy = int(xy_pos.size());
        int ncomb = 1 << nxy;
        for (int mask=0;mask<ncomb;++mask)
            {
            HTerm hterm;
            Cplx coef = term.coef;
            std::vector<std::string> names;
            names.reserve(term.factors.size());
            for (auto const& f : term.factors) names.push_back(f.name);
            for (int b=0;b<nxy;++b)
                {
                auto pieces = motermsdetail::expansion_of(term.factors[xy_pos[b]].name);
                auto const& p = pieces.at((mask>>b)&1);
                coef *= p.coef;
                names[xy_pos[b]] = p.name;
                }
            // Even Sy count guarantees this; drop the residual rounding
            // dust so svdMPO's own is_real test (t.coef.imag() != 0.0,
            // an exact comparison) actually sees a real coefficient.
            coef = Cplx(coef.real(),0.0);
            if (coef == Cplx(0.0,0.0)) continue;
            hterm.coef = coef;
            for (size_t k=0;k<term.factors.size();++k)
                hterm.add(names[k],term.factors[k].site);
            ampo.add(hterm);
            }
        }
    return ampo;
    }

// -- unit scale for ITensor's absolute thresholds ------------------------
//
// Three numbers inside ITensor are absolute, calibrated for an operator of
// order one. svdMPO's truncate() (autompo.cc, at its default Cutoff=1E-13
// with doRelCutoff=false) normalizes the squared singular values by the
// largest one and divides the cutoff by it too, so the discarded weight is
// compared in absolute terms; that cutoff is read from Args ("Cutoff"),
// while the other two are hardcoded: svdMPO skips a coefficient below
// 1E-14 (isZero(coef,eps)), and davidson() (iterativesolvers.h) replaces a
// Krylov direction by a random vector once its residual is below 1E-10.
// A Hamiltonian written in small units hits
// both: a 6-site Heisenberg chain at J=4e-7 has lost both S+S-/S-S+
// channels of every bond to the first (the Neel energy, -1.25 against
// -2.4936 in units of J), and the same chain built exactly at J=1e-8
// still comes out 5.5e-6 off through the second (2026-09-25 audit,
// small-units). So an operator whose largest coefficient is below 1 is
// handed to ITensor multiplied by the power of two that brings it into
// [1,2), and the factor is taken back out afterwards. A power of two
// makes the scaling and the scale-back exact in floating point, and the
// SVD is homogeneous under it (every matrix svdMPO decomposes is exactly
// 2^k times the unscaled one, and so are its singular values, away from
// the underflow range where LAPACK rescales internally), so what changes
// is which side of the absolute thresholds a number falls on, which is
// the fix. It also keeps
// an exactly real coefficient exactly real, which svdMPO's is_real test
// and the realification in build_ampo() both rely on. At a largest
// coefficient of 1 or more, unit_scale_up() returns 1.0 and every caller
// takes the unscaled code path, byte for byte.
//
// What one scale per operator cannot cover: truncate() runs bond by bond,
// against that bond's own largest weight, so a bond whose strongest
// crossing term is far below the operator's largest coefficient still
// meets the absolute 1E-13, at any units. An O(1) energy offset or
// one-site field next to exchange below about 4e-7 of it is one such case
// ([vev(s*H+1)-1]/s read 1/3 of vev(H) at s=1e-7), a weak link J'=1e-7 in
// a J=1 chain another (it read 1/3 of itself); both are a property of the
// bond rather than of the units (2026-09-25 audit, small-units, repair).
// bond_cutoff_args() below covers them since 2026-11-14.
inline double
unit_scale_up(double cmax)
    {
    if (!(cmax > 0.0) || cmax >= 1.0) return 1.0;
    int e = 0;
    std::frexp(cmax,&e); // cmax in [2^(e-1),2^e), and e <= 0
    return std::ldexp(1.0,std::min(1-e,1000)); // cmax*up in [1,2)
    }

// The cutoff svdMPO is given, per bond (2026-11-14). svdMPO discards the
// channels of a bond whose squared singular values sum to less than an
// absolute Cutoff (1e-13 at unit scale), so a bond whose strongest term
// sits far below the largest coefficient lost its channels on every
// backend: a Wilson hopping below about 3e-7 of the unit of H (the depth
// floor of docs/new_methods/kondo_nrg_mps/README.md section 9), a weak
// link, a small H next to an O(1) term (the 2026-09-25 audit's open
// bond-local truncation). The vendored svdMPO is not edited; the Cutoff
// it gets is lowered by m^2 instead, floored at MPO_CUTOFF_FLOOR =
// (1e-14)^2, the square of ITensor's own coefficient skip. The terms are
// merged by operator string first, so a cancelling pair counts as what is
// left, and m is the smaller of two numbers, both relative to the largest
// coefficient: the strongest coefficient crossing the weakest bond, and
// the weakest multi-site coefficient below WEAK_TERM_TAU (and above the
// 1e-14 every term below which is skipped). The first covers a bond held
// by weak terms only; the second a weak term on a bond an O(1) term also
// crosses, a weak link in a ring, a small XY part on an Ising chain, a
// chain jumped by a strong coupling (2026-11-21 audit, finding 18). A
// term crosses the bonds from its bond_span_start() to its last site. An
// operator whose every crossed bond holds a term of the largest size, and
// with no term in the window, has m = 1 and keeps its Args exactly. The
// same rule is pyitensor/mpobuilder.py's _bond_cutoff_factor.
constexpr double MPO_CUTOFF_FLOOR = 1e-28;
constexpr double WEAK_TERM_TAU = 1e-5;

// Whether the factors of one site are Jordan-Wigner strings that cancel:
// every name one of the strings product2jw writes (F, Fup, Fdn, diagonal
// with entries +-1, so they commute and square to the identity), each an
// even number of times.
inline bool
bond_strings_cancel(std::vector<std::string> const& names)
    {
    for (auto const& nm : names)
        {
        if (nm != "F" && nm != "Fup" && nm != "Fdn") return false;
        if (std::count(names.begin(),names.end(),nm) % 2 != 0) return false;
        }
    return true;
    }

// The first site of a term for bond_cutoff_factor: its leftmost site whose
// factors are not strings cancelling in pairs. product2jw dresses every
// fermionic factor with its own string from site 1, and HTerm::add keeps
// every factor, so a parity-even term carries F_k F_k = 1 on every site
// left of its leftmost fermion; read from its first listed site, every
// hopping and every spin term of a native spinful chain crossed every bond
// to its left (2026-11-21 audit, finding 19). An odd number of strings on
// a site is a real string, so a parity-odd term still starts where its
// string starts. The same rule is pyitensor/mpobuilder.py's _span_start.
inline int
bond_span_start(SiteTermProd const& ops)
    {
    std::map<int,std::vector<std::string>> by_site; // ascending sites
    for (auto const& st : ops) by_site[st.i].push_back(st.op);
    for (auto const& kv : by_site)
        if (!bond_strings_cancel(kv.second)) return kv.first;
    return by_site.begin()->first; // every site cancels: the plain first site
    }

double inline
bond_cutoff_factor(AutoMPO const& ampo)
    {
    std::map<SiteTermProd,Cplx> merged;
    for (auto const& t : ampo.terms()) merged[t.ops] += t.coef;
    double cmax = 0.0;
    for (auto const& kv : merged) cmax = std::max(cmax,std::abs(kv.second));
    if (!(cmax > 0.0)) return 1.0;
    std::map<int,double> bmax; // bond b (sites b, b+1) -> strongest crossing |coef|
    double weak = 1.0; // weakest multi-site |coef|/cmax below WEAK_TERM_TAU
    for (auto const& kv : merged)
        {
        double c = std::abs(kv.second);
        if (c <= 1e-14*cmax || kv.first.size() < 2) continue;
        int lo = bond_span_start(kv.first), hi = lo;
        for (auto const& st : kv.first) hi = std::max(hi,st.i);
        if (hi <= lo) continue; // one site: it crosses no bond
        for (int b = lo; b < hi; ++b) { auto& v = bmax[b]; v = std::max(v,c); }
        if (c < WEAK_TERM_TAU*cmax) weak = std::min(weak,c/cmax);
        }
    double m = weak;
    for (auto const& kv : bmax) m = std::min(m,kv.second/cmax);
    return m*m;
    }

// args with svdMPO's Cutoff lowered by bond_cutoff_factor, or args itself.
Args inline
bond_cutoff_args(AutoMPO const& ampo, Args const& args)
    {
    double f = bond_cutoff_factor(ampo);
    if (!(f < 1.0)) return args;
    double base = args.getReal("Cutoff",1E-13);
    auto a = args;
    a.add("Cutoff",std::min(base,std::max(base*f,MPO_CUTOFF_FLOOR)));
    return a;
    }

// toMPO() with the operator at unit scale (see unit_scale_up() above).
// The scale is read from the AutoMPO ITensor actually sees, i.e. after
// build_ampo()'s realification, so the XX chain at J=1 (every coefficient
// 0.5 once written with S+/S-) takes the scaled path too. Reordering is
// not an issue: AutoMPO keeps its terms ordered by operator string alone
// (LessNoCoef), so the scaled copy holds the same terms in the same order.
//
// `up_out`, when given, receives the factor used. That is how a session
// reads its solver's scale (Chain::hscale_up_) from the same merged
// AutoMPO the MPO is built from: reading it from the raw term list instead
// ran dmrg() at the wrong scale whenever duplicate strings cancel -- s*H +
// Sz0 - Sz0 is exactly s*H, its MPO was built at unit scale, and its solve
// was 0.12 to 0.52 off at s=1e-10 (2026-09-25b audit, finding 28).
MPO inline
to_mpo_unit(AutoMPO const& ampo, Args const& args = Args::global(),
            double* up_out = nullptr)
    {
    double cmax = 0.0;
    for (auto const& t : ampo.terms()) cmax = std::max(cmax,std::abs(t.coef));
    double up = unit_scale_up(cmax);
    if (up_out) *up_out = up;
    auto bargs = bond_cutoff_args(ampo,args);
    if (up==1.0) return toMPO(ampo,bargs);
    auto scaled = AutoMPO(ampo.sites());
    for (auto t : ampo.terms()) { t.coef *= up; scaled.add(t); }
    auto W = toMPO(scaled,bargs);
    W *= 1.0/up; // exact: multiplies one tensor's elements by 2^-k
    return W;
    }

// A name that is diagonal in the basis of its site, as canonical.py's
// is_diagonal(): N3 is the projector on three bosons.
bool inline
is_diagonal_name(std::string const& name)
    {
    static std::set<std::string> const names{"Id","Z","Sz","N","density","Nup",
        "Ndn","Ntot","Nupdn","F","Fup","Fdn"};
    if (names.count(name)) return true;
    return name.size()>1 && name[0]=='N'
           && name.find_first_not_of("0123456789",1)==std::string::npos;
    }

// `up_out`: the unit-scale factor the MPO was built at, see to_mpo_unit().
MPO inline
build_mpo(SiteSet const& sites, std::vector<MOTerm> const& terms, int mpomaxm,
          double* up_out = nullptr)
    {
    auto ampo = build_ampo(sites,terms);
    if (mpomaxm<5) mpomaxm = 5000; // default, mirrors get_ampo_operator.h
    return to_mpo_unit(ampo,{"MaxDim",mpomaxm,"Exact",false},up_out);
    }
