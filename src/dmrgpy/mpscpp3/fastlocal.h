// The projected Hamiltonian of a two-site, one-site or bond solve,
//
//     L W1 W2 R,   L W1 R   or   L R,
//
// on plain column-major arrays: a LocalMPO whose product() replaces the
// contractions of ITensor's LocalOp. It is the inner loop of DMRG and TDVP,
// and what it saves is matrix products of the size of the links, which are
// nearly all of its cost. LocalOp takes one with L and one with R for every
// channel of the MPO and every state of the sites. Here:
//
// - a channel whose environment is a number times the identity (nothing of H
//   on that side yet, or all of it on the other side, in the gauge where the
//   sites there are orthogonal) needs no product.
// - a term with the identity on one side is an operator of the other side and
//   of the sites, sum_k L_k w(k,s',s). The matrices of one pair (s',s) are
//   added once per bond, so H of the left part and the coupling to it cost
//   one product together.
// - a pair (s',s) or a channel that no term reaches is left out.
//
// On a nearest-neighbor Heisenberg chain 16 of the 40 products are left, on
// a Hubbard chain of electron sites 96 of 192. The arrays of L and R are
// also put in order once per bond, and complex tensors take one zgemm, where
// ITensor splits them in real buffers and merges the result, a quarter of
// the time of a TDVP step.
//
// The sum is the one of LocalOp to rounding. Tensors with quantum numbers,
// and anything of a shape not expected here, go to LocalOp.
#pragma once
#include <algorithm>
#include <cmath>
#include <complex>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <vector>
#include "TDVP/tdvp.h"
#include "sketch.h" // to_array, gemm

namespace fastlocal {

using namespace itensor;

// How far from c times the identity a channel of an environment can be and
// still be read as it, relative to c: the rounding of the orthogonality of
// the site tensors.
static constexpr double IDENTITY_TOL = 1e-13;

// The arrays of one position, T the type of the products
template<typename T>
class Arrays
    {
    public:
    int a = 1, b = 1;   // the links of phi
    int d = 1;          // the site space, all sites together
    int nk = 1, nq = 1; // the MPO links next to L and to R

    // l(a',a,k), r(b,b',q) and w(k,out,in,q), out and in the site space
    void
    set(std::vector<T> l, std::vector<T> r, std::vector<T> const& w)
        {
        size_t a2 = (size_t)a*a, b2 = (size_t)b*b;
        L = std::move(l); R = std::move(r);
        std::vector<double> cl(nk), cr(nq); // c of an identity, else NAN
        for (int k=0;k<nk;++k) cl[k] = identity(L.data()+a2*k,a);
        for (int q=0;q<nq;++q) cr[q] = identity(R.data()+b2*q,b);
        both.clear(); full.clear(); from_left.clear(); to_mid.clear();
        lops.clear(); rops.clear();
        std::vector<Element> left_only, right_only;
        for (int q=0;q<nq;++q) for (int i=0;i<d;++i)
        for (int o=0;o<d;++o) for (int k=0;k<nk;++k)
            {
            T z = w[k+(size_t)nk*(o+(size_t)d*(i+(size_t)d*q))];
            bool il = !std::isnan(cl[k]), ir = !std::isnan(cr[q]);
            if (il) z *= cl[k];
            if (ir) z *= cr[q];
            if (z==T(0)) continue;
            (il ? (ir ? both : right_only) : (ir ? left_only : full)).push_back({k,q,o,i,z});
            }
        // the products L_k phi(.,i) that are formed, and the sums over the
        // left part that meet R_q in out(.,o)
        std::vector<char> nl((size_t)nk*d,0), nm((size_t)nq*d,0);
        for (auto const& e : full) { nl[e.k+(size_t)nk*e.in] = 1; nm[e.q+(size_t)nq*e.out] = 1; }
        split(left_only,true,nl,nk,L,a2,from_left,lops);
        split(right_only,false,nm,nq,R,b2,to_mid,rops);
        lcol.assign((size_t)nk*d,-1); mcol.assign((size_t)nq*d,-1);
        nlc = nmc = 0;
        for (size_t x=0;x<nl.size();++x) if (nl[x]) lcol[x] = nlc++;
        for (size_t x=0;x<nm.size();++x) if (nm[x]) mcol[x] = nmc++;
        set_blocks();
        }

    // out = H phi, both as (a,b,site)
    void
    apply(T const* phi, T* out)
        {
        size_t ab = (size_t)a*b;
        std::fill_n(out,ab*d,T(0));
        left.resize(ab*nlc);
        mid.assign(ab*nmc,T(0));
        for (int i=0;i<d;++i) for (int k=0;k<nk;++k)
            if (int c = lcol[k+(size_t)nk*i]; c>=0)
                sketch::gemm(false,false,a,b,a,L.data()+(size_t)a*a*k,phi+ab*i,left.data()+ab*c);
        for (auto const& e : both) axpy(ab,e.w,phi+ab*e.in,out+ab*e.out);
        for (auto const& e : from_left)
            axpy(ab,e.w,left.data()+ab*lcol[e.k+(size_t)nk*e.in],out+ab*e.out);
        for (auto const& e : to_mid)
            axpy(ab,e.w,phi+ab*e.in,mid.data()+ab*mcol[e.q+(size_t)nq*e.out]);
        for (auto const& e : full)
            axpy(ab,e.w,left.data()+ab*lcol[e.k+(size_t)nk*e.in],
                 mid.data()+ab*mcol[e.q+(size_t)nq*e.out]);
        for (auto const& B : blocks)
            sketch::gemm(false,false,ab,B.nm,B.nl,left.data()+ab*B.l,B.w.data(),
                         mid.data()+ab*B.m,T(1));
        for (auto const& p : lops)
            sketch::gemm(false,false,a,b,a,p.m.data(),phi+ab*p.in,out+ab*p.out,T(1));
        for (auto const& p : rops)
            sketch::gemm(false,false,a,b,b,phi+ab*p.in,p.m.data(),out+ab*p.out,T(1));
        for (int o=0;o<d;++o) for (int q=0;q<nq;++q)
            if (int c = mcol[q+(size_t)nq*o]; c>=0)
                sketch::gemm(false,false,a,b,b,mid.data()+ab*c,R.data()+(size_t)b*b*q,
                             out+ab*o,T(1));
        }

    private:
    struct Element { int k, q, out, in; T w; };
    struct Operator { int out, in; std::vector<T> m; };
    struct Block { int l, nl, m, nm; std::vector<T> w; };
    std::vector<T> L, R;
    std::vector<Element> both, full;    // identities on both sides, on none
    std::vector<Element> from_left, to_mid; // on the right, on the left
    std::vector<Operator> lops, rops;   // the same, added per pair (out,in)
    std::vector<Block> blocks;          // of `full`, for one pair, when dense
    std::vector<int> lcol, mcol;        // column of (k,in) and of (q,out)
    int nlc = 0, nmc = 0;
    std::vector<T> left, mid;

    // The terms with the identity on one side, for each state of the sites
    // that phi (left) or out (right) carries: as products with the channels
    // or as sums per pair (out,in), whichever takes fewer products. A
    // channel that is formed anyway (need) is free.
    static void
    split(std::vector<Element> const& all, bool isleft, std::vector<char>& need, int nc,
          std::vector<T> const& E, size_t size, std::vector<Element>& by_channel,
          std::vector<Operator>& ops)
        {
        int d = (int)need.size()/nc;
        for (int s=0;s<d;++s)
            {
            std::vector<Element> rest;
            std::vector<int> chan, other;
            auto add = [](std::vector<int>& v, int x)
                { if (std::find(v.begin(),v.end(),x)==v.end()) v.push_back(x); };
            for (auto const& e : all)
                {
                if ((isleft ? e.in : e.out)!=s) continue;
                int c = isleft ? e.k : e.q;
                if (need[c+(size_t)nc*s]) { by_channel.push_back(e); continue; }
                rest.push_back(e);
                add(chan,c);
                add(other,isleft ? e.out : e.in);
                }
            if (chan.size()<other.size())
                {
                for (int c : chan) need[c+(size_t)nc*s] = 1;
                for (auto const& e : rest) by_channel.push_back(e);
                continue;
                }
            for (int x : other)
                {
                Operator p{isleft ? x : s,isleft ? s : x,std::vector<T>(size,T(0))};
                for (auto const& e : rest)
                    if ((isleft ? e.out : e.in)==x)
                        axpy(size,e.w,E.data()+size*(isleft ? e.k : e.q),p.m.data());
                ops.push_back(std::move(p));
                }
            }
        }

    // Take the pairs (out,in) of `full` that are dense in the channels (long
    // range couplings, whose MPO is compressed) as one matrix each
    void
    set_blocks()
        {
        blocks.clear();
        std::vector<size_t> count((size_t)d*d,0);
        for (auto const& e : full) ++count[e.out+(size_t)d*e.in];
        std::vector<int> l0(d,-1), ln(d,0), m0(d,-1), mn(d,0), place((size_t)d*d,-1);
        for (int s=0;s<d;++s)
            {
            for (int k=0;k<nk;++k) if (int c = lcol[k+(size_t)nk*s]; c>=0)
                { if (l0[s]<0) l0[s] = c; ++ln[s]; }
            for (int q=0;q<nq;++q) if (int c = mcol[q+(size_t)nq*s]; c>=0)
                { if (m0[s]<0) m0[s] = c; ++mn[s]; }
            }
        for (int i=0;i<d;++i) for (int o=0;o<d;++o)
            {
            size_t n = count[o+(size_t)d*i];
            if (n<8 || 4*n<(size_t)ln[i]*mn[o]) continue;
            place[o+(size_t)d*i] = (int)blocks.size();
            blocks.push_back({l0[i],ln[i],m0[o],mn[o],std::vector<T>((size_t)ln[i]*mn[o],T(0))});
            }
        std::vector<Element> rest;
        for (auto const& e : full)
            {
            int p = place[e.out+(size_t)d*e.in];
            if (p<0) { rest.push_back(e); continue; }
            auto& B = blocks[p];
            B.w[lcol[e.k+(size_t)nk*e.in]-B.l+(size_t)B.nl*(mcol[e.q+(size_t)nq*e.out]-B.m)] = e.w;
            }
        full.swap(rest);
        }

    // c when the matrix is c times the identity (0 for one that vanishes),
    // else NAN
    static double
    identity(T const* m, int n)
        {
        double c = std::real(m[0]), tol2 = IDENTITY_TOL*IDENTITY_TOL*c*c;
        for (int j=0;j<n;++j) for (int i=0;i<n;++i)
            if (sketch::abs2(m[i+(size_t)n*j]-(i==j ? T(c) : T(0)))>tol2) return NAN;
        return c;
        }

    static void
    axpy(size_t n, double w, double const* x, double* y)
        { for (size_t i=0;i<n;++i) y[i] += w*x[i]; }

    static void
    axpy(size_t n, Cplx w, Cplx const* x, Cplx* y)
        {
        double const* u = reinterpret_cast<double const*>(x);
        double* v = reinterpret_cast<double*>(y);
        double wr = w.real(), wi = w.imag();
        if (wi==0) { axpy(2*n,wr,u,v); return; }
        for (size_t i=0;i<n;++i)
            {
            double xr = u[2*i], xi = u[2*i+1];
            v[2*i] += wr*xr-wi*xi;
            v[2*i+1] += wr*xi+wi*xr;
            }
        }
    };

class FastLocalMPO : public LocalMPO
    {
    public:
    FastLocalMPO() { }
    FastLocalMPO(MPO const& H, Args const& args = Args::global()) : LocalMPO(H,args) { }

    void
    position(int b, MPS const& psi) { LocalMPO::position(b,psi); state = NEW; }

    int
    position() const { return LocalMPO::position(); }

    void
    numCenter(int nc) { LocalMPO::numCenter(nc); state = NEW; }

    int
    numCenter() const { return LocalMPO::numCenter(); }

    void
    shift(int j, Direction dir, ITensor const& A) { LocalMPO::shift(j,dir,A); state = NEW; }

    // A number added to H, as an application of (H + shift) needs no second
    // MPO in the orthogonal gauge
    double shift_h = 0.0;

    void
    product(ITensor const& phi, ITensor& phip) const
        {
        product_h(phi,phip);
        if (shift_h!=0.0) phip += shift_h*phi;
        }

    private:
    void
    product_h(ITensor const& phi, ITensor& phip) const
        {
        if (state==NEW || (state==REAL && isComplex(phi))) prepare(phi);
        if (state==OTHER || !same_inds(phi) || !is_dense(phi)) { LocalMPO::product(phi,phip); return; }
        if (state==REAL) run(re,phi,phip);
        else run(cx,phi,phip);
        }

    enum State { NEW, REAL, COMPLEX, OTHER };
    mutable State state = NEW;
    mutable Arrays<double> re;
    mutable Arrays<Cplx> cx;
    // the legs of phi: links, null at an end of the chain, and sites
    mutable Index la, lb;
    mutable std::vector<Index> sites;

    bool
    same_inds(ITensor const& phi) const
        {
        if (order(phi)!=(int)sites.size()+(la ? 1 : 0)+(lb ? 1 : 0)) return false;
        if (la && !hasIndex(phi,la)) return false;
        if (lb && !hasIndex(phi,lb)) return false;
        for (auto const& s : sites) if (!hasIndex(phi,s)) return false;
        return true;
        }

    // Read the tensors of the position; `state` says what they are
    void
    prepare(ITensor const& phi) const
        {
        state = OTHER;
        if (hasQNs(phi)) return;
        int nc = numCenter(), j = position();
        std::vector<ITensor const*> w;
        for (int i=0;i<nc;++i) w.push_back(&H()(j+i));
        if (nc==0 && (!L() || !R())) return;
        sites.clear();
        for (auto t : w)
            {
            auto s = commonIndex(phi,*t);
            if (!s || !hasIndex(*t,prime(s))) return;
            sites.push_back(s);
            }
        la = Index(); lb = Index();
        Index k, q;
        if (L())
            {
            la = commonIndex(phi,L());
            k = nc ? commonIndex(L(),*w.front()) : commonIndex(L(),R());
            if (!la || !k || order(L())!=3 || !hasIndex(L(),prime(la))) return;
            }
        if (R())
            {
            lb = commonIndex(phi,R());
            q = nc ? commonIndex(R(),*w.back()) : k;
            if (!lb || !q || order(R())!=3 || !hasIndex(R(),prime(lb))) return;
            }
        if (!same_inds(phi) || !is_dense(phi)) return;
        if ((L() && !is_dense(L())) || (R() && !is_dense(R()))) return;
        bool complex_ = isComplex(phi) || (L() && isComplex(L())) || (R() && isComplex(R()));
        for (auto t : w) if (isComplex(*t)) complex_ = true;
        if (complex_) { if (read(cx,w,k,q)) state = COMPLEX; }
        else if (read(re,w,k,q)) state = REAL;
        }

    template<typename T>
    bool
    read(Arrays<T>& A, std::vector<ITensor const*> const& w, Index k, Index q) const
        {
        A.a = la ? dim(la) : 1; A.b = lb ? dim(lb) : 1;
        A.nk = k ? dim(k) : 1; A.nq = q ? dim(q) : 1;
        A.d = 1;
        for (auto const& s : sites) A.d *= dim(s);
        std::vector<T> l(1,T(1)), r(1,T(1)), m;
        if (la) l = matrices<T>(L(),{prime(la),la,k});
        if (lb) r = matrices<T>(R(),{lb,prime(lb),q});
        if (w.empty())
            {
            m.assign((size_t)A.nk*A.nk,T(0));
            for (int i=0;i<A.nk;++i) m[i+(size_t)A.nk*i] = 1;
            }
        else
            {
            auto t = w.size()==1 ? *w[0] : (*w[0])*(*w[1]);
            std::vector<Index> ord;
            if (k) ord.push_back(k);
            for (auto const& s : sites) ord.push_back(prime(s));
            for (auto const& s : sites) ord.push_back(s);
            if (q) ord.push_back(q);
            if (order(t)!=(int)ord.size()) return false;
            m = sketch::to_array<T>(t,ord);
            }
        A.set(std::move(l),std::move(r),m);
        return true;
        }

    // The step of each of `legs` in the storage of A
    static std::vector<size_t>
    steps(ITensor const& A, std::vector<Index> const& legs)
        {
        std::vector<size_t> st;
        for (auto const& x : legs)
            {
            size_t step = 1;
            if (x) for (auto const& i : inds(A)) { if (i==x) break; step *= dim(i); }
            st.push_back(step);
            }
        return st;
        }

    // Those of (a,b,site...) in phi
    std::vector<size_t>
    strides(ITensor const& phi) const
        {
        std::vector<Index> legs{la,lb};
        for (auto const& s : sites) legs.push_back(s);
        return steps(phi,legs);
        }

    // An environment as the array (x,y,z) of its three legs
    template<typename T>
    static std::vector<T>
    matrices(ITensor const& E, std::vector<Index> const& legs)
        {
        auto st = steps(E,legs);
        size_t n0 = dim(legs[0]), n1 = dim(legs[1]), n2 = dim(legs[2]);
        std::vector<T> out(n0*n1*n2);
        auto take = [&](auto const* p)
            {
            T* o = out.data();
            for (size_t z=0;z<n2;++z) for (size_t y=0;y<n1;++y)
                {
                auto const* c = p+st[2]*z+st[1]*y;
                for (size_t x=0;x<n0;++x) *o++ = c[st[0]*x];
                }
            };
        if constexpr (std::is_same<T,double>::value) take(data<double>(E,out.size()));
        else if (isComplex(E)) take(data<Cplx>(E,out.size()));
        else take(data<double>(E,out.size()));
        return out;
        }

    // f(position in (a,b,site) order, position in phi, step in phi) for
    // every run along a
    template<typename F>
    void
    runs(std::vector<size_t> const& st, int a, int b, F f) const
        {
        int d0 = sites.size()>0 ? dim(sites[0]) : 1, d1 = sites.size()>1 ? dim(sites[1]) : 1;
        size_t s0 = sites.size()>0 ? st[2] : 0, s1 = sites.size()>1 ? st[3] : 0;
        size_t n = 0;
        for (int j=0;j<d1;++j) for (int i=0;i<d0;++i) for (int y=0;y<b;++y,n+=a)
            f(n,s0*i+s1*j+st[1]*y,st[0]);
        }

    template<typename T>
    void
    run(Arrays<T>& A, ITensor const& phi, ITensor& phip) const
        {
        auto st = strides(phi);
        size_t size = (size_t)A.a*A.b*A.d;
        std::vector<T> x(size), y(size);
        auto take = [&](auto const* p)
            {
            runs(st,A.a,A.b,[&](size_t n, size_t m, size_t step)
                { for (int i=0;i<A.a;++i) x[n+i] = p[m+step*i]; });
            };
        if constexpr (std::is_same<T,double>::value) take(data<double>(phi,size));
        else if (isComplex(phi)) take(data<Cplx>(phi,size));
        else take(data<double>(phi,size));
        A.apply(x.data(),y.data());
        typename Dense<T>::storage_type z(size);
        runs(st,A.a,A.b,[&](size_t n, size_t m, size_t step)
            { for (int i=0;i<A.a;++i) z[m+step*i] = y[n+i]; });
        phip = ITensor(inds(phi),Dense<T>(std::move(z)));
        }

    template<typename T>
    static Dense<T> const*
    storage(ITensor const& A)
        {
        auto const* p = dynamic_cast<ITWrap<Dense<T>> const*>(A.store().p.get());
        return p ? &p->d : nullptr;
        }

    // not a diagonal tensor nor one of a single value
    static bool
    is_dense(ITensor const& A) { return storage<double>(A) || storage<Cplx>(A); }

    // The elements of a dense tensor, in the order of its indices
    template<typename T>
    static T const*
    data(ITensor const& A, size_t size)
        {
        auto const* d = storage<T>(A);
        if (!d || d->size()!=size)
            throw std::runtime_error("fastlocal: a tensor is not stored densely");
        return d->data();
        }
    };

// H + weight sum_i |psi_i><psi_i|, ITensor's LocalMPO_MPS with the product
// above, for the penalty of excited states. The projection of each psi_i on
// the open sites is formed once per position, where LocalMPO forms it again
// in every product.
class FastLocalMPO_MPS
    {
    public:
    FastLocalMPO_MPS(MPO const& H, std::vector<MPS> const& psis, Args const& args)
        : lmpo(H,args), states(&psis), weight(args.getReal("Weight",1))
        { for (auto const& p : psis) lmps.emplace_back(p,args); }

    void
    position(int b, MPS const& psi)
        {
        lmpo.position(b,psi);
        projected.clear();
        for (size_t i=0;i<lmps.size();++i)
            {
            auto& M = lmps[i];
            M.position(b,psi);
            auto const& p = states->at(i);
            auto left = dag(prime(p(b),"Link")), right = dag(prime(p(b+1),"Link"));
            ITensor t = M.L() ? M.L()*left : left;
            t *= M.R() ? M.R()*right : right;
            projected.push_back(t);
            }
        }

    void
    product(ITensor const& phi, ITensor& phip) const
        {
        lmpo.product(phi,phip);
        for (auto const& t : projected)
            {
            auto z = eltC(t*phi);
            phip += (weight*z)*dag(t);
            }
        }

    explicit
    operator bool() const { return bool(lmpo); }

    Real
    expect(ITensor const& phi) const { return lmpo.expect(phi); }

    ITensor
    deltaRho(ITensor const& AA, ITensor const& comb, Direction dir) const
        { return lmpo.deltaRho(AA,comb,dir); }

    size_t
    size() const { return lmpo.size(); }

    bool
    doWrite() const { return false; }

    void
    doWrite(bool, Args const& = Args::global()) { }

    private:
    FastLocalMPO lmpo;
    std::vector<MPS> const* states;
    Real weight;
    std::vector<LocalMPO> lmps;
    std::vector<ITensor> projected;
    };

// ITensor's dmrg() for one MPO, for one MPO and states to stay orthogonal
// to, and tdvp() for one MPO plus a number, with the products above
inline Real
dmrg(MPS& psi, MPO const& H, Sweeps const& sweeps, DMRGObserver& obs, Args const& args)
    {
    FastLocalMPO PH(H,args);
    return DMRGWorker(psi,PH,sweeps,obs,args);
    }

inline Real
dmrg(MPS& psi, MPO const& H, Sweeps const& sweeps, Args const& args)
    {
    FastLocalMPO PH(H,args);
    return DMRGWorker(psi,PH,sweeps,args);
    }

inline Real
dmrg(MPS& psi, MPO const& H, std::vector<MPS> const& psis, Sweeps const& sweeps,
     Args const& args)
    {
    // the refusal of states of two sectors is there
    if (hasQNs(psi)) return itensor::dmrg(psi,H,psis,sweeps,args);
    FastLocalMPO_MPS PH(H,psis,args);
    return DMRGWorker(psi,PH,sweeps,args);
    }

inline void
tdvp(MPS& psi, MPO const& H, double shift, Cplx t, Sweeps const& sweeps, Args args)
    {
    FastLocalMPO PH(H,args);
    PH.shift_h = shift;
    args.add("ComputeEnergy",false);
    TDVPWorker(psi,PH,t,sweeps,args);
    }

} // namespace fastlocal
