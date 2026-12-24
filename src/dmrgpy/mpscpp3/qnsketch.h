// The sum of sketch.h inside the charge blocks of a conserved sector:
//
//     sum_i c_i K_i |x_i>,   K_i an MPO or the identity, on QN indices
//
// with the three sweeps of sketch.h on the blocks of every tensor. A random
// product state has no definite charge, but contracted with the sites on
// the left of a bond it gives, on every state of the bond, the part in the
// charge of that state only. So the same product states sample every charge
// of the bond, each charge gets 1.5 times its own dimension of samples and a
// QR of its own, and the result has the charge exactly. The weights of all
// the charges of a bond are cut together at MaxDim and Cutoff.
//
// A charge here is that of the sites on the left of a bond, read off the
// arrows and the flux of every tensor, so the terms may have their centres
// and their arrows anywhere. An MPO enters by its nonzero elements.
#pragma once
#include <map>
#include "sketch.h"

namespace sketch {

// The blocks of a QN tensor (l,s,r), each as (block labels, offset, data)
template<typename F>
struct EachBlock
    {
    F f;
    explicit EachBlock(F f) : f(f) { }
    };

template<typename F>
const char*
typeNameOf(EachBlock<F> const&) { return "EachBlock"; }

template<typename F, typename V>
void
doTask(EachBlock<F>& E, QDense<V> const& d)
    {
    for (auto const& bo : d.offsets) E.f(bo.block,d.data()+bo.offset);
    }

inline void to_(double& a, double b) { a = b; }
inline void to_(Cplx& a, double b) { a = b; }
inline void to_(Cplx& a, Cplx b) { a = b; }
inline void to_(double&, Cplx)
    { throw std::runtime_error("sketch: a complex tensor in a real sum"); }

// samples of a charge of dimension dim: the blocks are small and many, so
// the oversampling of at least 10 of sketch_dim() would double the bond
constexpr int BLOCK_OVERSAMPLING = 5;
inline int
block_dim(int dim) { return std::max((int)std::ceil(1.5*dim),dim+BLOCK_OVERSAMPLING); }

// An order of charges in which a number that is absent is zero, as in
// ITensor's ==, which its < does not follow
struct ChargeLess
    {
    bool
    operator()(QN const& a, QN const& b) const
        {
        auto const& u = a.store();
        auto const& v = b.store();
        size_t i = 0, j = 0;
        while (true)
            {
            while (i<u.size() && u[i].val()==0) ++i;
            while (j<v.size() && v[j].val()==0) ++j;
            if (i==u.size() || j==v.size()) return i==u.size() && j<v.size();
            if (u[i].name()!=v[j].name()) return u[i].name()<v[j].name();
            if (u[i].val()!=v[j].val()) return u[i].val()<v[j].val();
            ++i; ++j;
            }
        }
    };

template<typename T>
class BlockSum
    {
    using Vec = std::vector<T>;

    // one block of an MPS tensor at one site state, d_l x d_r
    struct XBlock { int l, s, r; Vec m; };
    // one nonzero element of an MPO tensor
    struct WElem { int k, o, s, r; T v; };

    struct BTerm
        {
        T c;
        bool id; // the identity instead of an MPO
        std::vector<std::vector<XBlock>> x;      // [site]
        std::vector<std::vector<WElem>> w;       // [site]
        std::vector<std::vector<QN>> xq, kq;     // [bond] charge of each block, MPO state
        std::vector<std::vector<int>> xd;        // [bond] dimension of each block
        std::vector<std::vector<int>> cid;       // [bond][k*blocks+block] charge label
        int nx(int j) const { return (int)xq[j].size(); }
        int nk(int j) const { return (int)kq[j].size(); }
        };

    int n, maxdim;
    double cutoff;
    std::mt19937_64& rng;
    std::vector<BTerm> terms;
    std::vector<Index> sites;
    std::vector<std::vector<QN>> sq;             // [site] charge of each site state
    std::vector<std::map<QN,int,ChargeLess>> label;         // [bond] charge -> label
    std::vector<std::vector<QN>> charge;         // [bond] label -> charge
    std::vector<std::vector<int>> size;          // [bond][label] samples
    std::vector<std::vector<int>> next;          // [site][right label*d+o] left label or -1
    std::vector<std::vector<int>> states;        // [bond][label] states on the smaller side
    // the result: blocks (left label, o, right label) of each site
    struct OBlock { int l, o, r; Vec m; };
    std::vector<std::vector<OBlock>> out;
    std::vector<std::vector<int>> dim_;          // [bond][label] kept dimension

    public:

    bool start_full = false;

    BlockSum(std::vector<Term> const& ts, int maxdim, double cutoff,
             std::mt19937_64& rng)
        : n(length(*ts[0].x)), maxdim(maxdim), cutoff(cutoff), rng(rng)
        {
        for (int j=1;j<=n;++j)
            {
            auto s = noPrime(site_leg((*ts[0].x)(j)));
            if (s.dir()!=Out) s.dag();
            sites.push_back(s);
            std::vector<QN> q;
            for (int b=1;b<=nblock(s);++b)
                for (int i=0;i<blocksize(s,b);++i) q.push_back(qn(s,b));
            sq.push_back(q);
            }
        for (auto const& t : ts) terms.push_back(load(t));
        }

    // false when there is nothing to sum here: terms of different charge, or
    // a sum with no block left. The caller takes the deterministic route.
    bool
    run(MPS& psi)
        {
        for (auto const& t : terms)
            if (t.xq[n].size()!=1 || t.kq[n].size()!=1
                || t.kq[n][0]+t.xq[n][0]!=terms[0].kq[n][0]+terms[0].xq[n][0]) return false;
        labels();
        guess();
        int st = 0;
        while ((st=pass())==1) { }
        if (st<0) return false;
        psi = result();
        return true;
        }

    private:

    static QN
    signed_(QN q, Arrow d) { return q*d; }

    // The left and the right link of a tensor of a chain; false when absent
    template<typename Chain>
    static ITensor
    ordered(Chain const& A, int j, std::vector<Index> const& mid, Index& l, Index& r)
        {
        l = leftLinkIndex(A,j);
        r = rightLinkIndex(A,j);
        std::vector<Index> ord;
        if (l) ord.push_back(l);
        for (auto const& i : mid) ord.push_back(i);
        if (r) ord.push_back(r);
        auto B = permute(A(j),IndexSet(ord));
        l = Index(); r = Index();
        int k = 0;
        auto const& is = inds(B);
        if (leftLinkIndex(A,j)) l = is[k++];
        k += (int)mid.size();
        if (rightLinkIndex(A,j)) r = is[k];
#ifdef USESCALE
        B.scaleTo(1.0);
#endif
        return B;
        }

    static std::vector<int>
    starts(Index const& s)
        {
        std::vector<int> o;
        int k = 0;
        for (int b=1;b<=nblock(s);++b) { o.push_back(k); k += blocksize(s,b); }
        return o;
        }

    BTerm
    load(Term const& t)
        {
        BTerm out;
        if constexpr (std::is_same<T,double>::value) out.c = t.c.real();
        else out.c = t.c;
        out.id = !t.K;
        out.x.resize(n); out.w.resize(n);
        out.xq.resize(n+1); out.kq.resize(n+1); out.xd.resize(n+1);
        out.xq[0] = {QN()}; out.xd[0] = {1}; out.kq[0] = {QN()};
        QN total;
        for (int j=0;j<n;++j)
            {
            Index l, r;
            auto s = site_leg((*t.x)(j+1));
            auto A = ordered(*t.x,j+1,{s},l,r);
            total += div(A);
            auto st = starts(s);
            if (r) for (int b=1;b<=nblock(r);++b)
                {
                out.xq[j+1].push_back(total-signed_(qn(r,b),r.dir()));
                out.xd[j+1].push_back(blocksize(r,b));
                }
            else { out.xq[j+1] = {total}; out.xd[j+1] = {1}; }
            auto& blocks = out.x[j];
            auto take = [&](auto const& B, auto const* v)
                {
                int k = 0;
                int bl = l ? (int)B[k++] : 0;
                int bs = (int)B[k++];
                int br = r ? (int)B[k] : 0;
                size_t dl = out.xd[j][bl], ds = blocksize(s,bs+1), dr = out.xd[j+1][br];
                for (size_t i=0;i<ds;++i)
                    {
                    XBlock b{bl,st[bs]+(int)i,br,Vec(dl*dr)};
                    bool any = false;
                    for (size_t c=0;c<dr;++c) for (size_t a=0;a<dl;++a)
                        {
                        auto z = v[a+dl*(i+ds*c)];
                        if (z!=0.0) any = true;
                        to_(b.m[a+dl*c],z);
                        }
                    if (any) blocks.push_back(std::move(b));
                    }
                };
            auto task = EachBlock<decltype(take)>(take);
            if (A.store()) doTask(task,A.store());
            }
        if (out.id) { for (int j=1;j<=n;++j) out.kq[j] = {QN()}; return out; }
        total = QN();
        for (int j=0;j<n;++j)
            {
            auto const& K = *t.K;
            Index l, r, si, so;
            for (auto const& i : inds(K(j+1))) if (hasTags(i,"Site"))
                { if (i.primeLevel()==0) si = i; else so = i; }
            if (!si || !so) throw std::runtime_error("sketch: an MPO tensor without its two site legs");
            auto A = ordered(K,j+1,{so,si},l,r);
            total += div(A);
            if (r) { for (int b=1;b<=nblock(r);++b) for (int i=0;i<blocksize(r,b);++i)
                out.kq[j+1].push_back(total-signed_(qn(r,b),r.dir())); }
            else out.kq[j+1] = {total};
            std::vector<int> sl, sr, ss = starts(si);
            if (l) sl = starts(l);
            if (r) sr = starts(r);
            auto& el = out.w[j];
            auto take = [&](auto const& B, auto const* v)
                {
                int k = 0;
                int bl = l ? (int)B[k++] : 0;
                int bo = (int)B[k++], bs = (int)B[k++];
                int br = r ? (int)B[k] : 0;
                int dl = l ? (int)blocksize(l,bl+1) : 1, dO = (int)blocksize(so,bo+1);
                int ds = (int)blocksize(si,bs+1), dr = r ? (int)blocksize(r,br+1) : 1;
                for (int c=0;c<dr;++c) for (int s=0;s<ds;++s)
                for (int o=0;o<dO;++o) for (int a=0;a<dl;++a)
                    {
                    auto z = *v++;
                    if (z==0.0) continue;
                    WElem e{(l ? sl[bl] : 0)+a,ss[bo]+o,ss[bs]+s,(r ? sr[br] : 0)+c,T(0)};
                    to_(e.v,z);
                    el.push_back(e);
                    }
                };
            auto task = EachBlock<decltype(take)>(take);
            if (A.store()) doTask(task,A.store());
            }
        return out;
        }

    void
    labels()
        {
        label.assign(n+1,{});
        charge.assign(n+1,{});
        for (auto& t : terms) t.cid.assign(n+1,{});
        for (int j=0;j<=n;++j)
            for (auto& t : terms)
                for (auto const& k : t.kq[j]) for (auto const& x : t.xq[j])
                    {
                    auto q = k+x;
                    auto it = label[j].find(q);
                    if (it==label[j].end())
                        {
                        it = label[j].emplace(q,(int)charge[j].size()).first;
                        charge[j].push_back(q);
                        }
                    t.cid[j].push_back(it->second);
                    }
        next.assign(n,{});
        for (int j=0;j<n;++j)
            for (auto const& q : charge[j+1]) for (auto const& s : sq[j])
                {
                auto it = label[j].find(q-s);
                next[j].push_back(it==label[j].end() ? -1 : it->second);
                }
        // the number of states of each charge on either side of a bond
        std::vector<std::vector<double>> l(n+1), r(n+1);
        for (int j=0;j<=n;++j)
            { l[j].assign(charge[j].size(),0); r[j].assign(charge[j].size(),0); }
        l[0][0] = 1;
        r[n][0] = 1;
        for (int j=0;j<n;++j) for (size_t i=0;i<next[j].size();++i)
            if (next[j][i]>=0) l[j+1][i/sq[j].size()] += std::min(l[j][next[j][i]],1e9);
        for (int j=n-1;j>=0;--j) for (size_t i=0;i<next[j].size();++i)
            if (next[j][i]>=0) r[j][next[j][i]] += std::min(r[j+1][i/sq[j].size()],1e9);
        states.assign(n+1,{});
        for (int j=0;j<=n;++j) for (size_t q=0;q<charge[j].size();++q)
            states[j].push_back((int)std::min(std::min(l[j][q],r[j][q]),1e9));
        }

    // The first number of samples of every charge: from the dimension of
    // that charge in the states, moved by the charge of an MPO that has one
    void
    guess()
        {
        size.assign(n+1,{});
        for (int j=1;j<n;++j)
            {
            std::vector<int> g(charge[j].size(),0);
            for (auto const& t : terms)
                {
                std::vector<int> mine(charge[j].size(),0);
                for (auto const& kq : {QN(),t.kq[n][0]})
                    {
                    std::fill(mine.begin(),mine.end(),0);
                    for (int i=0;i<t.nx(j);++i)
                        {
                        auto it = label[j].find(t.xq[j][i]+kq);
                        if (it!=label[j].end()) mine[it->second] += t.xd[j][i];
                        }
                    for (size_t q=0;q<g.size();++q) g[q] = std::max(g[q],mine[q]);
                    }
                }
            for (int d : g)
                size[j].push_back(start_full ? 1<<28 : block_dim((int)std::ceil(1.2*d)+1));
            }
        }

    static void
    axpy(T a, Vec const& x, Vec& y)
        { for (size_t i=0;i<x.size();++i) y[i] += a*x[i]; }

    // One pass: 0 done, 1 when a charge kept so much that its samples were
    // too few (its size is doubled), -1 for a sum without a block
    int
    pass()
        {
        // the samples a charge can use, and the number of product states
        std::vector<std::vector<int>> rank(n+1);
        int L = 1;
        for (int j=1;j<n;++j)
            {
            rank[j].assign(charge[j].size(),0);
            for (auto const& t : terms)
                for (int k=0;k<t.nk(j);++k) for (int i=0;i<t.nx(j);++i)
                    rank[j][t.cid[j][k*t.nx(j)+i]] += t.xd[j][i];
            for (size_t q=0;q<rank[j].size();++q)
                {
                rank[j][q] = std::min(rank[j][q],states[j][q]);
                int full = std::min(rank[j][q],block_dim(std::min(rank[j][q],maxdim)));
                size[j][q] = std::min(size[j][q],full);
                L = std::max(L,size[j][q]);
                }
            }
        int nt = (int)terms.size();
        // first sweep: S[t][j][k*nx+i], L x d_i, empty where it is zero
        std::vector<std::vector<std::vector<Vec>>> S(nt);
        for (int t=0;t<nt;++t) { S[t].resize(n); S[t][0] = {Vec(L,T(1))}; }
        std::normal_distribution<double> gauss;
        for (int j=0;j+1<n;++j)
            {
            int d = (int)sq[j].size();
            std::vector<double> om((size_t)L*d);
            for (int l=0;l<L;++l)
                {
                double s = 0;
                for (int i=0;i<d;++i) { double z = gauss(rng); om[l+(size_t)L*i] = z; s += z*z; }
                for (int i=0;i<d;++i) om[l+(size_t)L*i] *= std::sqrt(d/s);
                }
            double total = 0;
            for (int t=0;t<nt;++t)
                {
                auto const& te = terms[t];
                int nx = te.nx(j), mx = te.nx(j+1);
                auto const& Sj = S[t][j];
                auto& Sn = S[t][j+1];
                Sn.assign((size_t)te.nk(j+1)*mx,Vec());
                auto by = by_site(te,j,true);
                Vec y;
                for (auto const& b : te.x[j])
                    {
                    int dl = te.xd[j][b.l], dr = te.xd[j+1][b.r];
                    for (int k=0;k<te.nk(j);++k)
                        {
                        auto const& el = by[k*d+b.s];
                        auto const& s = Sj[k*nx+b.l];
                        if (el.empty() || s.empty()) continue;
                        y.resize((size_t)L*dr);
                        gemm(false,false,L,dr,dl,s.data(),b.m.data(),y.data());
                        for (auto const& e : el)
                            {
                            auto& z = Sn[e.r*mx+b.r];
                            if (z.empty()) z.assign((size_t)L*dr,T(0));
                            double const* w = om.data()+(size_t)L*e.o;
                            for (int c=0;c<dr;++c)
                                {
                                T const* p = y.data()+(size_t)L*c;
                                T* q = z.data()+(size_t)L*c;
                                for (int l=0;l<L;++l) q[l] += e.v*(w[l]*p[l]);
                                }
                            }
                        }
                    }
                for (auto const& z : Sn) for (T v : z) total += abs2(v);
                }
            if (!(total>0)) return -1;
            double f = 1.0/std::sqrt(total);
            for (int t=0;t<nt;++t) for (auto& z : S[t][j+1]) for (T& v : z) v *= f;
            }
        // second sweep: the range of the sum, from the right
        out.assign(n,{});
        dim_.assign(n+1,{});
        dim_[n] = {1};
        std::vector<std::vector<Vec>> P(nt), Pl(nt), M(nt);
        for (int t=0;t<nt;++t) P[t] = {Vec(1,terms[t].c)};
        for (int j=n-1;j>=0;--j)
            {
            int d = (int)sq[j].size(), nl = (int)charge[j].size();
            // the columns (o,c) of each left charge
            std::vector<int> width(nl,0), off(next[j].size(),-1);
            for (size_t r=0;r<dim_[j+1].size();++r) if (dim_[j+1][r]>0)
                for (int o=0;o<d;++o)
                    {
                    int l = next[j][r*d+o];
                    if (l<0) continue;
                    off[r*d+o] = width[l];
                    width[l] += dim_[j+1][r];
                    }
            for (int t=0;t<nt;++t)
                {
                auto const& te = terms[t];
                int nx = te.nx(j), mx = te.nx(j+1);
                M[t].assign((size_t)te.nk(j)*nx,Vec());
                auto by = by_site(te,j,false);
                Vec z;
                for (auto const& b : te.x[j])
                    {
                    int dl = te.xd[j][b.l], dr = te.xd[j+1][b.r];
                    for (int r=0;r<te.nk(j+1);++r)
                        {
                        auto const& el = by[r*d+b.s];
                        auto const& p = P[t][r*mx+b.r];
                        if (el.empty() || p.empty()) continue;
                        int qr = te.cid[j+1][r*mx+b.r], c = dim_[j+1][qr];
                        z.resize((size_t)dl*c);
                        gemm(false,false,dl,c,dr,b.m.data(),p.data(),z.data());
                        for (auto const& e : el)
                            {
                            int ql = te.cid[j][e.k*nx+b.l], o0 = off[qr*d+e.o];
                            if (o0<0 || next[j][qr*d+e.o]!=ql) continue;
                            auto& m = M[t][e.k*nx+b.l];
                            if (m.empty()) m.assign((size_t)dl*width[ql],T(0));
                            T* y = m.data()+(size_t)dl*o0;
                            for (size_t i=0;i<z.size();++i) y[i] += e.v*z[i];
                            }
                        }
                    }
                }
            // the samples of each left charge and the basis of their range
            dim_[j].assign(nl,0);
            std::vector<Vec> U(nl);
            if (j==0)
                {
                Vec sum(width[0],T(0));
                bool any = false;
                for (int t=0;t<nt;++t) if (!M[t][0].empty()) { axpy(T(1),M[t][0],sum); any = true; }
                if (!any) return -1;
                dim_[0][0] = 1;
                U[0] = std::move(sum);
                }
            else
                {
                std::vector<Vec> Y(nl);
                std::vector<int> live(nl,0);
                Vec cut;
                for (int t=0;t<nt;++t)
                    {
                    int nx = terms[t].nx(j);
                    for (size_t a=0;a<M[t].size();++a)
                        {
                        auto const& s = S[t][j][a];
                        if (M[t][a].empty() || s.empty()) continue;
                        int q = terms[t].cid[j][a], dl = terms[t].xd[j][a%nx], num = size[j][q];
                        if (Y[q].empty()) Y[q].assign((size_t)num*width[q],T(0));
                        live[q] += dl;
                        cut.resize((size_t)num*dl);
                        for (int i=0;i<dl;++i)
                            std::copy_n(s.data()+(size_t)L*i,num,cut.data()+(size_t)num*i);
                        gemm(false,false,num,width[q],dl,cut.data(),M[t][a].data(),Y[q].data(),T(1));
                        }
                    }
                bool any = false;
                for (int q=0;q<nl;++q)
                    {
                    if (Y[q].empty()) continue;
                    int num = size[j][q], w = width[q], use = std::min(num,live[q]);
                    if (use==0 || w==0) continue;
                    U[q].resize((size_t)w*use);
                    for (int l=0;l<use;++l) for (int i=0;i<w;++i)
                        U[q][i+(size_t)w*l] = Y[q][l+(size_t)num*i];
                    qr_q(w,use,U[q]);
                    dim_[j][q] = std::min(w,use);
                    any = true;
                    }
                if (!any) return -1;
                for (int t=0;t<nt;++t)
                    {
                    int nx = terms[t].nx(j);
                    Pl[t].assign(M[t].size(),Vec());
                    for (size_t a=0;a<M[t].size();++a)
                        {
                        int q = terms[t].cid[j][a];
                        if (M[t][a].empty() || dim_[j][q]==0) continue;
                        int dl = terms[t].xd[j][a%nx];
                        cut.assign(U[q].begin(),U[q].end());
                        for (T& v : cut) v = conj_(v);
                        Pl[t][a].resize((size_t)dl*dim_[j][q]);
                        gemm(false,false,dl,dim_[j][q],width[q],M[t][a].data(),cut.data(),
                             Pl[t][a].data());
                        }
                    }
                P.swap(Pl);
                }
            for (size_t r=0;r<dim_[j+1].size();++r) for (int o=0;o<d;++o)
                {
                int o0 = off[r*d+o];
                if (o0<0) continue;
                int q = next[j][r*d+o], k = dim_[j][q], c = dim_[j+1][r];
                if (k==0) continue;
                OBlock b{q,o,(int)r,Vec((size_t)k*c)};
                for (int i=0;i<c;++i) for (int a=0;a<k;++a)
                    b.m[a+(size_t)k*i] = U[q][o0+i+(size_t)width[q]*a];
                out[j].push_back(std::move(b));
                }
            }
        // third sweep: the truncation from the left, all charges together
        std::vector<Vec> C{Vec(1,T(1))};
        std::vector<int> left{1};
        bool shorter = false; // read at the end, so that one more pass serves all bonds
        for (int j=0;j<n;++j)
            {
            for (auto& b : out[j]) // the carry of the bond before
                {
                int k = left[b.l], c = dim_[j+1][b.r], m = dim_[j][b.l];
                Vec y((size_t)k*c);
                if (k>0) gemm(false,false,k,c,m,C[b.l].data(),b.m.data(),y.data());
                b.m.swap(y);
                }
            dim_[j] = left;
            if (j==n-1) break;
            int nr = (int)charge[j+1].size();
            std::vector<Vec> G(nr);
            std::vector<std::vector<double>> e(nr);
            Vec cj;
            for (auto const& b : out[j])
                {
                int c = dim_[j+1][b.r], k = left[b.l];
                if (k==0) continue;
                auto& g = G[b.r];
                if (g.empty()) g.assign((size_t)c*c,T(0));
                cj = b.m;
                for (T& v : cj) v = conj_(v);
                gemm(true,false,c,c,k,cj.data(),b.m.data(),g.data(),T(1));
                }
            std::vector<double> all;
            for (int q=0;q<nr;++q) if (!G[q].empty())
                {
                eigh(dim_[j+1][q],G[q],e[q]);
                for (double& v : e[q]) { v = std::max(v,0.0); all.push_back(v); }
                }
            if (all.empty()) return -1;
            std::sort(all.begin(),all.end(),std::greater<double>());
            if (!(all[0]>0)) return -1;
            int keep = kept(all,cutoff,maxdim);
            double least = all[keep-1];
            std::vector<int> num(nr,0);
            int room = keep;
            for (int q=0;q<nr;++q)
                {
                for (double v : e[q]) if (v>least) ++num[q];
                room -= num[q];
                }
            for (int q=0;q<nr;++q) // the weights equal to the last one kept
                for (double v : e[q]) if (v==least && room>0) { ++num[q]; --room; }
            for (int q=0;q<nr;++q) if (num[q]>0)
                {
                int full = std::min(rank[j+1][q],block_dim(std::min(rank[j+1][q],maxdim)));
                if (size[j+1][q]<full && num[q]+BLOCK_OVERSAMPLING>size[j+1][q])
                    { size[j+1][q] = std::min(full,2*size[j+1][q]); shorter = true; }
                }
            C.assign(nr,Vec());
            std::vector<Vec> V(nr);
            for (int q=0;q<nr;++q) if (num[q]>0)
                {
                int b = dim_[j+1][q];
                V[q].resize((size_t)b*num[q]);
                C[q].resize((size_t)b*num[q]);
                for (int k=0;k<num[q];++k)
                    {
                    double s = std::sqrt(e[q][b-1-k]);
                    T const* v = G[q].data()+(size_t)b*(b-1-k);
                    for (int i=0;i<b;++i)
                        {
                        V[q][i+(size_t)b*k] = v[i]/s;
                        C[q][k+(size_t)num[q]*i] = s*conj_(v[i]);
                        }
                    }
                }
            for (auto& b : out[j])
                {
                int c = dim_[j+1][b.r], k = left[b.l], m = num[b.r];
                Vec y((size_t)k*m);
                if (k>0 && m>0) gemm(false,false,k,m,c,b.m.data(),V[b.r].data(),y.data());
                b.m.swap(y);
                }
            left = num;
            }
        return shorter ? 1 : 0;
        }

    // the elements of an MPO tensor by (left state, s) or (right state, s)
    std::vector<std::vector<WElem>>
    by_site(BTerm const& t, int j, bool from_left) const
        {
        int d = (int)sq[j].size();
        std::vector<std::vector<WElem>> by((size_t)t.nk(from_left ? j : j+1)*d);
        if (t.id) for (int s=0;s<d;++s) by[s].push_back({0,s,s,0,T(1)});
        for (auto const& e : t.w[j]) by[(from_left ? e.k : e.r)*d+e.s].push_back(e);
        return by;
        }

    // The state, its centre and its flux on the last site. A link carries
    // minus the charge of its left, with arrow Out on the tensor left of it.
    MPS
    result()
        {
        std::vector<Index> link(n+1);
        std::vector<std::vector<int>> where(n+1); // label -> block of the link
        where[0] = {0};
        where[n].assign(charge[n].size(),0);
        for (int j=1;j<n;++j)
            {
            Index::qnstorage qs;
            for (size_t q=0;q<charge[j].size();++q)
                {
                where[j].push_back(dim_[j][q]>0 ? (int)qs.size() : -1);
                if (dim_[j][q]>0) qs.emplace_back(-charge[j][q],(long)dim_[j][q]);
                }
            link[j] = Index(std::move(qs),Out,TagSet(tinyformat::format("Link,l=%d",j)));
            }
        MPS psi(n);
        for (int j=0;j<n;++j)
            {
            std::vector<Index> ord;
            if (j>0) ord.push_back(dag(link[j]));
            ord.push_back(sites[j]);
            if (j<n-1) ord.push_back(link[j+1]);
            auto is = IndexSet(ord);
            QDense<T> D(is,j==n-1 ? charge[n][0] : QN());
            std::map<std::vector<long>,OBlock const*> mine;
            std::vector<int> bs, is0; // block of each site state, place in it
            for (int b=1;b<=nblock(sites[j]);++b)
                for (int i=0;i<blocksize(sites[j],b);++i) { bs.push_back(b-1); is0.push_back(i); }
            std::map<std::vector<long>,long> offset;
            for (auto const& bo : D.offsets)
                offset[std::vector<long>(bo.block.begin(),bo.block.end())] = bo.offset;
            for (auto const& b : out[j])
                {
                size_t k = dim_[j][b.l], c = j<n-1 ? dim_[j+1][b.r] : 1;
                if (k==0 || c==0) continue;
                std::vector<long> key;
                if (j>0) key.push_back(where[j][b.l]);
                key.push_back(bs[b.o]);
                if (j<n-1) key.push_back(where[j+1][b.r]);
                auto it = offset.find(key);
                if (it==offset.end())
                    throw std::runtime_error("sketch: a block outside the sector");
                size_t ds = blocksize(sites[j],bs[b.o]+1);
                T* v = D.data()+it->second;
                for (size_t i=0;i<c;++i) for (size_t a=0;a<k;++a)
                    v[a+k*(is0[b.o]+ds*i)] = b.m[a+k*i];
                }
            psi.set(j+1,ITensor(is,std::move(D)));
            }
        psi.leftLim(n-1);
        psi.rightLim(n+1);
        return psi;
        }
    };

// sum_i c_i K_i|x_i> on QN indices, as compress_sum(); false when the terms
// are not in one sector or nothing is left, and psi is not touched then
inline bool
compress_blocks(std::vector<Term> const& terms, int maxdim, double cutoff,
                std::mt19937_64& rng, MPS& psi, bool start_full=false)
    {
    if (terms.empty()) throw std::invalid_argument("sketch: no terms");
    int n = length(*terms[0].x);
    bool complex_ = false;
    for (auto const& t : terms)
        {
        if (length(*t.x)!=n || (t.K && length(*t.K)!=n))
            throw std::invalid_argument("sketch: terms of different lengths");
        if (t.c.imag()!=0) complex_ = true;
        for (int j=1;j<=n;++j)
            {
            if (!hasQNs((*t.x)(j)) || (t.K && !hasQNs((*t.K)(j)))) return false;
            if (!(*t.x)(j).store() || (t.K && !(*t.K)(j).store())) return false;
            if (isComplex((*t.x)(j)) || (t.K && isComplex((*t.K)(j)))) complex_ = true;
            }
        }
    if (n<2) return false;
    if (complex_)
        {
        BlockSum<Cplx> s(terms,maxdim,cutoff,rng);
        s.start_full = start_full;
        return s.run(psi);
        }
    BlockSum<double> s(terms,maxdim,cutoff,rng);
    s.start_full = start_full;
    return s.run(psi);
    }

} // namespace sketch
