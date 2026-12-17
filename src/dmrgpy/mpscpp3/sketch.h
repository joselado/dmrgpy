// The compressed sum of MPO-MPS products by a random sketch, successive
// randomized compression (SRC): the port of pyitensor/sketch.py.
//
//     sum_i c_i K_i |x_i>,   K_i an MPO or the identity
//
// C. Camano, E. N. Epperly and J. A. Tropp, arXiv:2504.06475, Quantum 10,
// 2022 (2026): Algorithm 1, the sum of their Sec. 3.6 and the oversampling
// of their Sec. 3.4. Three sweeps: the sketches of the left part of every
// term with random product states, the new tensors from the right as the Q
// of a QR of the samples, and the truncation from the sketch dimension to
// MaxDim and Cutoff from the left. The last one is needed in a recursion,
// where the error of a bare sketch grows; see sketch.py.
//
// The work is on plain column-major arrays, real when every tensor and
// coefficient is. Layouts: x(a,s,b), w(k,o,s,r), a sketch S(l,a,k), a right
// carry P(b,r,c). The s of x may be a pair (s,t) whose second leg the MPO
// does not touch, which is how a product of two MPOs is a sum of one term
// (product()). Dense indices only: a sketch has no blocks, so the
// callers do not come here in a conserved sector. Every error is a C++
// exception, never ITensor's Error(), which aborts the process.
#pragma once
#include <algorithm>
#include <cmath>
#include <random>
#include <stdexcept>
#include <type_traits>
#include <vector>

// ITensor wraps dsyev and zheev only, which are several times slower than
// the divide-and-conquer drivers at the sizes of a truncation.
#if defined(PLATFORM_lapack)
extern "C" {
void dsyevd_(const char*, const char*, const int*, double*, const int*,
             double*, double*, const int*, int*, const int*, int*);
void zheevd_(const char*, const char*, const int*, std::complex<double>*,
             const int*, double*, std::complex<double>*, const int*, double*,
             const int*, int*, const int*, int*);
}
#define DMRGPY_SKETCH_EVD
#endif

namespace sketch {

using namespace itensor;

// One term: coefficient, MPO (nullptr for the identity) and MPS
struct Term
    {
    Cplx c;
    MPO const* K;
    MPS const* x;
    };

inline int
sketch_dim(int dim) { return std::max((int)std::ceil(1.5*dim),dim+10); }

inline double conj_(double z) { return z; }
inline Cplx conj_(Cplx z) { return std::conj(z); }
inline double abs2(double z) { return z*z; }
inline double abs2(Cplx z) { return std::norm(z); }

template<typename T>
void
gemm(bool ta, bool tb, int m, int n, int k, T const* A, T const* B, T* C, T beta=T(0))
    {
    if (m==0 || n==0) return;
    gemm_wrapper(ta,tb,m,n,k,T(1),A,B,beta,C);
    }

// Q of the QR of the m x n matrix Y, with min(m,n) columns
inline void
qr_q(int m, int n, std::vector<double>& Y)
    {
    LAPACK_INT M=m, N=n, K=std::min(m,n), info=0;
    std::vector<double> tau(K);
    dgeqrf_wrapper(&M,&N,Y.data(),&M,tau.data(),&info);
    if (info==0) dorgqr_wrapper(&M,&K,&K,Y.data(),&M,tau.data(),&info);
    if (info!=0) throw std::runtime_error("sketch: the QR failed");
    Y.resize((size_t)m*K);
    }

inline void
qr_q(int m, int n, std::vector<Cplx>& Y)
    {
    LAPACK_INT M=m, N=n, K=std::min(m,n), info=0;
    std::vector<LAPACK_COMPLEX> tau(K);
    zgeqrf_wrapper(&M,&N,Y.data(),&M,tau.data(),&info);
    if (info==0) zungqr_wrapper(&M,&K,&K,Y.data(),&M,tau.data(),&info);
    if (info!=0) throw std::runtime_error("sketch: the QR failed");
    Y.resize((size_t)m*K);
    }

// Eigenvalues (ascending) and eigenvectors (in A) of a Hermitian matrix
inline void
eigh(int n, std::vector<double>& A, std::vector<double>& d)
    {
    LAPACK_INT info = 0;
    d.resize(n);
#ifdef DMRGPY_SKETCH_EVD
    int lwork=-1, liwork=-1, iw=0;
    double w=0;
    dsyevd_("V","U",&n,A.data(),&n,d.data(),&w,&lwork,&iw,&liwork,&info);
    lwork = (int)w; liwork = iw;
    std::vector<double> work(lwork);
    std::vector<int> iwork(liwork);
    dsyevd_("V","U",&n,A.data(),&n,d.data(),work.data(),&lwork,iwork.data(),&liwork,&info);
#else
    dsyev_wrapper('V','U',n,A.data(),d.data(),info);
#endif
    if (info!=0) throw std::runtime_error("sketch: the eigensolver failed");
    }

inline void
eigh(int n, std::vector<Cplx>& A, std::vector<double>& d)
    {
    d.resize(n);
#ifdef DMRGPY_SKETCH_EVD
    int info=0, lwork=-1, lrwork=-1, liwork=-1, iw=0;
    Cplx w=0; double rw=0;
    zheevd_("V","U",&n,A.data(),&n,d.data(),&w,&lwork,&rw,&lrwork,&iw,&liwork,&info);
    lwork = (int)w.real(); lrwork = (int)rw; liwork = iw;
    std::vector<Cplx> work(lwork);
    std::vector<double> rwork(lrwork);
    std::vector<int> iwork(liwork);
    zheevd_("V","U",&n,A.data(),&n,d.data(),work.data(),&lwork,rwork.data(),&lrwork,
            iwork.data(),&liwork,&info);
#else
    auto info = zheev_wrapper(n,A.data(),d.data());
#endif
    if (info!=0) throw std::runtime_error("sketch: the eigensolver failed");
    }

// A site tensor as a plain array, with its dimensions
template<typename T>
struct Site
    {
    std::vector<T> v;
    int a = 1, o = 1, s = 1, b = 1; // left link, out leg (MPO), site, right link
    };

template<typename T>
std::vector<T>
to_array(ITensor A, std::vector<Index> const& order)
    {
    size_t size = 1;
    for (auto const& i : order) size *= dim(i);
    A = permute(A,IndexSet(order));
    std::vector<T> out;
    out.reserve(size);
    if constexpr (std::is_same<T,double>::value)
        A.visit([&out](double z) { out.push_back(z); });
    else
        A.visit([&out](Cplx z) { out.push_back(z); });
    if (out.size()!=size)
        throw std::runtime_error("sketch: a site tensor is not stored densely");
    return out;
    }

inline Index
site_leg(ITensor const& A)
    {
    for (auto const& i : inds(A)) if (hasTags(i,"Site")) return i;
    throw std::runtime_error("sketch: a site tensor without a site leg");
    }

// the unprimed site leg of an MPO tensor
inline Index
in_leg(ITensor const& A)
    {
    for (auto const& i : inds(A)) if (hasTags(i,"Site") && i.primeLevel()==0) return i;
    throw std::runtime_error("sketch: an MPO tensor without an unprimed site leg");
    }

// The truncation rule of the package: the largest number of small weights
// whose sum stays within cutoff times the total, at most maxdim kept.
// s2: weights, largest first.
inline int
kept(std::vector<double> const& s2, double cutoff, int maxdim)
    {
    double total = 0;
    for (double p : s2) total += p;
    if (!(total>0)) return 1;
    int n = (int)s2.size(), keep = n;
    double lost = 0;
    while (keep>1)
        {
        lost += s2[keep-1]/total;
        if (keep<=maxdim && lost>cutoff) break;
        --keep;
        }
    // a direction of rounding only has no left vector
    while (keep>1 && !(s2[keep-1]>1e-28*s2[0])) --keep;
    return keep;
    }

template<typename T>
class Sum
    {
    public:
    Sum(std::vector<Term> const& terms, int maxdim, double cutoff,
        std::mt19937_64& rng)
        : nt((int)terms.size()), n(length(*terms[0].x)), maxdim(maxdim),
          cutoff(cutoff), rng(rng)
        {
        c.resize(nt); X.resize(nt); W.resize(nt);
        for (int t=0;t<nt;++t)
            {
            if constexpr (std::is_same<T,double>::value) c[t] = terms[t].c.real();
            else c[t] = terms[t].c;
            load(terms[t],X[t],W[t]);
            }
        for (int j=1;j<=n;++j) sites.push_back(noPrime(site_leg((*terms[0].x)(j))));
        set_ranks();
        }

    // A B, B acting first, B read as a state of the pairs (s',s)
    Sum(MPO const& A, MPO const& B, int maxdim, double cutoff, std::mt19937_64& rng)
        : nt(1), n(length(B)), maxdim(maxdim), cutoff(cutoff), rng(rng), c(1,T(1))
        {
        X.resize(1); W.resize(1);
        load_mpo(A,W[0]);
        load_mpo(B,X[0]);
        for (auto& x : X[0]) { x.s *= x.o; x.o = 1; }
        set_ranks();
        }

    MPO
    run_product(MPO const& like)
        {
        solve();
        MPO res = like;
        auto link = new_links();
        for (int j=1;j<=n;++j)
            {
            auto s = in_leg(like(j));
            std::vector<Index> ord;
            if (j>1) ord.push_back(link[j-1]);
            ord.push_back(prime(s));
            ord.push_back(s);
            if (j<n) ord.push_back(link[j]);
            res.ref(j) = ITensor(IndexSet(ord),Dense<T>(std::move(out[j-1].v)));
            }
        res.leftLim(n-1);
        res.rightLim(n+1);
        return res;
        }

    MPS
    run() { solve(); return result(); }

    private:
    int nt, n, maxdim;
    double cutoff;
    std::mt19937_64& rng;
    std::vector<T> c;
    std::vector<std::vector<Site<T>>> X, W;
    std::vector<Index> sites;
    std::vector<int> rank, od; // rank of each bond, dimension of each out leg
    int top = 1;
    std::vector<Site<T>> out;

    void
    set_ranks()
        {
        for (int j=0;j<n;++j)
            od.push_back(W[0].empty() ? X[0][j].s : W[0][j].o*(X[0][j].s/W[0][j].s));
        // the largest rank of each bond j|j+1
        std::vector<double> left(n,1), right(n+1,1);
        for (int j=1;j<n;++j) left[j] = std::min(left[j-1]*od[j-1],1e9);
        for (int j=n-1;j>0;--j) right[j] = std::min(right[j+1]*od[j],1e9);
        rank.assign(n,1);
        top = 1;
        for (int j=1;j<n;++j)
            {
            double b = 0;
            for (int t=0;t<nt;++t)
                b += (double)X[t][j-1].b*(W[t].empty() ? 1 : W[t][j-1].b);
            rank[j] = (int)std::min(std::min(left[j],right[j]),b);
            top = std::max(top,rank[j]);
            }
        }

    void
    solve()
        {
        int widest = 1;
        for (auto const& x : X) for (auto const& t : x) widest = std::max(widest,t.b);
        int full = std::min(top,sketch_dim(std::min(top,maxdim)));
        int size = std::min(full,sketch_dim((int)std::ceil(1.2*widest)));
        while (!pass(size,full)) size = std::min(full,2*size);
        }

    // the site tensors (k,o,s,r) of an MPO
    void
    load_mpo(MPO const& K, std::vector<Site<T>>& w)
        {
        w.resize(n);
        for (int j=1;j<=n;++j)
            {
            auto s = in_leg(K(j));
            std::vector<Index> ow;
            if (auto l = leftLinkIndex(K,j)) { ow.push_back(l); w[j-1].a = dim(l); }
            ow.push_back(prime(s)); w[j-1].o = dim(s);
            ow.push_back(s); w[j-1].s = dim(s);
            if (auto l = rightLinkIndex(K,j)) { ow.push_back(l); w[j-1].b = dim(l); }
            w[j-1].v = to_array<T>(K(j),ow);
            }
        }

    void
    load(Term const& t, std::vector<Site<T>>& x, std::vector<Site<T>>& w)
        {
        auto const& psi = *t.x;
        x.resize(n);
        if (t.K) w.resize(n);
        for (int j=1;j<=n;++j)
            {
            auto s = site_leg(psi(j));
            std::vector<Index> ord;
            // a bond without a link (a product state) has dimension 1
            if (auto l = leftLinkIndex(psi,j)) { ord.push_back(l); x[j-1].a = dim(l); }
            ord.push_back(s); x[j-1].s = dim(s);
            if (auto l = rightLinkIndex(psi,j)) { ord.push_back(l); x[j-1].b = dim(l); }
            x[j-1].v = to_array<T>(psi(j),ord);
            if (!t.K) continue;
            auto const& K = *t.K;
            Index so;
            for (auto const& i : inds(K(j))) if (hasTags(i,"Site") && i!=s) so = i;
            std::vector<Index> ow;
            if (auto l = leftLinkIndex(K,j)) { ow.push_back(l); w[j-1].a = dim(l); }
            ow.push_back(so); w[j-1].o = dim(so);
            ow.push_back(s); w[j-1].s = dim(s);
            if (auto l = rightLinkIndex(K,j)) { ow.push_back(l); w[j-1].b = dim(l); }
            w[j-1].v = to_array<T>(K(j),ow);
            }
        }

    // random vectors as rows, uniform on the sphere of norm sqrt(d)
    std::vector<double>
    random_states(int L, int d)
        {
        std::normal_distribution<double> g;
        std::vector<double> om((size_t)L*d);
        for (int l=0;l<L;++l)
            {
            double s = 0;
            for (int i=0;i<d;++i) { double z = g(rng); om[l+(size_t)L*i] = z; s += z*z; }
            for (int i=0;i<d;++i) om[l+(size_t)L*i] *= std::sqrt(d/s);
            }
        return om;
        }

    // S(l,a,k) of one term moved over a site
    std::vector<T>
    move_sketch(std::vector<T> const& S, int L, Site<T> const& x, Site<T> const* w,
                std::vector<double> const& om) const
        {
        int k = w ? w->a : 1, r = w ? w->b : 1, o = w ? w->o : x.s;
        int m = w ? w->s : x.s, e = x.s/m; // e: the leg the MPO leaves alone
        std::vector<T> t((size_t)L*x.s*x.b*k), S2((size_t)L*x.b*r,T(0));
        for (int q=0;q<k;++q)
            gemm(false,false,L,x.s*x.b,x.a,S.data()+(size_t)L*x.a*q,x.v.data(),
                 t.data()+(size_t)L*x.s*x.b*q);
        std::vector<T> f(L);
        for (int rr=0;rr<r;++rr) for (int tt=0;tt<e;++tt)
        for (int s=0;s<m;++s) for (int q=0;q<k;++q)
            {
            // f(l) = sum_o om(l,o) w(q,o,s,rr)
            bool any = false;
            std::fill(f.begin(),f.end(),T(0));
            for (int i=0;i<o;++i)
                {
                T z = w ? w->v[q+(size_t)k*(i+(size_t)o*(s+(size_t)m*rr))]
                        : T(i==s ? 1 : 0);
                if (z==T(0)) continue;
                any = true;
                for (int l=0;l<L;++l) f[l] += om[l+(size_t)L*(i+o*tt)]*z;
                }
            if (!any) continue;
            for (int b=0;b<x.b;++b)
                {
                T const* p = t.data()+(size_t)L*(s+m*tt+(size_t)x.s*(b+(size_t)x.b*q));
                T* y = S2.data()+(size_t)L*(b+(size_t)x.b*rr);
                for (int l=0;l<L;++l) y[l] += f[l]*p[l];
                }
            }
        return S2;
        }

    // A term of one site with the kept basis on its right, [(a k),(o c)]
    std::vector<T>
    carried(Site<T> const& x, Site<T> const* w, std::vector<T> const& P, int cdim) const
        {
        int r = w ? w->b : 1;
        std::vector<T> t((size_t)x.a*x.s*r*cdim);
        gemm(false,false,x.a*x.s,r*cdim,x.b,x.v.data(),P.data(),t.data());
        if (!w) return t;
        int k = w->a, o = w->o, ws = w->s, e = x.s/ws;
        if (e>1) // (a,s,t,r,c) -> (a,s,r,t,c)
            {
            std::vector<T> u(t.size());
            size_t as = (size_t)x.a*ws;
            for (int q=0;q<cdim;++q) for (int rr=0;rr<r;++rr) for (int tt=0;tt<e;++tt)
                std::copy_n(t.data()+as*(tt+(size_t)e*(rr+(size_t)r*q)),as,
                            u.data()+as*(rr+(size_t)r*(tt+(size_t)e*q)));
            t.swap(u);
            }
        std::vector<T> m((size_t)x.a*k*o*e*cdim), wt((size_t)k*o*ws*r);
        for (size_t i=0;i<(size_t)k*o;++i) for (size_t j=0;j<(size_t)ws*r;++j)
            wt[j+(size_t)ws*r*i] = w->v[i+(size_t)k*o*j];
        for (int q=0;q<e*cdim;++q)
            gemm(false,false,x.a,k*o,ws*r,t.data()+(size_t)x.a*ws*r*q,wt.data(),
                 m.data()+(size_t)x.a*k*o*q);
        return m;
        }

    Site<T> const*
    mpo(int t, int j) const { return W[t].empty() ? nullptr : &W[t][j]; }

    // One pass with L product states; false when a bond kept so much that
    // the sketch was too small for it
    bool
    pass(int L, int full)
        {
        std::vector<std::vector<std::vector<T>>> S(n);
        S[0].assign(nt,std::vector<T>(L,T(1)));
        for (int j=0;j+1<n;++j)
            {
            auto om = random_states(L,od[j]);
            double total = 0;
            S[j+1].resize(nt);
            for (int t=0;t<nt;++t)
                {
                S[j+1][t] = move_sketch(S[j][t],L,X[t][j],mpo(t,j),om);
                for (T z : S[j+1][t]) total += abs2(z);
                }
            if (total>0) for (auto& s : S[j+1]) for (T& z : s) z *= 1.0/std::sqrt(total);
            }
        out.assign(n,Site<T>());
        std::vector<std::vector<T>> P(nt);
        for (int t=0;t<nt;++t) P[t].assign(1,c[t]);
        int cdim = 1;
        for (int j=n-1;j>=0;--j)
            {
            int d = od[j], rows = d*cdim;
            std::vector<std::vector<T>> M(nt);
            for (int t=0;t<nt;++t) M[t] = carried(X[t][j],mpo(t,j),P[t],cdim);
            auto& q = out[j];
            q.s = d; q.b = cdim;
            if (j==0)
                {
                q.v = M[0];
                for (int t=1;t<nt;++t) for (size_t i=0;i<q.v.size();++i) q.v[i] += M[t][i];
                break;
                }
            int num = std::min(L,rank[j]);
            std::vector<T> Y((size_t)rows*num), Yt((size_t)num*rows,T(0)), Sn;
            for (int t=0;t<nt;++t)
                {
                int ak = X[t][j].a*(mpo(t,j) ? mpo(t,j)->a : 1);
                Sn.resize((size_t)num*ak);
                for (int i=0;i<ak;++i)
                    std::copy_n(S[j][t].data()+(size_t)L*i,num,Sn.data()+(size_t)num*i);
                gemm(false,false,num,rows,ak,Sn.data(),M[t].data(),Yt.data(),T(1));
                }
            for (int i=0;i<rows;++i) for (int l=0;l<num;++l)
                Y[i+(size_t)rows*l] = Yt[l+(size_t)num*i];
            qr_q(rows,num,Y);
            int kk = std::min(rows,num);
            q.a = kk;
            q.v.resize((size_t)kk*rows);
            for (int i=0;i<rows;++i) for (int k=0;k<kk;++k)
                q.v[k+(size_t)kk*i] = Y[i+(size_t)rows*k];
            for (T& z : Y) z = conj_(z);
            for (int t=0;t<nt;++t)
                {
                int ak = (int)(M[t].size()/rows);
                P[t].resize((size_t)ak*kk);
                gemm(false,false,ak,kk,rows,M[t].data(),Y.data(),P[t].data());
                }
            cdim = kk;
            }
        // the truncation from the left
        std::vector<T> C(1,T(1));
        int left = 1;
        for (int j=0;j+1<n;++j)
            {
            auto& q = out[j];
            int rows = left*q.s, b = q.b;
            std::vector<T> M((size_t)rows*b);
            gemm(false,false,left,q.s*b,q.a,C.data(),q.v.data(),M.data());
            std::vector<T> Mc(M), G((size_t)b*b);
            for (T& z : Mc) z = conj_(z);
            gemm(true,false,b,b,rows,Mc.data(),M.data(),G.data());
            std::vector<double> e, s2(b);
            eigh(b,G,e);
            for (int i=0;i<b;++i) s2[i] = std::max(e[b-1-i],0.0);
            int keep = kept(s2,cutoff,maxdim);
            int num = std::min(L,rank[j+1]);
            if (num<rank[j+1] && sketch_dim(keep)>num && L<full) return false;
            std::vector<T> V((size_t)b*keep);
            for (int k=0;k<keep;++k)
                std::copy_n(G.data()+(size_t)b*(b-1-k),b,V.data()+(size_t)b*k);
            q.v.resize((size_t)rows*keep);
            gemm(false,false,rows,keep,b,M.data(),V.data(),q.v.data());
            C.resize((size_t)keep*b);
            for (int k=0;k<keep;++k)
                {
                double s = std::sqrt(s2[k]);
                if (s>0) for (int i=0;i<rows;++i) q.v[i+(size_t)rows*k] /= s;
                for (int i=0;i<b;++i) C[k+(size_t)keep*i] = s*conj_(V[i+(size_t)b*k]);
                }
            q.a = left; q.b = keep;
            left = keep;
            }
        auto& q = out[n-1];
        std::vector<T> last((size_t)left*q.s*q.b);
        gemm(false,false,left,q.s*q.b,q.a,C.data(),q.v.data(),last.data());
        q.v = last; q.a = left;
        return true;
        }

    std::vector<Index>
    new_links() const
        {
        std::vector<Index> link(n+1);
        for (int j=1;j<n;++j)
            link[j] = Index(out[j-1].b,TagSet(tinyformat::format("Link,l=%d",j)));
        return link;
        }

    MPS
    result()
        {
        MPS psi(n);
        auto link = new_links();
        for (int j=1;j<=n;++j)
            {
            std::vector<Index> ord;
            if (j>1) ord.push_back(link[j-1]);
            ord.push_back(sites[j-1]);
            if (j<n) ord.push_back(link[j]);
            psi.set(j,ITensor(IndexSet(ord),Dense<T>(std::move(out[j-1].v))));
            }
        psi.leftLim(n-1);
        psi.rightLim(n+1);
        return psi;
        }
    };

// sum_i c_i K_i|x_i> at bond dimension at most maxdim, discarding at most
// cutoff of the weight at each bond, with centre n and unprimed site legs
inline MPS
compress_sum(std::vector<Term> const& terms, int maxdim, double cutoff,
             std::mt19937_64& rng)
    {
    if (terms.empty()) throw std::invalid_argument("sketch: no terms");
    int n = length(*terms[0].x);
    if (n<2) throw std::invalid_argument("sketch: two sites or more are needed");
    bool complex_ = false;
    for (auto const& t : terms)
        {
        if (length(*t.x)!=n || (t.K && length(*t.K)!=n))
            throw std::invalid_argument("sketch: terms of different lengths");
        if (t.c.imag()!=0) complex_ = true;
        for (int j=1;j<=n;++j)
            if (isComplex((*t.x)(j)) || (t.K && isComplex((*t.K)(j)))) complex_ = true;
        }
    if (complex_) return Sum<Cplx>(terms,maxdim,cutoff,rng).run();
    return Sum<double>(terms,maxdim,cutoff,rng).run();
    }

// The MPO of A B, B acting first, with the legs (s, s') of an MPO. The
// cutoff is relative to the Frobenius norm of the product.
inline MPO
product(MPO const& A, MPO const& B, int maxdim, double cutoff, std::mt19937_64& rng)
    {
    int n = length(A);
    if (n<2 || length(B)!=n)
        throw std::invalid_argument("sketch: two MPOs of one length, of two sites or more");
    bool complex_ = false;
    for (int j=1;j<=n;++j)
        {
        if (in_leg(A(j))!=in_leg(B(j)))
            throw std::invalid_argument("sketch: MPOs on different sites");
        if (isComplex(A(j)) || isComplex(B(j))) complex_ = true;
        }
    if (complex_) return Sum<Cplx>(A,B,maxdim,cutoff,rng).run_product(A);
    return Sum<double>(A,B,maxdim,cutoff,rng).run_product(A);
    }

} // namespace sketch
