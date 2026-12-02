// An uncontracted operator: a sum of MPO terms kept as a set, the port of
// pyitensor/mposet.py.
//
//     O = sum_k c_k W_k^(n_k) ... W_k^(2) W_k^(1) + s
//
// Each term is a coefficient times a product of MPO layers, the first layer
// acting first, and s is a scalar. Nothing is added or multiplied into one
// MPO, so the sum and the products are never compressed and O is the
// operator it says it is to round-off, at any size and cutoff. The
// coefficients and the scalar stay numbers outside the tensors: changing
// them does not touch an environment.
//
// It gives <a|O|b> with nothing truncated, the environments of a two-site
// sweep (one per term, sharing the bra) and the local two-site action, the
// sum of the local actions of the terms plus s times the vector. ITensor's
// LocalMPOSet sums MPOs lazily in the same spirit but has no coefficients,
// no scalar, no product of layers and no <a|.|b>, so the environments are
// built here, as Chain::implicit_factor does.
//
// Layers of one product get the site legs of layer k at prime levels
// p_k -> p_{k+1}, p_0 = 0, p_n = 1 and p_k = MID_PLEV + k in between, and
// their links primed by LINK_PLEV + k, so the same MPO can appear twice in
// one term (H H) without its legs meeting; the last layer ends at prime
// level 1, as a single MPO does. Every error is a C++ exception, never
// ITensor's Error(), which aborts the process.
#pragma once
#include <stdexcept>
#include <vector>

namespace opset {

using namespace itensor;

static const int MID_PLEV = 100;
static const int LINK_PLEV = 1000;

struct OperatorSet
    {
    std::vector<Cplx> coefs;
    // pieces[k][i-1]: the site tensors of term k at site i, one per layer
    std::vector<std::vector<std::vector<ITensor>>> pieces;
    Cplx scalar = 0.0;
    int len = 0;

    void
    add(Cplx coef, std::vector<MPO> const& layers)
        {
        if (layers.empty())
            throw std::invalid_argument("OperatorSet::add: a term needs at least one MPO layer; a number goes in the scalar");
        int n = length(layers[0]);
        for (auto const& W : layers)
            if (length(W)!=n)
                throw std::invalid_argument("OperatorSet::add: the layers of a term have different lengths");
        if (len!=0 && n!=len)
            throw std::invalid_argument("OperatorSet::add: the terms have different lengths");
        len = n;
        int K = static_cast<int>(layers.size());
        std::vector<int> pl(K+1);
        pl[0] = 0; pl[K] = 1;
        for (int k=1;k<K;++k) pl[k] = MID_PLEV + k;
        std::vector<std::vector<ITensor>> term(n);
        for (int i=1;i<=n;++i)
            for (int k=0;k<K;++k)
                {
                ITensor W = layers[k].A(i);
                if (K>1)
                    {
                    // out leg first, then the in leg: p_{k+1} != 0
                    W.mapPrime(1,pl[k+1],TagSet("Site"));
                    W.mapPrime(0,pl[k],TagSet("Site"));
                    W.prime(LINK_PLEV+k,TagSet("Link"));
                    }
                term[i-1].push_back(W);
                }
        coefs.push_back(coef);
        pieces.push_back(std::move(term));
        }

    int nterms() const { return static_cast<int>(coefs.size()); }

    // [<a|P_k|b>] without the coefficients, and <a|b> as the last entry.
    std::vector<Cplx>
    term_matrix_elements(MPS const& a, MPS const& b) const
        {
        int n = length(b);
        if (length(a)!=n || n!=len)
            throw std::invalid_argument("OperatorSet: the states and the operator have different lengths");
        std::vector<Cplx> out;
        for (auto const& term : pieces)
            {
            ITensor E;
            for (int i=1;i<=n;++i)
                {
                ITensor T = E ? E*b.A(i) : b.A(i);
                for (auto const& W : term[i-1]) T *= W;
                T *= dag(prime(a.A(i)));
                E = T;
                }
            out.push_back(eltC(E));
            }
        ITensor E;
        for (int i=1;i<=n;++i)
            {
            ITensor T = E ? E*b.A(i) : b.A(i);
            T *= dag(prime(a.A(i),"Link"));
            E = T;
            }
        out.push_back(eltC(E));
        return out;
        }

    Cplx
    matrix_element(MPS const& a, MPS const& b) const
        {
        auto v = term_matrix_elements(a,b);
        Cplx s = scalar*v.back();
        for (int k=0;k<nterms();++k) s += coefs[k]*v[k];
        return s;
        }

    // One more site of the environments of x: E[k] for term k, from
    // prev (empty tensors at the edge). The bra is x primed, as in
    // Chain::implicit_factor.
    std::vector<ITensor>
    extend(std::vector<ITensor> const& prev, MPS const& x, int i) const
        {
        std::vector<ITensor> out(nterms());
        ITensor bra = dag(prime(x.A(i)));
        for (int k=0;k<nterms();++k)
            {
            ITensor T = (!prev.empty() && prev[k]) ? prev[k]*x.A(i) : x.A(i);
            for (auto const& W : pieces[k][i-1]) T *= W;
            T *= bra;
            out[k] = T;
            }
        return out;
        }

    // The local action at bond (i,i+1) on v = x.A(i)*x.A(i+1), with L the
    // environments through site i-1 and R from site i+2 (empty at an edge).
    ITensor
    product(std::vector<ITensor> const& L, std::vector<ITensor> const& R,
            ITensor const& v, int i) const
        {
        ITensor out;
        for (int k=0;k<nterms();++k)
            {
            ITensor w = v;
            if (!L.empty() && L[k]) w *= L[k];
            for (auto const& W : pieces[k][i-1]) w *= W;
            for (auto const& W : pieces[k][i]) w *= W;
            if (!R.empty() && R[k]) w *= R[k];
            w.noPrime();
            scale(w,coefs[k]);
            if (k==0) out = w;
            else out += w;
            }
        if (scalar!=Cplx(0.0))
            {
            ITensor sv = v;
            scale(sv,scalar);
            out += sv;
            }
        return out;
        }

    // T *= z, by a real number when z is real: a complex scalar turns real
    // storage complex, and every later step of a real solve would then
    // run in complex arithmetic (about 3 times the cost, measured on v3).
    static void
    scale(ITensor& T, Cplx z)
        {
        if (z.imag()==0.0) T *= z.real();
        else T *= z;
        }
    };

} // namespace opset
