// In-process Python/C++ interface for the ITensor v3 backend -- a straight
// port of mpscpp2/bindings.cc (same Chain session class, same pybind11
// surface exposed to Python) built against ITensor v3 instead of v2. See
// mpscpp3/chain_session.h for the actual v2->v3 API porting notes.
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <pybind11/complex.h>
#include <pybind11/numpy.h>
#include <optional>
#include <limits> // std::numeric_limits<double>::quiet_NaN() (gs_energy_generalized's lam0 default)
#include "itensor_error.h" // ITensor's errors throw instead of abort(); first
#include "itensor/all.h"
#include "extra/all.h" // dmrgpy's own extra site types (spin-3/2, Z4, Boson-4, ...)

using namespace itensor;
using namespace std;

#include "check_task.h" // get_bool/get_str/get_int_value/... (get_sites.h needs these)
#include "get_sites.h" // SpinX, incl. the in-memory std::vector<int> constructor
#include "mo_terms.h" // OpFactor/MOTerm + build_ampo/build_mpo
#include "tebd.h" // bond_hamiltonians/build_tebd_gates/tebd_step (Chain::quench_tebd/evolve_and_measure_tebd)
#include "chain_session.h" // Chain: the session/handle model

namespace py = pybind11;

static std::string
dmrgcpp_version()
    {
    return "0.1.0-itensor-v3";
    }

// Exercises real (compiled, not header-only-inline) ITensor code: builds a
// tiny spin-1/2 chain, its identity MPO (the same AutoMPO/MPO construction
// path that get_hamiltonian.h and friends use), and contracts it against
// itself via overlapC -- the same pattern operators.h::trace_mpo uses. If
// pybind11's ABI ever clashed with the vendored ITensor's C++14 build, this
// is where it would surface (a crash or bad value), not just at import time.
static double
itensor_smoke_test(int nsites)
    {
    auto sites = SpinHalf(nsites);
    auto ampo = AutoMPO(sites);
    ampo += 1.0,"Id",1;
    auto Id = toMPO(ampo);
    auto tr = traceC(Id).real();
    return tr;
    }

// Python hands term lists over as plain nested lists/tuples (matching
// MultiOperator.op's existing shape: [coeff, [name,site], ...] per term) --
// pybind11/stl.h + pybind11/complex.h auto-convert those to this pair/vector
// shape with no bindings needed for OpFactor/MOTerm themselves. This little
// adapter converts to the C++-side MOTerm that build_ampo/build_mpo expect.
using PyOpFactor = std::pair<std::string,int>;
using PyTerm = std::pair<std::complex<double>,std::vector<PyOpFactor>>;

static std::vector<MOTerm>
terms_from_python(std::vector<PyTerm> const& pyterms)
    {
    std::vector<MOTerm> out;
    out.reserve(pyterms.size());
    for (auto const& pt : pyterms)
        {
        MOTerm mt;
        mt.coef = pt.first;
        mt.factors.reserve(pt.second.size());
        for (auto const& f : pt.second) mt.factors.push_back(OpFactor{f.first,f.second});
        out.push_back(std::move(mt));
        }
    return out;
    }

// The element-by-element copy behind tensor_to_array: one eltC() per
// entry. Kept for storage that is not plain dense (a Diag tensor), and as
// the reference the block copy below reproduces to the bit.
static void
tensor_to_array_by_element(ITensor const& T, std::vector<Index> const& order,
                           std::vector<int> const& live, Cplx* data,
                           py::ssize_t total)
    {
    std::vector<IndexVal> ivs;
    for (int k : live) ivs.push_back(order[k]=1);
    std::vector<int> cnt(live.size(),1);
    for (py::ssize_t flat = 0; flat < total; ++flat)
        {
        data[flat] = T.eltC(ivs);
        // row-major: the last live index runs fastest
        for (int k = (int)live.size()-1; k >= 0; --k)
            {
            if (cnt[k] < dim(order[live[k]])) { ++cnt[k]; ivs[k] = (order[live[k]]=cnt[k]); break; }
            cnt[k] = 1; ivs[k] = (order[live[k]]=1);
            }
        }
    }

// Reads dense storage at the offsets eltC() would compute, sum_k
// stride_k*(i_k-1) with the strides of T's own IndexSet, walking the
// output in row-major order. A real entry becomes Cplx(x,0.), as GetElt
// returns it. Any other storage type answers false and is left alone.
struct DenseGather
    {
    std::vector<long> stride; // storage stride of each live output axis
    std::vector<long> extent; // dimension of each live output axis
    Cplx* out = nullptr;
    long total = 0;

    template<typename V>
    void
    gather(V const* src)
        {
        int nl = (int)extent.size();
        if (nl == 0) { if (total > 0) out[0] = Cplx(src[0]); return; }
        std::vector<long> cnt(nl,0);
        long off = 0;
        long last = stride[nl-1], nlast = extent[nl-1];
        long flat = 0;
        while (flat < total)
            {
            for (long j = 0; j < nlast; ++j) out[flat++] = Cplx(src[off+j*last]);
            // carry into the slower axes
            int k = nl-2;
            for (; k >= 0; --k)
                {
                if (++cnt[k] < extent[k]) { off += stride[k]; break; }
                off -= stride[k]*(extent[k]-1);
                cnt[k] = 0;
                }
            if (k < 0) break;
            }
        }
    bool operator()(DenseReal const& d) { gather(d.data()); return true; }
    bool operator()(DenseCplx const& d) { gather(d.data()); return true; }
    template<typename S>
    bool operator()(S const&) { return false; }
    };

// A dense copy of T with its indices in the given order, an absent
// (default-constructed) Index standing for a length-1 axis at an open end.
// Used to hand MPS and MPO site tensors to the tangent-space Krylov method
// and to the NumPy sweep of static observables (pyitensor/task.py,
// v3sweep.py). QN blocks are scattered into the dense layout first, so a
// conserved-sector state exports too. Dense storage is read in one strided
// pass (DenseGather); any other storage takes the eltC() route, and both
// give the same numbers to the bit.
static py::array_t<Cplx>
tensor_to_array(ITensor T, std::vector<Index> order)
    {
    if (hasQNs(T)) T = removeQNs(T);
    std::vector<py::ssize_t> shape;
    std::vector<int> live;
    for (int k = 0; k < (int)order.size(); ++k)
        {
        if (!order[k]) { shape.push_back(1); continue; }
        order[k] = removeQNs(order[k]);
        shape.push_back(dim(order[k]));
        live.push_back(k);
        }
    py::array_t<Cplx> out(shape);
    auto* data = out.mutable_data();
    py::ssize_t total = out.size();
    DenseGather g;
    bool done = false;
    ITensor const& Tc = T;
    auto const& is = Tc.inds();
    if (T.store() && is.order() == (int)live.size())
        {
        bool matched = true;
        for (int k : live)
            {
            int p = -1;
            for (int j = 0; j < is.order(); ++j) if (is[j] == order[k]) { p = j; break; }
            if (p < 0) { matched = false; break; }
            g.stride.push_back((long)is.stride(p));
            g.extent.push_back((long)dim(order[k]));
            }
        if (matched)
            {
            g.out = data; g.total = (long)total;
            done = applyFunc(g,Tc.store());
#ifdef USESCALE
            if (done)
                {
                auto sc = Tc.scale().real0();
                for (py::ssize_t f = 0; f < total; ++f) data[f] = data[f]*sc;
                }
#endif
            }
        }
    if (!done) tensor_to_array_by_element(T,order,live,data,total);
    return out;
    }

// Site tensors of an MPS as (left link, site, right link) arrays.
static std::vector<py::array_t<Cplx>>
mps_site_arrays(MPS const& psi)
    {
    int n = length(psi);
    std::vector<py::array_t<Cplx>> out;
    for (int i = 1; i <= n; ++i)
        {
        auto l = i > 1 ? linkIndex(psi,i-1) : Index();
        auto r = i < n ? linkIndex(psi,i) : Index();
        out.push_back(tensor_to_array(psi(i),{l,siteIndex(psi,i),r}));
        }
    return out;
    }

// The (left, site, right) arrays of the Python side as flat vectors and
// shapes, for mps_from_site_arrays and mps_from_graded_arrays.
static void
unpack_site_arrays(std::vector<py::array_t<Cplx,py::array::c_style|py::array::forcecast>> const& arrs,
                   std::vector<std::vector<Cplx>>& data,
                   std::vector<std::vector<int>>& shapes,
                   char const* where)
    {
    for (auto const& a : arrs)
        {
        if (a.ndim()!=3)
            throw std::invalid_argument(std::string(where)+": every array must be 3-dimensional");
        shapes.push_back({(int)a.shape(0),(int)a.shape(1),(int)a.shape(2)});
        data.emplace_back(a.data(),a.data()+a.size());
        }
    }

// Site tensors of an MPO as (left link, primed site, site, right link)
// arrays, the primed leg being the bra (output) one.
static std::vector<py::array_t<Cplx>>
mpo_site_arrays(MPO const& H)
    {
    int n = length(H);
    std::vector<py::array_t<Cplx>> out;
    for (int i = 1; i <= n; ++i)
        {
        auto l = i > 1 ? linkIndex(H,i-1) : Index();
        auto r = i < n ? linkIndex(H,i) : Index();
        auto s = siteIndex(H,i);
        out.push_back(tensor_to_array(H(i),{l,prime(s),s,r}));
        }
    return out;
    }

PYBIND11_MODULE(_dmrgcpp, m)
    {
    m.doc() = "dmrgpy in-process ITensor extension";
    m.def("version", &dmrgcpp_version,
          "Return the extension module version string");
    m.def("itensor_smoke_test", &itensor_smoke_test, py::arg("nsites") = 4,
          "Build a tiny spin-1/2 chain via the vendored ITensor library and "
          "return a trace, confirming the extension actually links against "
          "and executes ITensor code (not just imports).");
    m.def("set_realify_spin_terms",
          [](bool enabled) { realify_spin_terms_enabled() = enabled; },
          py::arg("enabled"),
          "Enable/disable (default: enabled) the Sy -> (S+ - S-)/(2i) "
          "rewrite every AutoMPO build goes through -- see mo_terms.h. It is "
          "an exact representation change whose only effect is that a real "
          "Hamiltonian written with Sy yields a real-valued MPO (and hence "
          "real DMRG/KPM/TDVP arithmetic) instead of a complex one; process-"
          "global, exposed so a test can check both paths agree numerically.");
    m.def("get_realify_spin_terms",
          []() { return realify_spin_terms_enabled(); },
          "Whether the Sy-elimination rewrite is currently enabled.");
    m.def("set_fom_basis_bytes",
          [](long bytes) { fom_basis_bytes() = bytes; },
          py::arg("bytes"),
          "Set the bytes the Krylov basis of one local Lanczos solve of "
          "resolvent_correlator may hold (default 2**28); past it the "
          "update is summed by a second pass, with the same result. "
          "Process-global, exposed so a test can force that route.");
    m.def("set_resolvent_warm_start",
          [](bool on) { resolvent_warm_start() = on; },
          py::arg("on"),
          "Enable/disable (default: enabled) the warm start of "
          "resolvent_correlator from the solution at the neighbouring z. "
          "Process-global, exposed so a test can compare against cold "
          "starts.");
    m.def("get_resolvent_warm_start",
          []() { return resolvent_warm_start(); },
          "Whether resolvent_correlator warm-starts between neighbours.");
    m.def("set_resolvent_local_tol",
          [](double tol) { resolvent_local_tol() = tol; },
          py::arg("tol"),
          "Set the relative residual of the local Lanczos solves of "
          "resolvent_correlator for a Hermitian H (default 1e-8; GMRES "
          "keeps 1e-10). Process-global.");
    m.def("get_resolvent_local_tol",
          []() { return resolvent_local_tol(); },
          "The relative residual of the local Lanczos solves of "
          "resolvent_correlator for a Hermitian H.");
    m.def("get_fom_basis_bytes",
          []() { return fom_basis_bytes(); },
          "The byte cap of the stored Krylov basis of the local Lanczos "
          "solves of resolvent_correlator.");

    // module_local(): without it, pybind11 registers "MPS"/"MPO"/"Chain" in
    // a process-wide type registry keyed by typeid() -- and since
    // mpscpp2/bindings.cc's ITensor v2 build defines its own, ABI-incompatible
    // itensor::MPS/MPO/Chain with the *same* mangled names (same
    // unnamespaced C++ types, just a different vendored ITensor copy),
    // libstdc++'s cross-DSO RTTI equality (which falls back to strcmp'ing
    // type names, not just comparing addresses) makes pybind11 think it's
    // the exact same type already registered by mpscpp2 the moment both
    // extensions are imported into the same process -- confirmed directly:
    // without this, `from dmrgpy.mpscpp2 import _dmrgcpp` followed by
    // `from dmrgpy.mpscpp3 import _dmrgcpp` aborts with
    // `generic_type: type "Chain" is already registered!`. module_local()
    // keeps this module's registration in a separate, module-scoped table
    // instead of the shared global one, so it never collides with mpscpp2's
    // (or any other module's) same-named types -- see pybind11's own
    // internals.h (get_local_type_info vs get_global_type_info).
    py::class_<MPS>(m,"MPS",py::module_local()); // opaque handle, no Python-visible methods yet
    py::class_<MPO>(m,"MPO",py::module_local()); // opaque handle, for StaticOperator
    // The export of a state needs no session: a state whose chain has moved
    // to another backend is read with these (mpsinterop.py).
    m.def("mps_site_arrays",[](MPS const& wf) { return mps_site_arrays(wf); },
          py::arg("wf"),
          "The site tensors of an MPS as (left link, site, right link) "
          "arrays, QN blocks made dense");
    m.def("mps_has_qns",[](MPS const& wf) {
              return length(wf)>0 && hasQNs(siteIndex(wf,1));
          }, py::arg("wf"),
          "True when the site indices of the MPS carry quantum numbers (a "
          "state of a conserved sector)");

    py::class_<Chain>(m,"Chain",py::module_local())
        .def(py::init<std::vector<int> const&>(), py::arg("site_types"))
        .def("set_sweep_params",&Chain::set_sweep_params,
             py::arg("maxm"),py::arg("nsweeps"),py::arg("cutoff"),py::arg("noise"))
        .def("set_mpomaxm",&Chain::set_mpomaxm,py::arg("mpomaxm"))
        .def("set_compress_method",&Chain::set_compress_method,py::arg("method"),
             "How KPM, NH-KPM and BiCGSTAB truncate their sums of MPO-MPS "
             "products: \"auto\", \"deterministic\" or \"sketch\".")
        .def("begin_sketch_stream",&Chain::begin_sketch_stream,
             "Until the matching end_sketch_stream(), the sketched apply, "
             "sum and MPO product draw from one generator seeded with 0 "
             "here, instead of one of seed 0 each (Chain::begin_sketch_stream, "
             "sketchstream.py). A stream inside another keeps the outer one.")
        .def("end_sketch_stream",&Chain::end_sketch_stream,
             "Close the stream of begin_sketch_stream().")
        .def("set_bond_ramp",&Chain::set_bond_ramp,
             py::arg("enabled"),py::arg("start"),py::arg("fraction"),
             py::arg("noise_decay"),
             "Ground-state bond-dimension ramp: spend the first `fraction` "
             "of the sweep schedule growing the bond dimension "
             "geometrically from `start` up to the target maxm, then hold "
             "it there, with the noise term decaying by `noise_decay` per "
             "ramping sweep and off entirely afterwards. enabled=false "
             "restores a flat schedule.")
        .def("set_dmrg_method",&Chain::set_dmrg_method,py::arg("method"),
             py::arg("cbe_delta")=0.1,
             "Ground-state solver of gs_energy(): \"TWO_SITE\" (ITensor's "
             "dmrg()) or \"CBE\" (one-site DMRG with controlled bond "
             "expansion, cbe.h). cbe_delta is also read by TDVP_CBE.")
        .def("set_conserved_sector",&Chain::set_conserved_sector,py::arg("qns"),
             py::arg("spins")=std::vector<int>{},
             "Confine every calculation on this chain to one quantum-number "
             "sector, e.g. [(\"Nf\",6)] for exactly 6 particles, [(\"Sz\",0)] "
             "for total Sz=0 (ITensor's integer 2*Sz units), or both on a "
             "Hubbard chain. Rebuilds the site set with QN-carrying indices "
             "and drops the Hamiltonian/ground state/caches built on the old "
             "one; an empty list restores the default dense behavior. Every "
             "operator built while a sector is set must conserve it. spins "
             "gives spinless fermion modes a spin, +1 or -1 per site, so "
             "that a chain of them can hold an Sz sector.")
        .def("conserved_sector",&Chain::conserved_sector,
             "The (name,value) sector this chain is confined to, empty if none")
        .def("promote_to_dense",&Chain::promote_to_dense,
             "Leave conserved-sector mode while KEEPING the ground state "
             "computed inside the sector (set_conserved_sector([]) drops it). "
             "The block-sparse state is converted exactly to its dense "
             "equivalent on the chain's ordinary site indices, after which "
             "sector-violating operators (a bare C, Sx, a pairing term) can "
             "be applied to it again. The Hamiltonian and the band-edge/"
             "iDMRG/VUMPS caches are still dropped. No-op if no sector is set.")
        .def("promote_mps",&Chain::promote_mps,py::arg("wf"),
             "Convert one MPS handle from the sector's QN-carrying site "
             "indices to the chain's dense ones, exactly (see "
             "promote_to_dense). Needed for any MPS Python already holds, "
             "which promote_to_dense() cannot reach. A no-op on an MPS that "
             "is already dense on those indices.")
        .def("rebase_sector_mps",&Chain::rebase_sector_mps,py::arg("wf"),
             py::arg("maxdim"),
             "A state of this chain's sector solved on another session (a "
             "copy of the chain), on this session's sector sites and cut by "
             "an SVD sweep to at most maxdim states per bond (maxdim <= 0: "
             "no cut), normalized.")
        .def("set_verbose",&Chain::set_verbose,py::arg("verbose"),
             "Enable/disable ITensor's per-sweep DMRG progress output "
             "(disabled by default)")
        .def("random_mps",&Chain::random_mps)
        .def("site_dim",&Chain::site_dim,py::arg("site"),"Local dimension at a 1-based site")
        .def("clik_random_starts",&Chain::clik_random_starts,py::arg("m"),py::arg("seed"),
             "Two random MPS of bond dimension m from ITensor's generator "
             "seeded with seed (the CLIK-MPS branch starts)")
        .def("implicit_step",&Chain::implicit_step,py::arg("wf"),
             py::arg("betas"),py::arg("shift"),py::arg("shift_energy")=false,
             py::arg("nsweeps")=1,py::arg("tol")=1E-10,py::arg("krylov")=10,
             py::arg("maxiter")=100,
             "One implicit imaginary-time step of wf under the chain's H, "
             "normalized: x -> (1 + b(H-shift))^-1 (1 - b(H-shift)) x for "
             "each b in betas, by two-site sweeps with local GMRES "
             "(arXiv:2606.02930; pyitensor/implicit.py)")
        .def("implicit_step_with",&Chain::implicit_step_with,py::arg("H"),
             py::arg("wf"),py::arg("betas"),py::arg("shift"),
             py::arg("shift_energy")=false,py::arg("nsweeps")=1,
             py::arg("tol")=1E-10,py::arg("krylov")=10,py::arg("maxiter")=100,
             "implicit_step under the MPO H (build_operator) instead of the "
             "chain's own H")
        .def("implicit_evolve_with",[](Chain& self, MPO const& H, MPS const& wf,
                std::vector<Cplx> const& betas, int keep, py::object shift,
                double tol, int krylov, int maxiter) {
                bool use = !shift.is_none();
                return self.implicit_evolve_with(H,wf,betas,keep,use,
                    use ? shift.cast<Cplx>() : Cplx(0.0),tol,krylov,maxiter);
            }, py::arg("H"),py::arg("wf"),py::arg("betas"),py::arg("keep"),
             py::arg("shift")=py::none(),py::arg("tol")=1E-6,
             py::arg("krylov")=10,py::arg("maxiter")=100,
             "The normalized states after the last `keep` implicit steps under "
             "the MPO H, one half-sweep each: (1 + b(H-s))^-1 (1 - b(H-s)) "
             "with s the complex energy of the state, or the resolvent "
             "(1 + b(H-shift))^-1 (pyitensor/implicitevol.py)")
        .def("product_mps",&Chain::product_mps,py::arg("vecs"),
             "The product state with one local vector per site")
        .def("mps_from_site_arrays",[](Chain& self,
                std::vector<py::array_t<Cplx,py::array::c_style|py::array::forcecast>> const& arrs,
                bool dense) {
                std::vector<std::vector<Cplx>> data;
                std::vector<std::vector<int>> shapes;
                unpack_site_arrays(arrs,data,shapes,"mps_from_site_arrays");
                return self.mps_from_site_arrays(data,shapes,dense);
            }, py::arg("arrays"), py::arg("dense")=false,
             "An MPS from (left link, site, right link) arrays, the inverse "
             "of mps_site_arrays; dense=True builds it on the chain's dense "
             "sites also while a conserved sector is set")
        .def("mps_from_graded_arrays",[](Chain& self,
                std::vector<py::array_t<Cplx,py::array::c_style|py::array::forcecast>> const& arrs,
                std::vector<std::vector<std::pair<int,int>>> const& witness) {
                std::vector<std::vector<Cplx>> data;
                std::vector<std::vector<int>> shapes;
                unpack_site_arrays(arrs,data,shapes,"mps_from_graded_arrays");
                return self.mps_from_graded_arrays(data,shapes,witness);
            }, py::arg("arrays"), py::arg("witness"),
             "A state of the chain's conserved sector from graded (left, "
             "site, right) arrays, with one witness (a, b) per bond state "
             "naming the states whose charges add up to its left charge")
        .def("mps_site_set",&Chain::mps_site_set,py::arg("wf"),
             "0 when the site indices of wf are the chain's current ones, 1 "
             "when they are its dense ones while a sector is set, -1 otherwise")
        .def("relabel_sector_mps",&Chain::relabel_sector_mps,py::arg("wf"),
             "A state of this chain's sector held by another session, on "
             "this session's sector sites, nothing else changed")
        .def("doubled_identity_mps",&Chain::doubled_identity_mps,
             "The vectorized identity |1>> of a doubled chain")
        .def("sector_identity_mps",&Chain::sector_identity_mps,py::arg("q"),
             "The vectorized identity of the sector of total charge q")
        .def("set_hamiltonian",[](Chain& self, std::vector<PyTerm> const& terms) {
                self.set_hamiltonian(terms_from_python(terms));
            }, py::arg("terms"))
        .def("gs_energy",&Chain::gs_energy,py::arg("skip_dmrg")=false)
        .def("gs_sweep_record",&Chain::gs_sweep_record,
             "The sweep record of the solve that produced the state held: "
             "one [energy, emin, emax, truncerr, maxdim] per sweep")
        .def("gs_wavefunction",&Chain::gs_wavefunction,
             py::return_value_policy::copy)
        .def("set_wavefunction",&Chain::set_wavefunction,py::arg("wf"))
        .def("clear_wavefunction",&Chain::clear_wavefunction)
        .def("gs_energy_generalized",[](Chain& self, std::vector<PyTerm> const& terms_a,
                                         double lam0) {
                return self.gs_energy_generalized(terms_from_python(terms_a),lam0);
            }, py::arg("terms_a"),
               py::arg("lam0")=std::numeric_limits<double>::quiet_NaN(),
               "Generalized-eigenvalue DMRG: solves H|psi>=lambda*A|psi> for "
               "a Hermitian positive-definite metric operator A (terms_a), "
               "self-consistently updating the Lagrange multiplier lambda "
               "between DMRG sweeps -- see Chain::gs_energy_generalized's "
               "own comment for the algorithm. Returns lambda; A=identity "
               "reduces this exactly to plain gs_energy().")
        .def("excited_open",&Chain::excited_open,
             "whether the last excited_states() may have missed a level of the sector")
        .def("excited_states",[](Chain& self, int n, double scale_lagrange,
                                  bool gram_schmidt) {
                auto out = self.excited_states(n,scale_lagrange,gram_schmidt);
                return py::make_tuple(out.energies,out.fluctuations,
                                      out.wavefunctions);
            }, py::arg("n"),py::arg("scale_lagrange")=1.0,
               py::arg("gram_schmidt")=false,
               "Returns (energies, fluctuations, wavefunctions)")
        .def("nhdmrg",[](Chain& self, std::vector<PyTerm> const& terms_h,
                          std::vector<PyTerm> const& terms_hadj,
                          int krylovdim, int restarts,
                          std::vector<std::vector<int>> const& plans) {
                auto out = self.nhdmrg(terms_from_python(terms_h),
                    terms_from_python(terms_hadj),krylovdim,restarts,plans);
                return py::make_tuple(out.energy,out.psil,out.psir);
            }, py::arg("terms_h"),py::arg("terms_hadj"),
               py::arg("krylovdim")=20,py::arg("restarts")=2,
               py::arg("plans")=std::vector<std::vector<int>>{},
               "Non-Hermitian DMRG (this file is the annotated original; "
               "mpscpp2 carries a v2-API back-port): "
               "optimizes a biorthogonal left/right eigenpair of the "
               "non-Hermitian operator given by terms_h, targeting the "
               "eigenvalue with smallest real part; terms_hadj must be the "
               "adjoint operator's terms (MultiOperator.get_dagger() on the "
               "Python side). Returns (energy, psil, psir)")
        .def("nhdmrg_generalized",[](Chain& self, std::vector<PyTerm> const& terms_h,
                          std::vector<PyTerm> const& terms_hadj,
                          std::vector<PyTerm> const& terms_a,
                          int krylovdim, int restarts, Cplx lam0) {
                auto out = self.nhdmrg_generalized(terms_from_python(terms_h),
                    terms_from_python(terms_hadj),terms_from_python(terms_a),
                    krylovdim,restarts,lam0);
                return py::make_tuple(out.energy,out.psil,out.psir);
            }, py::arg("terms_h"),py::arg("terms_hadj"),py::arg("terms_a"),
               py::arg("krylovdim")=20,py::arg("restarts")=2,
               py::arg("lam0")=Cplx(std::numeric_limits<double>::quiet_NaN(),0.0),
               "Non-Hermitian generalized-eigenvalue NH-DMRG: solves "
               "H|psi_R>=lambda*A|psi_R> for a possibly non-Hermitian "
               "operator (terms_h, with terms_hadj its adjoint -- same "
               "MultiOperator.get_dagger() convention as nhdmrg() above) "
               "and a Hermitian positive-definite metric operator A "
               "(terms_a) -- see Chain::nhdmrg_generalized's own comment "
               "for the algorithm. Returns (lambda, psil, psir) with "
               "<psil|psir>=1, same convention as nhdmrg().")
        .def("idmrg_ground_state",[](Chain& self, std::vector<PyTerm> const& terms_intra,
                                      std::vector<PyTerm> const& terms_inter,
                                      int maxm, double cutoff, int maxiter, double etol,
                                      int krylovdim, int restarts, double noise,
                                      int noise_iters) {
                auto out = self.idmrg_ground_state(terms_from_python(terms_intra),
                    terms_from_python(terms_inter),maxm,cutoff,maxiter,etol,
                    krylovdim,restarts,noise,noise_iters);
                return py::make_tuple(out.density,out.converged,out.niter_done);
            }, py::arg("terms_intra"),py::arg("terms_inter"),
               py::arg("maxm"),py::arg("cutoff"),py::arg("maxiter"),py::arg("etol"),
               py::arg("krylovdim")=30,py::arg("restarts")=2,
               py::arg("noise")=1e-4,py::arg("noise_iters")=40,
               "Infinite DMRG (iDMRG) ground-state energy density -- this "
               "Chain must have been constructed with site_types = the "
               "n_uc-site unit cell (not a full chain), see "
               "Chain::idmrg_ground_state's own comment for the algorithm "
               "and scope (Hermitian, n_uc<=2; fermionic terms ARE "
               "supported). Returns (density, converged, niter_done). "
               "Leaves a converged unit-cell snapshot on this Chain, so "
               "idmrg_onsite_expectation/idmrg_two_point_correlator/"
               "idmrg_local_excitation_gap can be called afterwards.")
        .def("idmrg_onsite_expectation",[](Chain& self, std::string const& opname, int p) {
                return self.idmrg_onsite_expectation(opname,p);
            }, py::arg("opname"),py::arg("p"),
               "<opname> at position p (0..n_cell-1) of the tiled cell of a converged "
               "idmrg_ground_state()'s infinite chain -- requires "
               "idmrg_ground_state to have been called first on this same "
               "Chain. See Chain::idmrg_onsite_expectation's own comment.")
        .def("idmrg_cell_bond_weights",[](Chain& self) {
                return self.idmrg_cell_bond_weights();
            },
               "Schmidt weights at every bond of a converged "
               "idmrg_ground_state()'s tiled cell, bond k between cell "
               "positions k and k+1, sorted and normalized. See "
               "Chain::idmrg_cell_bond_weights's own comment.")
        .def("idmrg_two_point_correlator",[](Chain& self, std::string const& opname_i,
                                              int p_i, std::string const& opname_j, int r) {
                return self.idmrg_two_point_correlator(opname_i,p_i,opname_j,r);
            }, py::arg("opname_i"),py::arg("p_i"),py::arg("opname_j"),py::arg("r"),
               "<opname_i(site p_i) opname_j(site p_i+r)> of a converged "
               "idmrg_ground_state()'s infinite chain, r in physical sites "
               "(r>=0) -- requires idmrg_ground_state to have been called "
               "first on this same Chain. Jordan-Wigner strings are threaded "
               "for fermionic operators; see "
               "Chain::idmrg_two_point_correlator's own comment.")
        .def("idmrg_local_excitation_gap",[](Chain& self, int niter) {
                return self.idmrg_local_excitation_gap(niter);
            }, py::arg("niter")=200,
               "The \"local superblock gap\": the second-lowest eigenvalue of "
               "the growing algorithm's own final 2-site effective "
               "Hamiltonian, minus its ground-state eigenvalue -- requires "
               "idmrg_ground_state to have been called first on this same "
               "Chain. A cheap, momentum-less cross-check, not a "
               "variationally optimal excited state; see "
               "Chain::idmrg_local_excitation_gap's own comment.")
        .def("idmrg_local_excitation_gap_detail",[](Chain& self, int niter) {
                auto out = self.idmrg_local_excitation_gap_detail(niter);
                return py::make_tuple(out.gap,out.e0_fresh,out.e0_stored);
            }, py::arg("niter")=200,
               "(gap, e0_fresh, e0_stored) -- idmrg_local_excitation_gap "
               "plus the ground eigenvalue it re-solved for and the one the "
               "growing algorithm's own final micro-step reported. A large "
               "disagreement between the two means the growth loop did not "
               "find its own local effective Hamiltonian's ground state; see "
               "Chain::idmrg_local_excitation_gap_detail's own comment.")
        .def("idmrg_get_cell",[](Chain& self) {
                py::list out;
                int n = self.idmrg_cell_size();
                for (int k=0;k<n;++k)
                    {
                    py::array_t<std::complex<double>> a(self.idmrg_cell_shape(k));
                    auto const& x = self.idmrg_cell_tensor(k);
                    std::copy(x.begin(),x.end(),a.mutable_data());
                    out.append(a);
                    }
                return out;
            }, "The gauge-consistent cell of a converged idmrg_ground_state() "
               "as a list of (l,d,r) arrays -- see Chain::idmrg_cell_tensor.")
        .def("idmrg_get_cell_schmidt",[](Chain& self)
                { return self.idmrg_cell_schmidt(); },
             "The Schmidt values of the outer bond of idmrg_get_cell().")
        .def("idmrg_load_cell",[](Chain& self,
                                  std::vector<std::vector<Cplx>> const& cell,
                                  std::vector<std::vector<int>> const& shapes,
                                  std::vector<double> const& schmidt) {
                self.idmrg_load_cell(cell,shapes,schmidt);
            }, py::arg("cell"),py::arg("shapes"),
               py::arg("schmidt")=std::vector<double>(),
               "Holds an externally built cell (row-major tensors, their "
               "(l,d,r) shapes and the Schmidt values of its outer bond) for idmrg_onsite_expectation/"
               "idmrg_two_point_correlator -- see Chain::idmrg_load_cell.")
        .def("idmrg_get_superblock",[](Chain& self) {
                py::list out;
                for (auto const& t : self.idmrg_superblock())
                    {
                    py::array_t<std::complex<double>> a(t.shape);
                    std::copy(t.data.begin(),t.data.end(),a.mutable_data());
                    out.append(a);
                    }
                return out;
            }, "[HL(mpo,bra,ket), WL(l,in,out,r), WR(l,in,out,r), "
               "HR(mpo,bra,ket)] of the last micro-step of "
               "idmrg_ground_state() -- see Chain::idmrg_superblock.")
        .def("vms_onsite_expectation",[](Chain& self, std::string const& opname, int p) {
                return self.vms_onsite_expectation(opname,p);
            }, py::arg("opname"),py::arg("p"),
               "<opname> at site p of a converged SEQUENTIAL MULTI-SITE "
               "(n_uc>2) vumps_ground_state -- see Chain::vms_onsite_"
               "expectation. The grouped vumps_onsite_expectation covers "
               "n_uc<=2; the two representations are deliberately separate.")
        .def("vms_two_point_correlator",[](Chain& self, std::string const& opname_i,
                                            int p_i, std::string const& opname_j, int r) {
                return self.vms_two_point_correlator(opname_i,p_i,opname_j,r);
            }, py::arg("opname_i"),py::arg("p_i"),py::arg("opname_j"),py::arg("r"),
               "<opname_i(p_i) opname_j(p_i+r)> of a converged sequential "
               "multi-site (n_uc>2) vumps_ground_state, r in physical sites.")
        .def("vumps_ground_state",[](Chain& self, std::vector<PyTerm> const& terms_intra,
                                      std::vector<PyTerm> const& terms_inter,
                                      int D, double tol, int maxiter, int nrestarts,
                                      int niter_lanczos) {
                auto out = self.vumps_ground_state(terms_from_python(terms_intra),
                    terms_from_python(terms_inter),D,tol,maxiter,nrestarts,niter_lanczos);
                return py::make_tuple(out.e0,out.converged,out.niter_done,out.gauge_mismatch);
            }, py::arg("terms_intra"),py::arg("terms_inter"),
               py::arg("D"),py::arg("tol"),py::arg("maxiter"),py::arg("nrestarts")=4,
               py::arg("niter_lanczos")=60,
               "VUMPS ground state (fixed bond dimension D, thermodynamic "
               "limit) -- this Chain must have been constructed with "
               "site_types = the n_uc-site unit cell, see "
               "Chain::vumps_ground_state's own comment for the algorithm "
               "and scope (Hermitian, n_uc<=2, reach<=1 bonds only). "
               "Returns (e0, converged, niter_done, gauge_mismatch).")
        .def("vumps_excitation_energies",[](Chain& self, double k, int n, int dense_max) {
                return self.vumps_excitation_energies(k,n,dense_max);
            }, py::arg("k"),py::arg("n")=1,py::arg("dense_max")=-1,
               "Lowest n tangent-space/quasiparticle excitation energies "
               "(above the ground state) at momentum k (radians per unit "
               "cell) -- requires vumps_ground_state to have been called "
               "first on this same Chain, see "
               "Chain::vumps_excitation_energies's own comment. dense_max "
               "overrides the size at or below which H_eff(k) is assembled "
               "and diagonalized densely rather than solved by Lanczos on "
               "its action (negative, the default, keeps the built-in "
               "threshold); 0 forces the Lanczos path, which is how a test "
               "checks the two solvers against each other on a chain small "
               "enough for the dense answer to be the reference.")
        .def("vumps_spectral_weights",[](Chain& self, std::string const& opname, int p,
                                          double k, int n, int dense_max) {
                auto out = self.vumps_spectral_weights(opname,p,k,n,dense_max);
                return py::make_tuple(out.energies,out.weights,out.total);
            }, py::arg("opname"),py::arg("p"),py::arg("k"),py::arg("n")=1,
               py::arg("dense_max")=-1,
               "(energies, weights, total): the lowest n tangent-space "
               "excitation energies at momentum k (radians per unit cell), "
               "the delta-peak weight |<k,a|O(k)|Psi>|^2 each carries for "
               "opname on sub-site p of the unit cell, and the "
               "branch-complete total (the connected static structure "
               "factor at k) -- requires vumps_ground_state first, see "
               "Chain::vumps_spectral_weights. dense_max is as in "
               "vumps_excitation_energies.")
        .def("vumps_onsite_expectation",[](Chain& self, std::string const& opname, int p) {
                return self.vumps_onsite_expectation(opname,p);
            }, py::arg("opname"),py::arg("p"),
               "<opname> at sub-site p (0..n_uc-1) of a converged "
               "vumps_ground_state() -- requires vumps_ground_state to have "
               "been called first on this same Chain, see "
               "Chain::vumps_onsite_expectation's own comment.")
        .def("vumps_two_point_correlator",[](Chain& self, std::string const& opname_i, int p_i,
                                              std::string const& opname_j, int r) {
                return self.vumps_two_point_correlator(opname_i,p_i,opname_j,r);
            }, py::arg("opname_i"),py::arg("p_i"),py::arg("opname_j"),py::arg("r"),
               "<opname_i(site p_i) opname_j(site p_i + r)> of a converged "
               "vumps_ground_state()'s infinite chain, r measured in "
               "physical sites (r>=0) -- requires vumps_ground_state to "
               "have been called first on this same Chain, see "
               "Chain::vumps_two_point_correlator's own comment.")
        .def("vumps_apply_mpo",[](Chain& self, std::vector<std::vector<Cplx>> const& W_bulk_flat,
                                   std::vector<int> const& Dw_left, std::vector<int> const& Dw_right,
                                   double cutoff, int maxdim) {
                auto out = self.vumps_apply_mpo(W_bulk_flat,Dw_left,Dw_right,cutoff,maxdim);
                py::array_t<std::complex<double>> AL({out.D,out.d_g,out.D});
                py::array_t<std::complex<double>> AR({out.D,out.d_g,out.D});
                py::array_t<std::complex<double>> C({out.D,out.D});
                py::array_t<std::complex<double>> AC({out.D,out.d_g,out.D});
                std::copy(out.AL.begin(),out.AL.end(),AL.mutable_data());
                std::copy(out.AR.begin(),out.AR.end(),AR.mutable_data());
                std::copy(out.C.begin(),out.C.end(),C.mutable_data());
                std::copy(out.AC.begin(),out.AC.end(),AC.mutable_data());
                return py::make_tuple(out.D,out.d_g,AL,AR,C,AC,out.eta);
            }, py::arg("W_bulk_flat"),py::arg("Dw_left"),py::arg("Dw_right"),
               py::arg("cutoff"),py::arg("maxdim")=0,
               "Apply a periodic (bounded) MPO to this Chain's own converged "
               "VUMPS snapshot -- requires vumps_ground_state/"
               "vumps_load_uniform_state to have been called first on this "
               "same Chain, see Chain::vumps_apply_mpo's own comment for the "
               "W_bulk_flat convention and the bounded-operator scope "
               "restriction. maxdim<=0 means no cap. Returns "
               "(D,d_g,AL,AR,C,AC,eta), the new mixed-gauge uniform iMPS -- "
               "feed to vumps_load_uniform_state to make onsite_expectation/"
               "two_point_correlator see it.")
        .def("vumps_imps_sum",[](Chain& self, int D_b, std::vector<Cplx> const& AL_b,
                                  double cutoff, int maxdim) {
                auto out = self.vumps_imps_sum(D_b,AL_b,cutoff,maxdim);
                py::array_t<std::complex<double>> AL({out.D,out.d_g,out.D});
                py::array_t<std::complex<double>> AR({out.D,out.d_g,out.D});
                py::array_t<std::complex<double>> C({out.D,out.D});
                py::array_t<std::complex<double>> AC({out.D,out.d_g,out.D});
                std::copy(out.AL.begin(),out.AL.end(),AL.mutable_data());
                std::copy(out.AR.begin(),out.AR.end(),AR.mutable_data());
                std::copy(out.C.begin(),out.C.end(),C.mutable_data());
                std::copy(out.AC.begin(),out.AC.end(),AC.mutable_data());
                return py::make_tuple(out.D,out.d_g,AL,AR,C,AC,out.eta);
            }, py::arg("D_b"),py::arg("AL_b"),py::arg("cutoff"),py::arg("maxdim")=0,
               "Direct sum of this Chain's own converged VUMPS snapshot with "
               "a second, externally-supplied converged state (D_b,AL_b, "
               "flat row-major (D_b,d_g,D_b)) -- requires vumps_ground_state/"
               "vumps_load_uniform_state to have been called first on this "
               "same Chain, see Chain::vumps_imps_sum's own comment for the "
               "physical scope restriction (raises for two ordinary, "
               "equally-normalized VUMPS ground states). maxdim<=0 means no "
               "cap. Returns (D,d_g,AL,AR,C,AC,eta), same convention as "
               "vumps_apply_mpo.")
        .def("vumps_load_uniform_state",[](Chain& self, int D, int d_g,
                                            std::vector<Cplx> const& AL,
                                            std::vector<Cplx> const& AR,
                                            std::vector<Cplx> const& C) {
                self.vumps_load_uniform_state(D,d_g,AL,AR,C);
            }, py::arg("D"),py::arg("d_g"),py::arg("AL"),py::arg("AR"),py::arg("C"),
               "Loads an externally-computed mixed-gauge uniform iMPS (e.g. "
               "vumps_apply_mpo/vumps_imps_sum's own AL/AR/C output) into "
               "this Chain's own VUMPS snapshot, so vumps_onsite_expectation/"
               "vumps_two_point_correlator/a further apply_mpo/imps_sum call "
               "see it -- see Chain::vumps_load_uniform_state's own comment.")
        .def("vms_get_snapshot",[](Chain& self) {
                py::list AL, AR, C;
                auto const& dims = self.vms_dims();
                int D = self.vms_bond();
                for (size_t p=0;p<dims.size();++p)
                    {
                    auto pack = [&](std::vector<Cplx> const& x, std::vector<int> sh)
                        {
                        py::array_t<std::complex<double>> a(sh);
                        std::copy(x.begin(),x.end(),a.mutable_data());
                        return a;
                        };
                    AL.append(pack(self.vms_tensor('L',p),{D,dims[p],D}));
                    AR.append(pack(self.vms_tensor('R',p),{D,dims[p],D}));
                    C.append(pack(self.vms_tensor('C',p),{D,D}));
                    }
                return py::make_tuple(AL,AR,C);
            }, "The state of the sequential multi-site VUMPS solver as three "
               "lists over the sites of the cell: AL, AR (D,d,D) and C (D,D), "
               "with AC[p] = AL[p] C[p] = C[p-1] AR[p].")
        .def("vumps_get_snapshot",[](Chain& self) {
                int D=0, d_g=0; std::vector<Cplx> AL, AR, C;
                self.vumps_get_snapshot(D,d_g,AL,AR,C);
                py::array_t<std::complex<double>> AL_arr({D,d_g,D});
                py::array_t<std::complex<double>> AR_arr({D,d_g,D});
                py::array_t<std::complex<double>> C_arr({D,D});
                std::copy(AL.begin(),AL.end(),AL_arr.mutable_data());
                std::copy(AR.begin(),AR.end(),AR_arr.mutable_data());
                std::copy(C.begin(),C.end(),C_arr.mutable_data());
                return py::make_tuple(D,d_g,AL_arr,AR_arr,C_arr);
            }, "Reads back this Chain's own current VUMPS snapshot AL/AR/C "
               "-- requires vumps_ground_state/vumps_load_uniform_state to "
               "have been called first, see Chain::vumps_get_snapshot's own "
               "comment. Returns (D,d_g,AL,AR,C).")
        .def("td_dynamical_correlator_window",
             [](Chain& self, int n_window, std::string const& opname_A,
                std::string const& opname_B, double dt, int nt,
                std::vector<int> const& x_values, int maxdim, double cutoff,
                int niter, bool connected, int p_i) {
                auto out = self.td_dynamical_correlator_window(
                    n_window,opname_A,opname_B,dt,nt,x_values,maxdim,cutoff,
                    niter,connected,p_i);
                py::array_t<double> ts_arr(out.ts.size());
                std::copy(out.ts.begin(),out.ts.end(),ts_arr.mutable_data());
                py::array_t<int> xs_arr(out.xs.size());
                std::copy(out.xs.begin(),out.xs.end(),xs_arr.mutable_data());
                py::array_t<std::complex<double>> S_arr({(int)out.ts.size(),(int)out.xs.size()});
                std::copy(out.S.begin(),out.S.end(),S_arr.mutable_data());
                return py::make_tuple(ts_arr,xs_arr,S_arr);
            }, py::arg("n_window"),py::arg("opname_A"),py::arg("opname_B"),
               py::arg("dt"),py::arg("nt"),py::arg("x_values"),
               py::arg("maxdim"),py::arg("cutoff"),py::arg("niter"),
               py::arg("connected")=true,py::arg("p_i")=0,
               "Real-time IBC-window dynamical correlator S(x,t) (Milsted/"
               "Vanderstraeten, arXiv:1804.09163, Sec. V.1) -- requires "
               "idmrg_ground_state to have been called first on this same "
               "Chain (uses its own converged environment snapshot, see "
               "Chain::td_dynamical_correlator_window's own comment). "
               "Returns (ts, xs, S), S shaped (len(ts),len(xs)) complex.")
        .def("vev",[](Chain& self, std::vector<PyTerm> const& terms,
                       MPS const& wf, int npow) {
                return self.vev(terms_from_python(terms),wf,npow);
            }, py::arg("terms"),py::arg("wf"),py::arg("npow")=1)
        .def("apply_operator",[](Chain& self, std::vector<PyTerm> const& terms,
                                  MPS const& wf) {
                return self.apply_operator(terms_from_python(terms),wf);
            }, py::arg("terms"),py::arg("wf"))
        .def("correlation_matrix",[](Chain& self, MPS const& wf) {
                int n = self.num_sites();
                auto flat = self.correlation_matrix(wf);
                py::array_t<std::complex<double>> arr({n,n});
                std::copy(flat.begin(),flat.end(),arr.mutable_data());
                return arr;
            }, py::arg("wf"), "Returns <Cdag_i C_j> as an (N,N) array")
        .def("correlation_matrix_sweep",[](Chain& self, MPS const& wf) {
                int n = self.num_sites();
                auto flat = self.correlation_matrix_sweep(wf);
                py::array_t<std::complex<double>> arr({n,n});
                std::copy(flat.begin(),flat.end(),arr.mutable_data());
                return arr;
            }, py::arg("wf"),
               "Returns <Cdag_i C_j> as an (N,N) array, the same matrix as "
               "correlation_matrix, by one environment walk per row "
               "instead of one AutoMPO per pair. Spinless fermion sites "
               "only (ValueError otherwise).")
        .def("four_correlation_tensor",
            [](Chain& self, MPS const& wf, bool accelerate) {
                int n = self.num_sites();
                auto flat = self.four_correlation_tensor(wf,accelerate);
                py::array_t<std::complex<double>> arr({n,n,n,n});
                std::copy(flat.begin(),flat.end(),arr.mutable_data());
                return arr;
            }, py::arg("wf"), py::arg("accelerate")=true,
               "Returns <Cdag_i C_j Cdag_k C_l> as an (N,N,N,N) array")
        .def("four_correlation_tensor_spinful",
            [](Chain& self, MPS const& wf, bool accelerate) {
                int n = 2*self.num_sites(); // flat modes: 2 per native site
                auto flat = self.four_correlation_tensor_spinful(wf,accelerate);
                py::array_t<std::complex<double>> arr({n,n,n,n});
                std::copy(flat.begin(),flat.end(),arr.mutable_data());
                return arr;
            }, py::arg("wf"), py::arg("accelerate")=true,
               "Native-spinful-site (Electron/Hubbard) version of "
               "four_correlation_tensor: returns <Cdag_i C_j Cdag_k C_l> "
               "as a (2N,2N,2N,2N) array over flat fermionic modes "
               "(mode 2*s=up, 2*s+1=down at physical site s)")
        .def("four_correlation_tensor_sweep",
            [](Chain& self, MPS const& wf, bool accelerate) {
                int n = self.num_sites();
                auto flat = self.four_correlation_tensor_sweep(wf,accelerate);
                py::array_t<std::complex<double>> arr({n,n,n,n});
                std::copy(flat.begin(),flat.end(),arr.mutable_data());
                return arr;
            }, py::arg("wf"), py::arg("accelerate")=true,
               "Single-sweep, environment-reuse version of "
               "four_correlation_tensor (see chain_session.h's "
               "four_correlation_tensor_sweep for the algorithm, following "
               "ITensorCorrelators.jl): returns the same <Cdag_i C_j Cdag_k "
               "C_l> (N,N,N,N) array, computed without rebuilding a fresh "
               "AutoMPO per (i,j,k,l) tuple")
        .def("four_correlation_tensor_fold",
            [](Chain& self, MPS const& wf,
               std::vector<std::string> const& cdag_names,
               std::vector<int> const& cdag_sites,
               std::vector<std::string> const& c_names,
               std::vector<int> const& c_sites, bool accelerate) {
                int nm = int(c_names.size());
                auto flat = self.four_correlation_tensor_fold(
                    wf,cdag_names,cdag_sites,c_names,c_sites,accelerate);
                py::array_t<std::complex<double>> arr({nm,nm,nm,nm});
                std::copy(flat.begin(),flat.end(),arr.mutable_data());
                return arr;
            }, py::arg("wf"), py::arg("cdag_names"), py::arg("cdag_sites"),
               py::arg("c_names"), py::arg("c_sites"),
               py::arg("accelerate")=true,
               "<Cdag_i C_j Cdag_k C_l> over flat fermionic modes by local "
               "operator folds -- no MPO per tuple. Covers spinless and "
               "native spinful (Electron) sites alike; see chain_session.h")
        .def("kpm_dynamical_correlator",
            [](Chain& self, std::vector<PyTerm> const& terms_i,
               std::vector<PyTerm> const& terms_j, int kpmmaxm,
               double kpm_scale, bool kpm_accelerate, int kpm_n_scale,
               double delta, double kpm_cutoff) {
                auto out = self.kpm_dynamical_correlator(
                    terms_from_python(terms_i),terms_from_python(terms_j),
                    kpmmaxm,kpm_scale,kpm_accelerate,kpm_n_scale,delta,kpm_cutoff);
                return py::make_tuple(out.moments,out.emin,out.emax,
                                      out.scale,out.num_polynomials);
            }, py::arg("terms_i"),py::arg("terms_j"),py::arg("kpmmaxm"),
               py::arg("kpm_scale"),py::arg("kpm_accelerate"),
               py::arg("kpm_n_scale"),py::arg("delta"),py::arg("kpm_cutoff"),
               "Returns (moments, emin, emax, scale, num_polynomials)")
        .def("kpm_doubling_gap",&Chain::kpm_doubling_gap,
               "The truncation check of the last KPM recursion: "
               "max_k |<vi|a_k> - mu_k|/mu_0 over the orders the direct "
               "overlap and the doubling formula of the autocorrelator of "
               "vi both give; -1 when the last recursion did not measure it")
        .def("general_kpm",[](Chain& self, std::vector<PyTerm> const& terms_x,
                               MPS const& wfa, MPS const& wfb, int kpmmaxm,
                               bool kpm_accelerate, int num_polynomials,
                               double kpm_cutoff) {
                return self.general_kpm(terms_from_python(terms_x),wfa,wfb,
                    kpmmaxm,kpm_accelerate,num_polynomials,kpm_cutoff);
            }, py::arg("terms_x"),py::arg("wfa"),py::arg("wfb"),
               py::arg("kpmmaxm"),py::arg("kpm_accelerate"),
               py::arg("num_polynomials"),py::arg("kpm_cutoff"))
        .def("general_kpm_truncated",[](Chain& self,
                               std::vector<PyTerm> const& terms_x,
                               MPS const& wfa, MPS const& wfb, int kpmmaxm,
                               bool kpm_accelerate, int num_polynomials,
                               double kpm_cutoff, int trunc_dK,
                               int trunc_nsweeps, double trunc_threshold) {
                return self.general_kpm_truncated(terms_from_python(terms_x),
                    wfa,wfb,kpmmaxm,kpm_accelerate,num_polynomials,kpm_cutoff,
                    trunc_dK,trunc_nsweeps,trunc_threshold);
            }, py::arg("terms_x"),py::arg("wfa"),py::arg("wfb"),
               py::arg("kpmmaxm"),py::arg("kpm_accelerate"),
               py::arg("num_polynomials"),py::arg("kpm_cutoff"),
               py::arg("trunc_dK"),py::arg("trunc_nsweeps"),
               py::arg("trunc_threshold"),
               "general_kpm with the energy filter of "
               "kpm_dynamical_correlator_truncated on every vector")
        .def("apply_charged_terms",[](Chain& self, std::vector<PyTerm> const& terms,
                                       MPS const& wf, int maxm, double cutoff) {
                return self.apply_charged_terms(terms_from_python(terms),wf,maxm,cutoff);
            }, py::arg("terms"),py::arg("wf"),py::arg("maxm"),py::arg("cutoff"),
               "terms|wf> term by term as single-site operators, for an "
               "operator that changes the conserved charge by one dq on "
               "every term (no AutoMPO); summed at maxm and cutoff")
        .def("nhkpm_moments",[](Chain& self, std::vector<PyTerm> const& terms_hs,
                               std::vector<PyTerm> const& terms_hs_dag,
                               MPS const& wfa, MPS const& wfb, int n,
                               int kpmmaxm, double kpmcutoff, bool symmetric) {
                return self.nhkpm_moments(terms_from_python(terms_hs),
                    terms_from_python(terms_hs_dag),wfa,wfb,n,kpmmaxm,kpmcutoff,
                    symmetric);
            }, py::arg("terms_hs"),py::arg("terms_hs_dag"),py::arg("wfa"),
               py::arg("wfb"),py::arg("n"),py::arg("kpmmaxm"),py::arg("kpmcutoff"),
               py::arg("symmetric")=false,
               "Non-Hermitian KPM biorthogonal Chebyshev moments; "
               "terms_hs/terms_hs_dag are the z-shifted, rescaled operator "
               "(z*Id-H)/E_max and its dagger, see nonhermitian/kpm.py")
        .def("kpm_dynamical_correlator_truncated",
            [](Chain& self, std::vector<PyTerm> const& terms_i,
               std::vector<PyTerm> const& terms_j, int kpmmaxm,
               double kpm_scale, bool kpm_accelerate, int kpm_n_scale,
               double delta, double kpm_cutoff, int trunc_dK,
               int trunc_nsweeps, double trunc_threshold) {
                auto out = self.kpm_dynamical_correlator_truncated(
                    terms_from_python(terms_i),terms_from_python(terms_j),
                    kpmmaxm,kpm_scale,kpm_accelerate,kpm_n_scale,delta,kpm_cutoff,
                    trunc_dK,trunc_nsweeps,trunc_threshold);
                return py::make_tuple(out.moments,out.emin,out.emax,
                                      out.scale,out.num_polynomials);
            }, py::arg("terms_i"),py::arg("terms_j"),py::arg("kpmmaxm"),
               py::arg("kpm_scale"),py::arg("kpm_accelerate"),
               py::arg("kpm_n_scale"),py::arg("delta"),py::arg("kpm_cutoff"),
               py::arg("trunc_dK"),py::arg("trunc_nsweeps"),py::arg("trunc_threshold"),
               "Energy-truncated KPM dynamical correlator (Holzner et al. "
               "PRB 83, 195115 (2011), Sec. III-B), a wholly independent "
               "method from kpm_dynamical_correlator -- see chain_session.h. "
               "Returns (moments, emin, emax, scale, num_polynomials)")
        .def("scaled_hamiltonian_gs_anchored",
            [](Chain& self, double kpm_scale, double safety) {
                auto out = self.scaled_hamiltonian_gs_anchored(kpm_scale,safety);
                return py::make_tuple(out.scaled_H,out.emin,out.emax,out.scale);
            }, py::arg("kpm_scale"),py::arg("safety")=0.025,
               "Ground-state-anchored KPM rescaling (Eq. 21b) -- exposed "
               "mainly for direct testing of kpm_energy_truncate(); see "
               "chain_session.h for the full derivation. Returns "
               "(scaled_H, emin, emax, scale)")
        .def("kpm_energy_truncate",
            [](Chain& self, MPS const& psi, MPO const& H, int dK,
               int n_sweeps, double threshold) {
                auto out = self.kpm_energy_truncate(psi,H,dK,n_sweeps,threshold);
                return py::make_tuple(out.first,out.second.avg_truncated_weight,
                                      out.second.state_change_norm);
            }, py::arg("psi"),py::arg("H"),py::arg("dK"),py::arg("n_sweeps"),
               py::arg("threshold"),
               "Project high-rescaled-energy components out of a Chebyshev "
               "vector (Holzner et al. PRB 83, 195115 (2011), Sec. III-B); "
               "see chain_session.h's own comment for the algorithm. `H` "
               "must be the same rescaled Hamiltonian used to build `psi`'s "
               "own Chebyshev recursion. Returns (new_psi, "
               "avg_truncated_weight, state_change_norm)")
        .def("reduced_dm",[](Chain& self, MPS const& wf, int site) {
                auto flat = self.reduced_dm(wf,site);
                int dim = self.site_dim(site);
                // size check, so a short vector can never again be copied
                // into an uninitialized array and returned as a density
                // matrix (see Chain::reduced_dm's own comment)
                if ((int)flat.size() != dim*dim)
                    throw std::runtime_error(
                        "reduced_dm: got "+std::to_string(flat.size())
                        +" elements for a "+std::to_string(dim)+"x"
                        +std::to_string(dim)+" density matrix");
                py::array_t<std::complex<double>> arr({dim,dim});
                std::copy(flat.begin(),flat.end(),arr.mutable_data());
                return arr;
            }, py::arg("wf"),py::arg("site"),
               "Returns the reduced density matrix at a (1-based) site as a "
               "(dim,dim) array")
        .def("exponential_apply",[](Chain& self, std::vector<PyTerm> const& terms,
                                     MPS const& wf, std::complex<double> tau,
                                     int nsteps) {
                return self.exponential_apply(terms_from_python(terms),wf,tau,nsteps);
            }, py::arg("terms"),py::arg("wf"),py::arg("tau"),py::arg("nsteps"),
               "Applies exp(tau*H) to wf via nsteps repeated 2nd-order Taylor steps")
        .def("set_hamiltonian_mpo",&Chain::set_hamiltonian_mpo,py::arg("H"),
               "Set the Hamiltonian from an ALREADY-BUILT MPO (build_operator's "
               "own return value, or anything multiply_operators/sum_operators/"
               "scale_operator produced from one) instead of from a symbolic "
               "term list -- see Chain::set_hamiltonian_mpo's own comment for "
               "when that is worth doing.")
        .def("set_hamiltonian_scales",[](Chain& c, std::vector<PyTerm> const& terms)
             { c.set_hamiltonian_scales(terms_from_python(terms)); },py::arg("terms"),
               "The scales of H (its unit, its terms that move something and "
               "the diagonal ones) from the terms, after set_hamiltonian_mpo")
        .def("hamiltonian_mpo",&Chain::hamiltonian_mpo,
             py::return_value_policy::copy)
        .def("mps_site_arrays",[](Chain&, MPS const& wf) { return mps_site_arrays(wf); },
             py::arg("wf"),
             "The site tensors of wf as dense (left link, site, right link) "
             "complex arrays, length-1 links at the open ends.")
        .def("mpo_site_arrays",[](Chain&, MPO const& A) { return mpo_site_arrays(A); },
             py::arg("A"),
             "The site tensors of A as dense (left link, primed site, site, "
             "right link) complex arrays, length-1 links at the open ends.")
        .def("build_operator",[](Chain& self, std::vector<PyTerm> const& terms) {
                return self.build_operator(terms_from_python(terms));
            }, py::arg("terms"))
        .def("apply_pure_operator",&Chain::apply_pure_operator,
             py::arg("A"),py::arg("wf"))
        .def("multiply_operators",&Chain::multiply_operators,
             py::arg("A"),py::arg("B"))
        .def("sum_operators",&Chain::sum_operators,
             py::arg("A"),py::arg("B"))
        .def("scale_operator",&Chain::scale_operator,
             py::arg("A"),py::arg("z"))
        .def("trace_operator",&Chain::trace_operator,py::arg("A"))
        .def("hermitian_operator",&Chain::hermitian_operator,py::arg("A"))
        .def("overlap_aMb_operator",&Chain::overlap_aMb_operator,
             py::arg("wf1"),py::arg("A"),py::arg("wf2"))
        .def("bond_entropy",&Chain::bond_entropy,py::arg("wf"),py::arg("b"))
        .def("quench",[](Chain& self, std::vector<PyTerm> const& terms_h,
                          std::vector<PyTerm> const& terms_i,
                          std::vector<PyTerm> const& terms_j,
                          int nt, double dt, bool fit_td) {
                auto out = self.quench(terms_from_python(terms_h),
                    terms_from_python(terms_i),terms_from_python(terms_j),
                    nt,dt,fit_td);
                return py::make_tuple(out.correlator,out.final_wf);
            }, py::arg("terms_h"),py::arg("terms_i"),py::arg("terms_j"),
               py::arg("nt"),py::arg("dt"),py::arg("fit_td")=true,
               "Returns (correlator, final_wf)")
        .def("quench_tdvp",[](Chain& self, std::vector<PyTerm> const& terms_h,
                          std::vector<PyTerm> const& terms_i,
                          std::vector<PyTerm> const& terms_j,
                          int nt, double dt) {
                auto out = self.quench_tdvp(terms_from_python(terms_h),
                    terms_from_python(terms_i),terms_from_python(terms_j),
                    nt,dt);
                return py::make_tuple(out.correlator,out.final_wf);
            }, py::arg("terms_h"),py::arg("terms_i"),py::arg("terms_j"),
               py::arg("nt"),py::arg("dt"),
               "TDVP counterpart of quench(). Returns (correlator, final_wf)")
        .def("evolve_and_measure_tdvp",
            [](Chain& self, std::vector<PyTerm> const& terms_h,
               std::vector<PyTerm> const& terms_op, MPS const& wf,
               int nt, double dt, int hermitian) {
                auto out = self.evolve_and_measure_tdvp(terms_from_python(terms_h),
                    terms_from_python(terms_op),wf,nt,dt,hermitian);
                return py::make_tuple(out.correlator,out.final_wf);
            }, py::arg("terms_h"),py::arg("terms_op"),py::arg("wf"),
               py::arg("nt"),py::arg("dt"),py::arg("hermitian")=-1,
               "TDVP counterpart of evolve_and_measure(). hermitian=1 or 0 "
               "says whether H is Hermitian (Lanczos or Arnoldi local steps), "
               "-1 tests its MPO. Returns (correlator, final_wf)")
        .def("quench_tdvp_gse",[](Chain& self, std::vector<PyTerm> const& terms_h,
                          std::vector<PyTerm> const& terms_i,
                          std::vector<PyTerm> const& terms_j,
                          int nt, double dt, int gse_sweeps, int krylov_order,
                          double gse_cutoff) {
                auto out = self.quench_tdvp_gse(terms_from_python(terms_h),
                    terms_from_python(terms_i),terms_from_python(terms_j),
                    nt,dt,gse_sweeps,krylov_order,gse_cutoff);
                return py::make_tuple(out.correlator,out.final_wf);
            }, py::arg("terms_h"),py::arg("terms_i"),py::arg("terms_j"),
               py::arg("nt"),py::arg("dt"),py::arg("gse_sweeps"),
               py::arg("krylov_order"),py::arg("gse_cutoff"),
               "One-site-TDVP-with-global-subspace-expansion counterpart of "
               "quench_tdvp(). Returns (correlator, final_wf)")
        .def("evolve_and_measure_tdvp_gse",
            [](Chain& self, std::vector<PyTerm> const& terms_h,
               std::vector<PyTerm> const& terms_op, MPS const& wf,
               int nt, double dt, int gse_sweeps, int krylov_order,
               double gse_cutoff, int hermitian) {
                auto out = self.evolve_and_measure_tdvp_gse(terms_from_python(terms_h),
                    terms_from_python(terms_op),wf,nt,dt,gse_sweeps,krylov_order,
                    gse_cutoff,hermitian);
                return py::make_tuple(out.correlator,out.final_wf);
            }, py::arg("terms_h"),py::arg("terms_op"),py::arg("wf"),
               py::arg("nt"),py::arg("dt"),py::arg("gse_sweeps"),
               py::arg("krylov_order"),py::arg("gse_cutoff"),
               py::arg("hermitian")=-1,
               "One-site-TDVP-with-global-subspace-expansion counterpart of "
               "evolve_and_measure_tdvp(). Returns (correlator, final_wf)")
        .def("quench_tdvp_cbe",[](Chain& self, std::vector<PyTerm> const& terms_h,
                          std::vector<PyTerm> const& terms_i,
                          std::vector<PyTerm> const& terms_j,
                          int nt, double dt) {
                auto out = self.quench_tdvp_cbe(terms_from_python(terms_h),
                    terms_from_python(terms_i),terms_from_python(terms_j),
                    nt,dt);
                return py::make_tuple(out.correlator,out.final_wf);
            }, py::arg("terms_h"),py::arg("terms_i"),py::arg("terms_j"),
               py::arg("nt"),py::arg("dt"),
               "One-site-TDVP-with-controlled-bond-expansion counterpart of "
               "quench_tdvp(). Returns (correlator, final_wf)")
        .def("evolve_and_measure_tdvp_cbe",
            [](Chain& self, std::vector<PyTerm> const& terms_h,
               std::vector<PyTerm> const& terms_op, MPS const& wf,
               int nt, double dt) {
                auto out = self.evolve_and_measure_tdvp_cbe(terms_from_python(terms_h),
                    terms_from_python(terms_op),wf,nt,dt);
                return py::make_tuple(out.correlator,out.final_wf);
            }, py::arg("terms_h"),py::arg("terms_op"),py::arg("wf"),
               py::arg("nt"),py::arg("dt"),
               "One-site-TDVP-with-controlled-bond-expansion counterpart of "
               "evolve_and_measure_tdvp(). Returns (correlator, final_wf)")
        .def("tdvp_cbe_step",&Chain::tdvp_cbe_step,
             py::arg("H"),py::arg("wf"),py::arg("dt"),
             "One CBE-TDVP step of size dt (may be complex) on a copy of wf, "
             "for a caller that drives the evolution itself (tdz.py)")
        .def("mpo_is_hermitian",[](Chain const&, MPO const& H, double rtol) {
                return cbe::mpo_is_hermitian(H,rtol);
            }, py::arg("H"),py::arg("rtol")=1e-12,
             "Whether ||H-H^dagger||_F <= rtol*||H||_F, the test that picks "
             "Lanczos or Arnoldi local steps in tdvp_cbe_step and "
             "evolve_and_measure_tdvp")
        .def("tdvp_arnoldi_step",&Chain::tdvp_arnoldi_step,
             py::arg("H"),py::arg("wf"),py::arg("dt"),py::arg("niter")=50,
             "One two-site TDVP step of size dt (may be complex) with Arnoldi "
             "local exponentials, for a non-Hermitian H; returns a new MPS")
        .def("quench_tebd",[](Chain& self, std::vector<PyTerm> const& terms_h,
                          std::vector<PyTerm> const& terms_i,
                          std::vector<PyTerm> const& terms_j,
                          int nt, double dt) {
                auto out = self.quench_tebd(terms_from_python(terms_h),
                    terms_from_python(terms_i),terms_from_python(terms_j),
                    nt,dt);
                return py::make_tuple(out.correlator,out.final_wf);
            }, py::arg("terms_h"),py::arg("terms_i"),py::arg("terms_j"),
               py::arg("nt"),py::arg("dt"),
               "2nd-order-Trotter TEBD counterpart of quench()/quench_tdvp(). "
               "Only valid for a strictly nearest-neighbor terms_h (raises "
               "for any term spanning 3+ distinct sites). "
               "Returns (correlator, final_wf)")
        .def("evolve_and_measure_tebd",
            [](Chain& self, std::vector<PyTerm> const& terms_h,
               std::vector<PyTerm> const& terms_op, MPS const& wf,
               int nt, double dt) {
                auto out = self.evolve_and_measure_tebd(terms_from_python(terms_h),
                    terms_from_python(terms_op),wf,nt,dt);
                return py::make_tuple(out.correlator,out.final_wf);
            }, py::arg("terms_h"),py::arg("terms_op"),py::arg("wf"),
               py::arg("nt"),py::arg("dt"),
               "TEBD counterpart of evolve_and_measure()/evolve_and_measure_tdvp(). "
               "Only valid for a strictly nearest-neighbor terms_h. "
               "Returns (correlator, final_wf)")
        .def("tdvp_step",&Chain::tdvp_step,
             py::arg("H"),py::arg("wf"),py::arg("dt"),py::arg("num_center")=2,
             py::arg("niter")=50,py::arg("normalize")=-1,
             "One TDVP step of size dt (may be complex -- see "
             "TDVP/README.md's own \"t\" convention) applied to an "
             "already-built MPO H and MPS wf, one-site (num_center=1) or "
             "two-site (num_center=2, the default). Lets a caller drive "
             "the evolution one variable-sized step at a time, unlike "
             "quench_tdvp/evolve_and_measure_tdvp above, which loop "
             "internally over a fixed number of equal, real dt steps "
             "(used by the \"TDZ\" complex-time-evolution dynamical "
             "correlator, see tdz.py, whose per-step contour increment "
             "varies with t). One-site TDVP doesn't grow bond dimension "
             "on its own -- pair with global_subspace_expand() below. "
             "normalize=-1 normalizes after a real dt only, 0 never, 1 "
             "always; a non-Hermitian H at real dt needs 0 to keep its "
             "norm change.")
        .def("metts_vev",[](Chain& self, std::vector<std::vector<PyTerm>> const& terms_ops,
                             double T, int nsamples, int nwarmup,
                             double dbeta_half_step,
                             std::vector<std::string> const& basis_ops,
                             unsigned long seed, int niter,
                             std::vector<std::vector<Cplx>> const& itime_steps,
                             double itime_shift, bool itime_shift_energy,
                             int itime_nsweeps, double itime_tol,
                             int itime_krylov, int itime_maxiter,
                             int gse_order) {
                std::vector<std::vector<MOTerm>> terms_ops_cpp;
                terms_ops_cpp.reserve(terms_ops.size());
                for (auto const& terms_op : terms_ops)
                    terms_ops_cpp.push_back(terms_from_python(terms_op));
                ImplicitPlan plan{itime_steps,itime_shift,
                    itime_shift_energy,itime_nsweeps,itime_tol,itime_krylov,
                    itime_maxiter};
                return self.metts_vev(terms_ops_cpp,T,nsamples,
                    nwarmup,dbeta_half_step,basis_ops,seed,niter,plan,
                    gse_order);
            }, py::arg("terms_ops"),py::arg("T"),py::arg("nsamples")=200,
               py::arg("nwarmup")=20,py::arg("dbeta_half_step")=0.05,
               py::arg("basis_ops")=std::vector<std::string>{"Sz","Sx"},
               py::arg("seed")=0,py::arg("niter")=30,
               py::arg("itime_steps")=std::vector<std::vector<Cplx>>{},
               py::arg("itime_shift")=0.0,py::arg("itime_shift_energy")=false,
               py::arg("itime_nsweeps")=1,py::arg("itime_tol")=1E-10,
               py::arg("itime_krylov")=10,py::arg("itime_maxiter")=100,
               py::arg("gse_order")=3,
               "Finite-temperature <A> for one or more operators via METTS "
               "sampling (White & Stoudenmire, arXiv:1002.1305 -- see "
               "Chain::metts_vev's own comment and pyitensor/metts.py for "
               "the full algorithm). terms_ops is a list of operators, all "
               "measured on the same sampled Markov chain. Returns "
               "(means, stderrs), lists matching terms_ops.")
        .def("metts_evolve",[](Chain& self, MPS const& wf, double T,
                             double dbeta_half_step, int niter,
                             std::vector<std::vector<Cplx>> const& itime_steps,
                             double itime_shift, bool itime_shift_energy,
                             int itime_nsweeps, double itime_tol,
                             int itime_krylov, int itime_maxiter,
                             int gse_order) {
                ImplicitPlan plan{itime_steps,itime_shift,
                    itime_shift_energy,itime_nsweeps,itime_tol,itime_krylov,
                    itime_maxiter};
                return self.metts_evolve(wf,T,dbeta_half_step,niter,plan,
                                         gse_order);
            }, py::arg("wf"),py::arg("T"),py::arg("dbeta_half_step")=0.05,
               py::arg("niter")=30,
               py::arg("itime_steps")=std::vector<std::vector<Cplx>>{},
               py::arg("itime_shift")=0.0,py::arg("itime_shift_energy")=false,
               py::arg("itime_nsweeps")=1,py::arg("itime_tol")=1E-10,
               py::arg("itime_krylov")=10,py::arg("itime_maxiter")=100,
               py::arg("gse_order")=3,
               "One METTS sample: wf evolved by exp(-H/(2T)) and normalized, "
               "as metts_vev evolves each collapsed product state.")
        .def("metts_dynamical_correlator",
            [](Chain& self, std::vector<PyTerm> const& terms_a,
               std::vector<PyTerm> const& terms_b,
               double T, int nt, double dt, int nsamples, int nwarmup,
               double dbeta_half_step,
               std::vector<std::string> const& basis_ops,
               unsigned long seed, int niter, int tdvp_niter,
               std::vector<std::vector<Cplx>> const& itime_steps,
               double itime_shift, bool itime_shift_energy,
               int itime_nsweeps, double itime_tol,
               int itime_krylov, int itime_maxiter, int gse_order,
               std::optional<double> tdvp_cutoff,
               std::optional<int> tdvp_maxdim) {
                ImplicitPlan plan{itime_steps,itime_shift,
                    itime_shift_energy,itime_nsweeps,itime_tol,itime_krylov,
                    itime_maxiter};
                return self.metts_dynamical_correlator(
                    terms_from_python(terms_a),terms_from_python(terms_b),
                    T,nt,dt,nsamples,nwarmup,dbeta_half_step,basis_ops,
                    seed,niter,tdvp_niter,plan,gse_order,
                    tdvp_cutoff.value_or(-1.0),tdvp_maxdim.value_or(0));
            }, py::arg("terms_a"),py::arg("terms_b"),py::arg("T"),
               py::arg("nt")=200,py::arg("dt")=0.1,py::arg("nsamples")=100,
               py::arg("nwarmup")=20,py::arg("dbeta_half_step")=0.05,
               py::arg("basis_ops")=std::vector<std::string>{"Sz","Sx"},
               py::arg("seed")=0,py::arg("niter")=30,py::arg("tdvp_niter")=50,
               py::arg("itime_steps")=std::vector<std::vector<Cplx>>{},
               py::arg("itime_shift")=0.0,py::arg("itime_shift_energy")=false,
               py::arg("itime_nsweeps")=1,py::arg("itime_tol")=1E-10,
               py::arg("itime_krylov")=10,py::arg("itime_maxiter")=100,
               py::arg("gse_order")=3,py::arg("tdvp_cutoff")=py::none(),
               py::arg("tdvp_maxdim")=py::none(),
               "Real-time finite-temperature correlator C_AB(t)=<A(t)B>_T "
               "via dynamical METTS sampling (Wang, McClarty, Dankova, "
               "Honecker & Wietek, arXiv:2405.18484, Sec. II -- see "
               "Chain::metts_dynamical_correlator's own comment and "
               "pyitensor/metts.py's metts_dynamical_correlator for the "
               "full algorithm). Returns (means, stderrs), length-nt "
               "arrays over t=0,dt,...,(nt-1)*dt.")
        .def("global_subspace_expand",&Chain::global_subspace_expand,
             py::arg("H"),py::arg("phi"),py::arg("krylov_order"),
             py::arg("cutoff"),py::arg("maxdim")=0,
             "Krylov-subspace global subspace expansion (arXiv:2005.06104), "
             "growing phi's bond dimension using H so one-site TDVP can "
             "keep up with two-site TDVP's own SVD-driven growth. It "
             "returns phi unexpanded when its certificate fails, and "
             "counts it for take_gse_rejections().")
        .def("take_gse_rejections",&Chain::take_gse_rejections,
             "How many global subspace expansions were returned "
             "unexpanded since the last read (1-F above 1e-12 or an "
             "enlarged tensor off an isometry); the read resets the "
             "count. pyitensor/gse.py's warn_session_rejections warns "
             "on it.")
        .def("evolve_taylor_step",&Chain::evolve_taylor_step,
             py::arg("H"),py::arg("wf"),py::arg("z"),
             "Applies one Taylor-expanded exp(z*H) step (z may be "
             "complex) to an already-built MPO H and MPS wf -- the "
             "MPO-Taylor (non-TDVP) analogue of tdvp_step() above, used "
             "by \"TDZ\" (tdz.py) as a cross-check / non-TDVP "
             "alternative here, and as mpscpp2's only route to TDZ "
             "(mpscpp2 has no TDVP).")
        .def("evolve_and_measure",
            [](Chain& self, std::vector<PyTerm> const& terms_h,
               std::vector<PyTerm> const& terms_op, MPS const& wf,
               int nt, double dt, bool fit_td) {
                auto out = self.evolve_and_measure(terms_from_python(terms_h),
                    terms_from_python(terms_op),wf,nt,dt,fit_td);
                return py::make_tuple(out.correlator,out.final_wf);
            }, py::arg("terms_h"),py::arg("terms_op"),py::arg("wf"),
               py::arg("nt"),py::arg("dt"),py::arg("fit_td")=true,
               "Returns (correlator, final_wf)")
        .def("overlap",&Chain::overlap_mps,py::arg("wf1"),py::arg("wf2"))
        .def("overlap_aMb",[](Chain& self, MPS const& wf1,
                               std::vector<PyTerm> const& terms, MPS const& wf2) {
                return self.overlap_aMb(wf1,terms_from_python(terms),wf2);
            }, py::arg("wf1"),py::arg("terms"),py::arg("wf2"))
        .def("sum_mps",&Chain::sum_mps,py::arg("wf1"),py::arg("wf2"))
        .def("sum_mps_weighted",
            [](Chain& self, std::vector<MPS> const& wfs,
               std::vector<std::complex<double>> const& coefs,
               py::object method) {
                std::string m = method.is_none() ? std::string("pairwise")
                                                 : method.cast<std::string>();
                return self.sum_mps_weighted(wfs,coefs,m);
            }, py::arg("wfs"),py::arg("coefs"),py::arg("method")=py::none(),
             "sum_k coefs[k]*wfs[k] at the chain's maxm/cutoff: method None "
             "or 'pairwise' is ITensor's tree of truncated pairwise sums, "
             "'exact' the direct sum truncated once (Chain::sum_mps_weighted)")
        .def("residual_norm",[](Chain& self, std::vector<PyTerm> const& terms,
                                 MPS const& x, MPS const& b) {
                return self.residual_norm(terms_from_python(terms),x,b);
            }, py::arg("terms"),py::arg("x"),py::arg("b"),
             "||A x - b|| with A x and the difference formed exactly and "
             "the norm read off the orthogonality centre "
             "(Chain::residual_norm; mpsalgebra.check_bicgstab)")
        .def("combination",&Chain::combination,
             py::arg("A"),py::arg("wfs"),py::arg("a"),py::arg("b"),
             "sum_k (a_k A + b_k)|wf_k> at the chain's maxm/cutoff, one "
             "sketched sum where the session takes the sketch "
             "(Chain::combination)")
        .def("combination_norm",&Chain::combination_norm,
             py::arg("A"),py::arg("wfs"),py::arg("a"),py::arg("b"),
             py::arg("maxdim"),
             "||sum_i (a_i A + b_i)|wf_i>|| by the sketch at bond dimension "
             "at most maxdim, the residual of a Ritz vector; -1 where the "
             "session does not take the sketch "
             "(Chain::combination_norm)")
        .def("combination_norms",&Chain::combination_norms,
             py::arg("A"),py::arg("wfs"),py::arg("a"),py::arg("b"),
             py::arg("maxdim"),
             "[||sum_i (a[k][i] A + b[k][i])|wf_i>|| for each k], the "
             "residuals of the Ritz vectors of one Krylov basis, each equal "
             "to combination_norm with a[k] and b[k], with the first sweep of "
             "the sketch run once for all; -1 where the session does not take "
             "the sketch (Chain::combination_norms)")
        .def("scale_mps",&Chain::scale_mps,py::arg("wf"),py::arg("z"),
             "Rescale an MPS by a complex number (single-tensor, no truncation)")
        .def("conjugate",&Chain::conjugate,py::arg("wf"))
        .def("cvm_dynamical_correlator",
            [](Chain& self, std::vector<PyTerm> const& terms_i,
               std::vector<PyTerm> const& terms_j, double omega, double eta,
               double energy, double tol, int max_it) {
                return self.cvm_dynamical_correlator(
                    terms_from_python(terms_i),terms_from_python(terms_j),
                    omega,eta,energy,tol,max_it);
            }, py::arg("terms_i"),py::arg("terms_j"),py::arg("omega"),
               py::arg("eta"),py::arg("energy"),py::arg("tol"),py::arg("max_it"))
        .def("ddmrg_correction_vector",
            [](Chain& self, std::vector<PyTerm> const& terms_i,
               std::vector<PyTerm> const& terms_j, double omega, double eta,
               double energy, int maxdim, int nsweeps, py::object x0,
               int local_maxiter) {
                MPS const* p = nullptr;
                MPS x0v;
                if (!x0.is_none()) { x0v = x0.cast<MPS>(); p = &x0v; }
                auto out = self.ddmrg_correction_vector(
                    terms_from_python(terms_i),terms_from_python(terms_j),
                    omega,eta,energy,maxdim,nsweeps,p,local_maxiter);
                py::list sweeps;
                for (auto const& r : std::get<2>(out))
                    {
                    py::dict d;
                    d["W"] = r.W; d["solves"] = r.solves;
                    d["at_cap"] = r.at_cap; d["negative"] = r.negative;
                    d["max_residual"] = r.max_residual;
                    d["min_curvature"] = r.min_curvature;
                    d["matvecs"] = r.matvecs; d["seconds"] = r.seconds;
                    d["loss"] = r.loss; d["b_lost"] = r.b_lost;
                    sweeps.append(d);
                    }
                return py::make_tuple(std::get<0>(out),std::get<1>(out),
                                      sweeps);
            }, py::arg("terms_i"),py::arg("terms_j"),py::arg("omega"),
               py::arg("eta"),py::arg("energy"),py::arg("maxdim"),
               py::arg("nsweeps"),py::arg("x0")=py::none(),
               py::arg("local_maxiter")=200,
               "Variational (Jeckelmann) correction vector; returns "
               "(spectral weight, x, sweeps), see Chain::ddmrg_correction_vector")
        .def("ddmrg_operator_check",
            [](Chain const& self) {
                auto v = self.ddmrg_operator_check();
                return py::make_tuple(v[0],v[1],v[2],v[3]);
            },
             "(<HH> set, <H> set, ||H gs||^2 exact, <H> exact) on the "
             "normalized ground state, see Chain::ddmrg_operator_check")
        .def("operator_set_matrix_element",
            [](Chain const& self, py::list terms, std::complex<double> scalar,
               MPS const& a, MPS const& b) {
                std::vector<std::pair<Cplx,std::vector<MPO>>> ts;
                for (auto t : terms)
                    {
                    auto tt = t.cast<py::tuple>();
                    std::vector<MPO> layers;
                    for (auto W : tt[1].cast<py::list>())
                        layers.push_back(W.cast<MPO>());
                    ts.emplace_back(tt[0].cast<std::complex<double>>(),layers);
                    }
                return self.operator_set_matrix_element(ts,scalar,a,b);
            }, py::arg("terms"),py::arg("scalar"),py::arg("a"),py::arg("b"),
             "<a|O|b> for O = sum_k coef_k W_k^(n)...W_k^(1) + scalar, terms "
             "[(coef, [MPO, ...]), ...] with the first MPO acting first, "
             "nothing compressed (operator_set.h)")
        .def("apply_inverse",[](Chain& self, std::vector<PyTerm> const& terms,
                                 MPS const& wf, double tol, int max_it) {
                return self.apply_inverse(terms_from_python(terms),wf,tol,max_it);
            }, py::arg("terms"),py::arg("wf"),py::arg("tol"),py::arg("max_it"))
        .def("apply_inverse_sweep",[](Chain& self, std::vector<PyTerm> const& terms,
                                       MPS const& wf, double tol, int nsweeps) {
                auto out = self.apply_inverse_sweep(terms_from_python(terms),
                                                    wf,tol,nsweeps);
                return py::make_tuple(out.first,out.second);
            }, py::arg("terms"),py::arg("wf"),py::arg("tol"),py::arg("nsweeps"),
             "A^-1 wf by two-site sweeps with local GMRES; returns (x, residual "
             "history), see Chain::apply_inverse_sweep (pyitensor/implicit.py's "
             "linear_solve)")
        .def("resolvent_correlator",
            [](Chain& self, std::vector<PyTerm> const& terms_h,
               std::vector<PyTerm> const& terms_b, py::object terms_a,
               MPS const& wf, std::vector<std::complex<double>> const& zs,
               int maxdim, int nsweeps, double tol, bool hermitian,
               std::string const& monitor) {
                if (monitor!="imag" && monitor!="complex")
                    throw std::invalid_argument("resolvent_correlator: monitor must be 'imag' or 'complex'");
                std::vector<MOTerm> ta;
                bool have_a = !terms_a.is_none();
                if (have_a)
                    ta = terms_from_python(terms_a.cast<std::vector<PyTerm>>());
                auto recs = self.resolvent_correlator(
                    terms_from_python(terms_h),terms_from_python(terms_b),
                    have_a ? &ta : nullptr,wf,zs,maxdim,nsweeps,tol,
                    hermitian,monitor=="imag");
                py::list out;
                for (auto const& r : recs)
                    {
                    py::dict d;
                    d["G"] = r.G;
                    d["G_sweeps"] = r.G_sweeps;
                    d["change"] = std::isnan(r.change) ? py::object(py::none())
                                                       : py::object(py::float_(r.change));
                    d["discarded"] = r.discarded;
                    d["solves"] = r.solves;
                    d["at_cap"] = r.at_cap;
                    d["matvecs"] = r.matvecs;
                    d["seconds"] = r.seconds;
                    d["sweeps"] = r.sweeps;
                    d["bnorm"] = r.bnorm;
                    d["anorm"] = r.anorm;
                    d["redo_solves"] = r.redo_solves;
                    d["redo_at_cap"] = r.redo_at_cap;
                    d["redo_matvecs"] = r.redo_matvecs;
                    d["redo_seconds"] = r.redo_seconds;
                    out.append(d);
                    }
                return out;
            }, py::arg("terms_h"),py::arg("terms_b"),py::arg("terms_a"),
               py::arg("wf"),py::arg("zs"),py::arg("maxdim"),py::arg("nsweeps"),
               py::arg("tol"),py::arg("hermitian"),py::arg("monitor")="imag",
             "<a|(z-H)^-1|b> at every z by two-site sweeps, b = B wf and "
             "a = A^dagger wf applied exactly (terms_a None: a = b); one "
             "record per z, see Chain::resolvent_correlator "
             "(pyitensor/resolvent.py)")
        ;
    }
